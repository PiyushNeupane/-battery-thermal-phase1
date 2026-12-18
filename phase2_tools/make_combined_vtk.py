#!/usr/bin/env python3
"""Create a flattened combined multiblock time-series wrapper for the three Phase 2 regions."""
import json, os
import xml.etree.ElementTree as ET

BASE = os.path.expanduser("~/OpenFOAM/battery_project")
REGIONS = ["battery_cells", "tab_pos", "tab_neg"]

for case in ["phase2_3d_1C", "phase2_3d_3C"]:
    vtk = os.path.join(BASE, case, "VTK")
    series_files = [os.path.join(vtk, reg, case + ".vtm.series") for reg in REGIONS]
    series = []
    for path in series_files:
        with open(path) as fh:
            series.append(json.load(fh)["files"])
    n = len(series[0])
    assert all(len(s) == n for s in series)
    out_series = {"file-series-version": "1.0", "files": []}
    for i in range(n):
        time = series[0][i]["time"]
        assert all(abs(s[i]["time"] - time) < 1e-9 for s in series)
        wrapper_name = f"{case}_all_{i}.vtm"
        # outer document
        root = ET.Element("VTKFile", {
            "type": "vtkMultiBlockDataSet", "version": "1.0",
            "byte_order": "LittleEndian", "header_type": "UInt64",
        })
        mbd = ET.SubElement(root, "vtkMultiBlockDataSet")
        for reg, s in zip(REGIONS, series):
            inner_path = os.path.join(vtk, reg, s[i]["name"])
            tree = ET.parse(inner_path)
            inner_mbd = tree.getroot().find("vtkMultiBlockDataSet")
            assert inner_mbd is not None, inner_path
            reg_block = ET.SubElement(mbd, "Block", {"name": reg})
            # copy children of inner multiblock, prefixing relative file paths
            for child in list(inner_mbd):
                for elem in child.iter():
                    if "file" in elem.attrib and not os.path.isabs(elem.attrib["file"]):
                        elem.attrib["file"] = reg + "/" + elem.attrib["file"]
                reg_block.append(child)
        ET.indent(tree=root, space="  ")
        with open(os.path.join(vtk, wrapper_name), "wb") as fh:
            fh.write(b"<?xml version='1.0'?>\n")
            fh.write((f"<!-- time='{time}' -->\n").encode())
            fh.write(ET.tostring(root, encoding="utf-8"))
            fh.write(b"\n")
        out_series["files"].append({"name": wrapper_name, "time": time})
    with open(os.path.join(vtk, case + "_all.vtm.series"), "w") as fh:
        json.dump(out_series, fh, indent=2)
    print("wrote", os.path.join(vtk, case + "_all.vtm.series"), "with", n, "times")
