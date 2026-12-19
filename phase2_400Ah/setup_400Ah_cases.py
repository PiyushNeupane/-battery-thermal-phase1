#!/usr/bin/env python3
"""Create the three Phase 2 400 Ah Blade-cell OpenFOAM cases.

Run inside WSL (after gen_blade_400Ah_msh.py, gmshToFoam, splitMeshRegions
and topoSet have prepared phase2_400Ah/mesh_check):

    python3 setup_400Ah_cases.py

Cases created under ~/OpenFOAM/battery_project:
    phase2_400Ah_0p5C   200 A, 7200 s  (validation against Wang et al. 2026)
    phase2_400Ah_1C     400 A, 3600 s  (prediction)
    phase2_400Ah_3C    1200 A, 1200 s  (prediction)

Heat source: 3-zone q(t) digitised from Fig. 11 of Wang et al., Batteries
2026, 12, 412, plus the Eq. 18 end-cover source P_cover = I_app^2 R_cover
injected in zones A and C.  The 0.5C table is the baseline; 1C and 3C scale
q, time and cover power by 4 / 2 / 4 and 36 / 6 / 36 respectively.
"""
import os
import shutil

HOME = os.path.expanduser("~")
BASE = os.path.join(HOME, "OpenFOAM", "battery_project")
TEMPLATE = os.path.join(BASE, "phase2_400Ah", "mesh_check")

T0 = 300.15          # K, 27 C chamber / initial temperature
H_CONV = 13.0        # W/m2/K, calibrated in the paper
HMAX_REF = None

# Lumped end-cover resistance calibrated at 0.5C (200 A) against the 20
# measured T1..T5 values in Tables 2-3; see results/cover_calibration.json.
# P_cover = I_app^2 * R_COVER_OHM per end (paper Eq. 18; value unpublished).
# I^2 scaling to 1C/3C is an assumption.
R_COVER_OHM = 2.169578860750657e-05

# Digitised Fig. 11 3-zone average heat generation [W/m3] at 0.5C (200 A)
Q_ZONES = {
    "0.25": {"A": 2794.785, "B": 2711.684, "C": 2801.584},
    "0.50": {"A": 1456.748, "B": 1447.962, "C": 1469.006},
    "0.75": {"A": 3693.907, "B": 3821.335, "C": 3693.104},
    "0.98": {"A": 5768.551, "B": 8077.049, "C": 5768.955},
}

CASES = {
    "phase2_400Ah_0p5C": dict(
        current=200.0, end_time=7200.0, dt=12.0, write_interval=72.0,
        q_scale=1.0,
        t_points=[0.0, 1800.0, 3600.0, 5400.0, 7056.0, 7200.0],
        dod_points=["0.25", "0.25", "0.50", "0.75", "0.98", "0.98"],
    ),
    "phase2_400Ah_1C": dict(
        current=400.0, end_time=3600.0, dt=6.0, write_interval=36.0,
        q_scale=4.0,
        t_points=[0.0, 900.0, 1800.0, 2700.0, 3528.0, 3600.0],
        dod_points=["0.25", "0.25", "0.50", "0.75", "0.98", "0.98"],
    ),
    "phase2_400Ah_3C": dict(
        current=1200.0, end_time=1200.0, dt=2.0, write_interval=12.0,
        q_scale=36.0,
        t_points=[0.0, 300.0, 600.0, 900.0, 1176.0, 1200.0],
        dod_points=["0.25", "0.25", "0.50", "0.75", "0.98", "0.98"],
    ),
}

REGIONS = ["battery_cells", "tab_pos", "tab_neg"]

HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    object      {obj};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

"""


def foam(cls, obj):
    return HEADER.format(cls=cls, obj=obj)


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


def thermophysical_properties(region):
    if region == "battery_cells":
        mol, cp, k, rho = 1.0, 1050.0, 2.0, 3340.0
    elif region == "tab_pos":
        mol, cp, k, rho = 26.98, 871.0, 202.4, 2719.0
    else:
        mol, cp, k, rho = 63.55, 385.0, 400.0, 8960.0
    return foam("dictionary", "thermophysicalProperties") + f"""thermoType
{{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIso;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}}
mixture
{{
    specie          {{ molWeight {mol}; }}
    thermodynamics  {{ Cp {cp}; Hf 0; }}
    transport       {{ kappa {k}; }}
    equationOfState {{ rho {rho}; }}
}}

// ************************************************************************* //
"""


def radiation_properties():
    return foam("dictionary", "radiationProperties") + """radiation       off;
radiationModel  none;

// ************************************************************************* //
"""


def fv_schemes():
    return foam("dictionary", "fvSchemes") + """ddtSchemes          { default Euler; }
gradSchemes         { default Gauss linear; }
divSchemes          { default none; }
laplacianSchemes    { default Gauss linear corrected; }
interpolationSchemes{ default linear; }
snGradSchemes       { default corrected; }

// ************************************************************************* //
"""


def fv_solution_region():
    return foam("dictionary", "fvSolution") + """solvers
{
    h
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-7;
        relTol          0.01;
    }
    hFinal
    {
        $h;
        tolerance       1e-7;
        relTol          0;
    }
}
PIMPLE
{
    nNonOrthogonalCorrectors 0;
}

// ************************************************************************* //
"""


def fv_solution_root():
    return foam("dictionary", "fvSolution") + """PIMPLE
{
    nOuterCorrectors        10;
    nCorrectors             1;
    nNonOrthogonalCorrectors 0;
}

// ************************************************************************* //
"""


def control_dict(cfg):
    return foam("dictionary", "controlDict") + f"""application     chtMultiRegionFoam;

startFrom       startTime;

startTime       0;

stopAt          endTime;

endTime         {cfg['end_time']:g};

deltaT          {cfg['dt']:g};

writeControl    runTime;

writeInterval   {cfg['write_interval']:g};

purgeWrite      0;

writeFormat     ascii;

writePrecision  8;

writeCompression off;

timeFormat      general;

timePrecision   6;

runTimeModifiable true;

adjustTimeStep  no;

maxCo           1;

maxDi           10;

// ************************************************************************* //
"""


def region_properties():
    return foam("dictionary", "regionProperties") + """regions
(
    fluid       ()
    solid       (battery_cells tab_pos tab_neg)
);

// ************************************************************************* //
"""


def gravity():
    return foam("uniformDimensionedVectorField", "g") + """dimensions      [0 1 -2 0 0 0 0];
value           (0 0 -9.81);

// ************************************************************************* //
"""


def pressure_field(patches):
    bf = "\n".join(
        f"    {p}\n    {{\n        type            calculated;\n"
        f"        value           uniform 0;\n    }}" for p in patches)
    return foam("volScalarField", "p") + f"""dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
{bf}
}}

// ************************************************************************* //
"""


def temperature_field(wall_patch, coupled_patches):
    bf = []
    bf.append(f"""    {wall_patch}
    {{
        type            externalWallHeatFluxTemperature;
        mode            coefficient;
        h               uniform {H_CONV:g};
        Ta              uniform {T0:g};
        kappaMethod     solidThermo;
        value           uniform {T0:g};
    }}""")
    for p in coupled_patches:
        bf.append(f"""    {p}
    {{
        type            compressible::turbulentTemperatureRadCoupledMixed;
        Tnbr            T;
        kappaMethod     solidThermo;
        value           uniform {T0:g};
    }}""")
    bf = "\n".join(bf)
    return foam("volScalarField", "T") + f"""dimensions      [0 0 0 1 0 0 0];
internalField   uniform {T0:g};
boundaryField
{{
{bf}
}}

// ************************************************************************* //
"""


ZONE_VOL_M3 = {
    "A": 0.060 * 0.027 * 0.122,
    "C": 0.070 * 0.027 * 0.122,
}


def cover_source_block(zone, power_W):
    """Constant I^2 R_cover end-cover heating lumped into a Fig. 11 end zone."""
    q = power_W / ZONE_VOL_M3[zone[-1]]
    return f"""coverHeat_{zone}
{{
    type            scalarSemiImplicitSource;
    active          yes;
    selectionMode   cellZone;
    cellZone        {zone};
    volumeMode      specific;
    sources
    {{
        h
        {{
            explicit
            {{
                type   table;
                values ((0 {q:.6f}) (100000 {q:.6f}));
            }}
            implicit none;
        }}
    }}
}}"""


def fv_options(cfg, region):
    if region != "battery_cells":
        return foam("dictionary", "fvOptions") + "// no sources in the tabs\n"
    blocks = []
    for zone, key in (("zoneA", "A"), ("zoneB", "B"), ("zoneC", "C")):
        vals = []
        for t, dod in zip(cfg["t_points"], cfg["dod_points"]):
            q = Q_ZONES[dod][key] * cfg["q_scale"]
            vals.append(f"                ({t:g} {q:.6f})")
        vals = "\n".join(vals)
        blocks.append(f"""heatSource_{zone}
{{
    type            scalarSemiImplicitSource;
    active          yes;
    selectionMode   cellZone;
    cellZone        {zone};
    volumeMode      specific;

    sources
    {{
        h
        {{
            explicit
            {{
                type   table;
                values
                (
{vals}
                );
            }}
            implicit none;
        }}
    }}
}}""")
    if "cover_power_per_end" in cfg:
        pc = float(cfg["cover_power_per_end"])
    else:
        pc = R_COVER_OHM * float(cfg["current"]) ** 2
    if pc > 0.0:
        blocks.append(cover_source_block("zoneA", pc))
        blocks.append(cover_source_block("zoneC", pc))
    return foam("dictionary", "fvOptions") + "\n\n".join(blocks) + "\n\n// ************************************************************************* //\n"


def build_case(name, cfg):
    case = os.path.join(BASE, name)
    if os.path.isdir(case):
        shutil.rmtree(case)
    os.makedirs(case)

    # time-0, system, constant
    os.makedirs(os.path.join(case, "system"))
    os.makedirs(os.path.join(case, "constant"))
    os.makedirs(os.path.join(case, "0"))

    write(os.path.join(case, "system", "controlDict"), control_dict(cfg))
    write(os.path.join(case, "system", "fvSchemes"), fv_schemes())
    write(os.path.join(case, "system", "fvSolution"), fv_solution_root())

    write(os.path.join(case, "constant", "regionProperties"), region_properties())
    write(os.path.join(case, "constant", "g"), gravity())

    # base mesh + cellToRegion from mesh_check
    tpl_const = os.path.join(TEMPLATE, "constant")
    shutil.copytree(os.path.join(tpl_const, "polyMesh"),
                    os.path.join(case, "constant", "polyMesh"))
    if os.path.exists(os.path.join(tpl_const, "cellToRegion")):
        shutil.copy2(os.path.join(tpl_const, "cellToRegion"),
                     os.path.join(case, "constant", "cellToRegion"))
    tpl_zero = os.path.join(TEMPLATE, "0")
    if os.path.exists(os.path.join(tpl_zero, "cellToRegion")):
        os.makedirs(os.path.join(case, "0"), exist_ok=True)
        shutil.copy2(os.path.join(tpl_zero, "cellToRegion"),
                     os.path.join(case, "0", "cellToRegion"))

    # per-region meshes and properties
    for reg in REGIONS:
        src_mesh = os.path.join(tpl_const, reg, "polyMesh")
        dst_mesh = os.path.join(case, "constant", reg, "polyMesh")
        os.makedirs(os.path.dirname(dst_mesh), exist_ok=True)
        shutil.copytree(src_mesh, dst_mesh)

        write(os.path.join(case, "constant", reg, "thermophysicalProperties"),
              thermophysical_properties(reg))
        write(os.path.join(case, "constant", reg, "radiationProperties"),
              radiation_properties())
        write(os.path.join(case, "constant", reg, "fvOptions"), fv_options(cfg, reg))

        # cell centres/volumes generated by postProcess in the mesh template
        for fn in ("C", "Cx", "Cy", "Cz", "V"):
            src_geo = os.path.join(tpl_zero, reg, fn)
            if os.path.exists(src_geo):
                os.makedirs(os.path.join(case, "0", reg), exist_ok=True)
                shutil.copy2(src_geo, os.path.join(case, "0", reg, fn))

        # region system files (copy region fvSchemes/fvSolution)
        write(os.path.join(case, "system", reg, "fvSchemes"), fv_schemes())
        write(os.path.join(case, "system", reg, "fvSolution"), fv_solution_region())

    # topoSetDict for zoneA/B/C (same as mesh_check)
    shutil.copy2(os.path.join(TEMPLATE, "system", "battery_cells", "topoSetDict"),
                 os.path.join(case, "system", "battery_cells", "topoSetDict"))

    # initial fields
    write(os.path.join(case, "0", "battery_cells", "T"),
          temperature_field("body_wall",
                            ["battery_cells_to_tab_pos", "battery_cells_to_tab_neg"]))
    write(os.path.join(case, "0", "battery_cells", "p"),
          pressure_field(["body_wall", "battery_cells_to_tab_pos",
                          "battery_cells_to_tab_neg"]))
    write(os.path.join(case, "0", "tab_pos", "T"),
          temperature_field("tab_pos_wall", ["tab_pos_to_battery_cells"]))
    write(os.path.join(case, "0", "tab_pos", "p"),
          pressure_field(["tab_pos_wall", "tab_pos_to_battery_cells"]))
    write(os.path.join(case, "0", "tab_neg", "T"),
          temperature_field("tab_neg_wall", ["tab_neg_to_battery_cells"]))
    write(os.path.join(case, "0", "tab_neg", "p"),
          pressure_field(["tab_neg_wall", "tab_neg_to_battery_cells"]))
    print("created", case)


def main():
    if not os.path.isdir(TEMPLATE):
        raise SystemExit(f"missing mesh template {TEMPLATE}")
    for name, cfg in CASES.items():
        print(f"{name}: I={cfg['current']:g} A, "
              f"P_cover={R_COVER_OHM * cfg['current']**2:.4f} W/end")
        build_case(name, cfg)


if __name__ == "__main__":
    main()
