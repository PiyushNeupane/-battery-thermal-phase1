#!/usr/bin/env python3
"""Set up the Phase 3 6-cell Blade sub-pack + cold-plate CHT cases.

Run inside WSL after `gmshToFoam phase3_6cell_plate.msh` has been run in
`phase3_sim/mesh` (see make_phase3_mesh.py on Windows and the README):

    source /usr/lib/openfoam/openfoam2412/etc/bashrc
    python3 /mnt/c/.../battery_project/phase3_sim/setup_phase3_case.py

The script splits the single conformal gmsh mesh into regions
`cells`, `plate` (frame + side compression plates) and `coolant`, then
creates two transient conjugate-heat-transfer cases:

    phase3_6cell_1C   400 A, 3600 s, q x 4,  t / 2, cover power x 4
    phase3_6cell_3C  1200 A, 1200 s, q x 36, t / 6, cover power x 36

Heat source: same 3-zone Fig. 11 q(t) table and calibrated Eq. 18 cover
source as the Phase 2 400 Ah single-cell cases (R_cover = 2.1696e-5 ohm),
applied to all six cells but reported per cell in the results.
"""
import os
import re
import shutil
import subprocess

HOME = os.path.expanduser("~")
BASE = os.path.join(HOME, "OpenFOAM", "battery_project", "phase3_sim")
MESH = os.path.join(BASE, "mesh")
WIN_SRC = "/mnt/c/Users/zxar0/OneDrive/Desktop/4thYear/Battery_papers/battery_project/phase3_sim"

# ---- physical data ---------------------------------------------------------
T_SOLID0 = 300.15       # K, 27 C ambient / initial pack temperature
T_COOL_IN = 298.15      # K, 25 C coolant inlet
H_EXT = 13.0            # W/m2/K, same external coefficient as Phase 2
G = (0.0, 0.0, -9.81)

# 1 mm thermal interface pad between cell bottoms and cold plate
TIM_THICKNESS = 1.0e-3  # m
TIM_K = 1.5             # W/mK (assumed silicone gap pad) -> R'' 6.667e-4 m2K/W

# coolant: water at ~25 C, 2 L/min through the 160 x 20 mm channel
FLOW_L_PER_MIN = 2.0
CHANNEL_W = 0.160
CHANNEL_H = 0.020
VOL_FLOW = FLOW_L_PER_MIN * 1e-3 / 60.0
U_INLET = VOL_FLOW / (CHANNEL_W * CHANNEL_H)
RHO_W = 997.0
BETA_W = 2.1e-4
CP_W = 4180.0
MU_W = 8.9e-4
PR_W = 6.13

# cell body: anisotropic, through-thickness Y is the low-conductivity axis
RHO_CELL = 3340.0
CP_CELL = 1050.0
K_CELL = (18.0, 2.0, 18.0)   # X, Y, Z W/mK

# aluminium cold plate / side plates
RHO_AL = 2719.0
CP_AL = 871.0
K_AL = 202.4

# ---- Phase 2 heat source (identical values) --------------------------------
R_COVER_OHM = 2.169578860750657e-05
Q_ZONES = {
    "0.25": {"A": 2794.785, "B": 2711.684, "C": 2801.584},
    "0.50": {"A": 1456.748, "B": 1447.962, "C": 1469.006},
    "0.75": {"A": 3693.907, "B": 3821.335, "C": 3693.104},
    "0.98": {"A": 5768.551, "B": 8077.049, "C": 5768.955},
}
ZONE_VOL_SINGLE = {
    "A": 0.060 * 0.027 * 0.122,
    "C": 0.070 * 0.027 * 0.122,
}
DOD_POINTS = ["0.25", "0.25", "0.50", "0.75", "0.98", "0.98"]

CASES = {
    "phase3_6cell_1C": dict(
        current=400.0, end_time=3600.0, dt=1.0, write_interval=60.0,
        q_scale=4.0,
        t_points=[0.0, 900.0, 1800.0, 2700.0, 3528.0, 3600.0],
    ),
    "phase3_6cell_3C": dict(
        current=1200.0, end_time=1200.0, dt=1.0, write_interval=20.0,
        q_scale=36.0,
        t_points=[0.0, 300.0, 600.0, 900.0, 1176.0, 1200.0],
    ),
}
REGIONS = ["cells", "plate", "coolant"]

HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Website:  https://openfoam.org                  |
|   \\\\  /    A nd           | Version:  2412                                  |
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


def patch_names(case, region):
    txt = open(os.path.join(case, "constant", region, "polyMesh", "boundary")).read()
    return re.findall(r"(?m)^\s{4}([A-Za-z_][A-Za-z0-9_.:-]*)\s*\n\s*\{", txt)


# ---- generic dictionaries --------------------------------------------------
def system_fv_schemes_solid():
    return foam("dictionary", "fvSchemes") + """ddtSchemes          { default Euler; }
gradSchemes         { default Gauss linear; }
divSchemes          { default none; }
laplacianSchemes    { default Gauss linear corrected; }
interpolationSchemes{ default linear; }
snGradSchemes       { default corrected; }

// ************************************************************************* //
"""


def system_fv_schemes_fluid():
    return foam("dictionary", "fvSchemes") + """ddtSchemes
{
    default         Euler;
}
gradSchemes
{
    default         Gauss linear;
}
divSchemes
{
    default         none;
    div(phi,U)      Gauss upwind;
    div(phi,K)      Gauss upwind;
    div(phi,h)      Gauss upwind;
    div(phi,k)      Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div(phi,R)      Gauss upwind;
    div(R)          Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes
{
    default         Gauss linear corrected;
}
interpolationSchemes
{
    default         linear;
}
snGradSchemes
{
    default         corrected;
}

// ************************************************************************* //
"""


def system_fv_solution_solid():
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


def system_fv_solution_fluid():
    return foam("dictionary", "fvSolution") + """solvers
{
    rho
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-8;
        relTol          0.1;
    }
    rhoFinal
    {
        $rho;
        tolerance       1e-8;
        relTol          0;
    }
    p_rgh
    {
        solver          GAMG;
        tolerance       1e-8;
        relTol          0.01;
        smoother        GaussSeidel;
    }
    p_rghFinal
    {
        $p_rgh;
        tolerance       1e-8;
        // The first corrector already tightens the pressure residual; the
        // final correction only needs a 1 % residual drop. A zero relTol here
        // forces ~190 GAMG sweeps per step for a <0.003 K change at 60 s.
        relTol          0.01;
    }
    "(U|h)"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-8;
        relTol          0.1;
    }
    "(U|h)Final"
    {
        $U;
        tolerance       1e-8;
        relTol          0;
    }
}
PIMPLE
{
    // PISO-mode pressure-velocity coupling: the explicit momentum predictor
    // is skipped. With this long, thin channel the predictor is unstable at
    // the outlet corner for the time steps used here; the HbyA/pressure
    // corrector formulation is stable and standard for transient PISO.
    momentumPredictor   no;
    nCorrectors         2;
    nNonOrthogonalCorrectors 0;
}
relaxationFactors
{
    equations
    {
        "h.*"       1;
        "U.*"       1;
    }
}

// ************************************************************************* //
"""


def system_fv_solution_root():
    return foam("dictionary", "fvSolution") + """PIMPLE
{
    nOuterCorrectors        1;
    nCorrectors             2;
    nNonOrthogonalCorrectors 0;
}

// ************************************************************************* //
"""


def control_dict(cfg):
    end = cfg["end_time"]
    dt = cfg["dt"]
    wi = cfg["write_interval"]
    funcs = []
    for reg, tag in (("cells", "cells"), ("plate", "plate"), ("coolant", "coolant")):
        for opname, op in (("Mean", "volAverage"), ("Max", "max"), ("Min", "min")):
            funcs.append(f"""    {tag}T{opname}
    {{
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        region          {reg};
        fields          (T);
        operation       {op};
        log             true;
        writeFields     false;
    }}
""")
    funcs = "\n".join(funcs)
    return foam("dictionary", "controlDict") + f"""application     chtMultiRegionFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {end:g};
deltaT          {dt:g};
writeControl    runTime;
writeInterval   {wi:g};
purgeWrite      0;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
adjustTimeStep  no;
maxCo           1.0;
maxDi           10.0;

functions
{{
{funcs}}}

// ************************************************************************* //
"""


def thermophysical_properties(region, cells_aniso=False):
    if region == "cells":
        coord = """coordinateSystem
{
    origin  (0 0 0);
    e1      (1 0 0);
    e2      (0 1 0);
}

"""
        transport = f"""    transport       constAnIso;
"""
        kappa = f"        kappa       ({K_CELL[0]:g} {K_CELL[1]:g} {K_CELL[2]:g});"
        rho = RHO_CELL
        cp = CP_CELL
        mol = 1.0
    elif region == "plate":
        coord = ""
        transport = "    transport       constIso;\n"
        kappa = f"        kappa       {K_AL:g};"
        rho = RHO_AL
        cp = CP_AL
        mol = 26.98
    else:
        raise ValueError(region)
    return foam("dictionary", "thermophysicalProperties") + f"""{coord}thermoType
{{
    type            heSolidThermo;
    mixture         pureMixture;
{transport}    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}}
mixture
{{
    specie          {{ molWeight {mol:g}; }}
    thermodynamics  {{ Cp {cp:g}; Hf 0; }}
    transport       {{ {kappa.strip()} }}
    equationOfState {{ rho {rho:g}; }}
}}

// ************************************************************************* //
"""


def coolant_thermo():
    # Constant-density water at 25 C (rhoConst, as in the working Phase 1/2
    # reference CHT case). Forced convection dominates natural convection
    # (Gr/Re^2 ~ 1e-3), so buoyancy is neglected and documented.
    return foam("dictionary", "thermophysicalProperties") + f"""thermoType
{{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}}
mixture
{{
    specie
    {{
        molWeight   18;
    }}
    equationOfState
    {{
        rho         {RHO_W:g};
    }}
    thermodynamics
    {{
        Cp          {CP_W:g};
        Hf          0;
    }}
    transport
    {{
        mu          {MU_W:g};
        Pr          {PR_W:g};
    }}
}}

// ************************************************************************* //
"""


def radiation_properties():
    return foam("dictionary", "radiationProperties") + """radiation       off;
radiationModel  none;

// ************************************************************************* //
"""


def turbulence_properties():
    return foam("dictionary", "turbulenceProperties") + """simulationType  laminar;

// ************************************************************************* //
"""


def gravity():
    return foam("uniformDimensionedVectorField", "g") + f"""dimensions      [0 1 -2 0 0 0 0];
value           ({G[0]:g} {G[1]:g} {G[2]:g});

// ************************************************************************* //
"""


# ---- T boundary conditions -------------------------------------------------
def coupled_block(Tnbr, kappa_method, value, layers=None):
    s = f"""        type            compressible::turbulentTemperatureRadCoupledMixed;
        useImplicit     true;
        Tnbr            {Tnbr};
        kappaMethod     {kappa_method};
"""
    if layers is not None:
        t, k = layers
        s += f"""        thicknessLayers ({t:g});
        kappaLayers     ({k:g});
"""
    s += f"""        value           uniform {value:g};
"""
    return s


def ambient_block():
    return f"""        type            externalWallHeatFluxTemperature;
        mode            coefficient;
        h               uniform {H_EXT:g};
        Ta              uniform {T_SOLID0:g};
        kappaMethod     solidThermo;
        value           uniform {T_SOLID0:g};
"""


def t_field_solid(tag, patches, region):
    bf = []
    for p in patches:
        if p == "ambient":
            bf.append(f"    {p}\n    {{\n{ambient_block()}    }}\n")
        elif region == "cells" and p.startswith("cells_to_"):
            # TIM resistance must be specified on BOTH sides of a coupled
            # interface: each patch computes its own face temperature and flux
            # from its neighbour, and mismatched layers make the two interface
            # heat fluxes inconsistent (energy is not conserved). With the same
            # layers on both sides each side sees the same total conductance.
            layers = (TIM_THICKNESS, TIM_K) if p == "cells_to_plate" else None
            bf.append(f"    {p}\n    {{\n{coupled_block('T', 'solidThermo', T_SOLID0, layers)}    }}\n")
        elif region == "plate" and p.startswith("plate_to_"):
            layers = (TIM_THICKNESS, TIM_K) if p == "plate_to_cells" else None
            bf.append(f"    {p}\n    {{\n{coupled_block('T', 'solidThermo', T_SOLID0, layers)}    }}\n")
        else:
            raise RuntimeError(f"unexpected patch {p} in {region}")
    return foam("volScalarField", "T") + f"""dimensions      [0 0 0 1 0 0 0];
internalField   uniform {T_SOLID0:g};
boundaryField
{{
{''.join(bf)}}}

// ************************************************************************* //
"""


def t_field_coolant(patches):
    bf = []
    for p in patches:
        if p == "inlet":
            bf.append(f"""    {p}
    {{
        type            fixedValue;
        value           uniform {T_COOL_IN:g};
    }}
""")
        elif p == "outlet":
            bf.append(f"""    {p}
    {{
        type            inletOutlet;
        inletValue      uniform {T_COOL_IN:g};
        value           uniform {T_COOL_IN:g};
    }}
""")
        elif p.startswith("coolant_to_"):
            bf.append(f"    {p}\n    {{\n{coupled_block('T', 'fluidThermo', T_COOL_IN)}    }}\n")
        else:
            raise RuntimeError(f"unexpected coolant T patch {p}")
    return foam("volScalarField", "T") + f"""dimensions      [0 0 0 1 0 0 0];
internalField   uniform {T_COOL_IN:g};
boundaryField
{{
{''.join(bf)}}}

// ************************************************************************* //
"""


def p_field_solid(patches):
    bf = "\n".join(
        f"    {p}\n    {{\n        type            calculated;\n"
        f"        value           uniform 1e5;\n    }}" for p in patches)
    return foam("volScalarField", "p") + f"""dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 1e5;
boundaryField
{{
{bf}
}}

// ************************************************************************* //
"""


def u_field_coolant(patches):
    bf = []
    for p in patches:
        if p == "inlet":
            bf.append(f"""    {p}
    {{
        type            fixedValue;
        value           uniform ({U_INLET:.8g} 0 0);
    }}
""")
        elif p == "outlet":
            bf.append("""    outlet
    {
        type            inletOutlet;
        inletValue      uniform (0 0 0);
        value           uniform (0 0 0);
    }
""")
        elif p.startswith("coolant_to_"):
            bf.append(f"""    {p}
    {{
        type            noSlip;
    }}
""")
        else:
            raise RuntimeError(f"unexpected U patch {p}")
    return foam("volVectorField", "U") + f"""dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({U_INLET:.8g} 0 0);
boundaryField
{{
{''.join(bf)}}}

// ************************************************************************* //
"""


def prgh_field_coolant(patches):
    bf = []
    for p in patches:
        if p == "inlet":
            bf.append("""    inlet
    {
        type            fixedFluxPressure;
        value           uniform 0;
    }
""")
        elif p == "outlet":
            bf.append("""    outlet
    {
        type            fixedValue;
        value           uniform 0;
    }
""")
        elif p.startswith("coolant_to_"):
            bf.append(f"""    {p}
    {{
        type            fixedFluxPressure;
        value           uniform 0;
    }}
""")
        else:
            raise RuntimeError(f"unexpected p_rgh patch {p}")
    return foam("volScalarField", "p_rgh") + f"""dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
{''.join(bf)}}}

// ************************************************************************* //
"""


def p_field_coolant(patches):
    bf = "\n".join(
        f"    {p}\n    {{\n        type            calculated;\n"
        f"        value           uniform 1e5;\n    }}" for p in patches)
    return foam("volScalarField", "p") + f"""dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 1e5;
boundaryField
{{
{bf}
}}

// ************************************************************************* //
"""


# ---- fvOptions -------------------------------------------------------------
def cover_source_block(zone, power_per_end_single_cell):
    q = power_per_end_single_cell / ZONE_VOL_SINGLE[zone[-1]]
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


def fv_options(cfg):
    blocks = []
    for zone, key in (("zoneA", "A"), ("zoneB", "B"), ("zoneC", "C")):
        vals = []
        for t, dod in zip(cfg["t_points"], DOD_POINTS):
            q = Q_ZONES[dod][key] * cfg["q_scale"]
            vals.append(f"                ({t:g} {q:.6f})")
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
{chr(10).join(vals)}
                );
            }}
            implicit none;
        }}
    }}
}}""")
    pc = R_COVER_OHM * cfg["current"] ** 2
    blocks.append(cover_source_block("zoneA", pc))
    blocks.append(cover_source_block("zoneC", pc))
    return foam("dictionary", "fvOptions") + "options\n{\n" + "\n\n".join(blocks) + "\n}\n\n// ************************************************************************* //\n"


def topo_set_dict():
    return foam("dictionary", "topoSetDict") + """actions
(
    {
        name    zoneA;
        type    cellSet;
        action  new;
        source  boxToCell;
        box     (-0.001 -0.12 -0.026) (0.060 0.12 0.13);
    }
    {
        name    zoneA;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        set     zoneA;
    }
    {
        name    zoneB;
        type    cellSet;
        action  new;
        source  boxToCell;
        box     (0.060 -0.12 -0.026) (0.890 0.12 0.13);
    }
    {
        name    zoneB;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        set     zoneB;
    }
    {
        name    zoneC;
        type    cellSet;
        action  new;
        source  boxToCell;
        box     (0.890 -0.12 -0.026) (0.961 0.12 0.13);
    }
    {
        name    zoneC;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        set     zoneC;
    }
);

// ************************************************************************* //
"""


# ---- mesh split ------------------------------------------------------------
def prepare_mesh():
    # system dictionaries needed by splitMeshRegions
    if os.path.exists(os.path.join(MESH, "system", "controlDict")):
        os.remove(os.path.join(MESH, "system", "controlDict"))
    write(os.path.join(MESH, "system", "controlDict"),
          foam("dictionary", "controlDict") + """application chtMultiRegionFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1;
deltaT 1;
writeControl runTime;
writeInterval 1;
""")
    write(os.path.join(MESH, "system", "fvSchemes"), system_fv_schemes_solid())
    write(os.path.join(MESH, "system", "fvSolution"),
          foam("dictionary", "fvSolution") + "PIMPLE { nOuterCorrectors 1; }\n")
    write(os.path.join(MESH, "constant", "regionProperties"),
          foam("dictionary", "regionProperties") + """regions
(
    fluid       (coolant)
    solid       (cells plate)
);

// ************************************************************************* //
""")
    os.makedirs(os.path.join(MESH, "0"), exist_ok=True)
    if not os.path.isfile(os.path.join(MESH, "constant", "cells", "polyMesh", "boundary")):
        subprocess.run(["splitMeshRegions", "-cellZonesOnly", "-overwrite"],
                       cwd=MESH, check=True)


def build_case(name, cfg):
    case = os.path.join(BASE, name)
    if os.path.isdir(case):
        shutil.rmtree(case)
    os.makedirs(os.path.join(case, "system"))
    os.makedirs(os.path.join(case, "constant"))
    os.makedirs(os.path.join(case, "0"))

    write(os.path.join(case, "system", "controlDict"), control_dict(cfg))
    write(os.path.join(case, "system", "fvSchemes"), system_fv_schemes_solid())
    write(os.path.join(case, "system", "fvSolution"), system_fv_solution_root())
    write(os.path.join(case, "constant", "regionProperties"),
          foam("dictionary", "regionProperties") + """regions
(
    fluid       (coolant)
    solid       (cells plate)
);

// ************************************************************************* //
""")
    write(os.path.join(case, "constant", "g"), gravity())

    # copy region meshes from the split mesh template
    for reg in REGIONS:
        src = os.path.join(MESH, "constant", reg, "polyMesh")
        dst = os.path.join(case, "constant", reg, "polyMesh")
        if not os.path.isdir(src):
            raise RuntimeError("missing split mesh " + src)
        shutil.copytree(src, dst)

    patches = {reg: patch_names(case, reg) for reg in REGIONS}
    for reg in REGIONS:
        print(name, reg, "patches:", patches[reg])

    # region dictionaries and initial/boundary fields
    write(os.path.join(case, "system", "cells", "fvSchemes"), system_fv_schemes_solid())
    write(os.path.join(case, "system", "cells", "fvSolution"), system_fv_solution_solid())
    write(os.path.join(case, "system", "plate", "fvSchemes"), system_fv_schemes_solid())
    write(os.path.join(case, "system", "plate", "fvSolution"), system_fv_solution_solid())
    write(os.path.join(case, "system", "coolant", "fvSchemes"), system_fv_schemes_fluid())
    write(os.path.join(case, "system", "coolant", "fvSolution"), system_fv_solution_fluid())

    for reg in ("cells", "plate"):
        write(os.path.join(case, "constant", reg, "thermophysicalProperties"),
              thermophysical_properties(reg))
        write(os.path.join(case, "constant", reg, "radiationProperties"),
              radiation_properties())
        write(os.path.join(case, "constant", reg, "fvOptions"),
              fv_options(cfg) if reg == "cells" else
              foam("dictionary", "fvOptions") + "// no sources in the plate\n")
        write(os.path.join(case, "0", reg, "T"),
              t_field_solid(reg, patches[reg], reg))
        write(os.path.join(case, "0", reg, "p"), p_field_solid(patches[reg]))

    write(os.path.join(case, "constant", "coolant", "thermophysicalProperties"),
          coolant_thermo())
    write(os.path.join(case, "constant", "coolant", "radiationProperties"),
          radiation_properties())
    write(os.path.join(case, "constant", "coolant", "turbulenceProperties"),
          turbulence_properties())
    write(os.path.join(case, "0", "coolant", "T"), t_field_coolant(patches["coolant"]))
    write(os.path.join(case, "0", "coolant", "U"), u_field_coolant(patches["coolant"]))
    write(os.path.join(case, "0", "coolant", "p_rgh"),
          prgh_field_coolant(patches["coolant"]))
    write(os.path.join(case, "0", "coolant", "p"),
          p_field_coolant(patches["coolant"]))

    # zoneA/B/C cellZones in the cells region
    write(os.path.join(case, "system", "cells", "topoSetDict"), topo_set_dict())
    subprocess.run(["topoSet", "-region", "cells"], cwd=case, check=True,
                   stdout=subprocess.DEVNULL)

    # quick zone size check
    zpath = os.path.join(case, "constant", "cells", "polyMesh", "cellZones")
    ztxt = open(zpath).read()
    print(name, "cellZones:", re.findall(r"(?m)^\s*(\w+)\s*$", ztxt.split("(", 1)[-1])[:6])
    print("built", case)


def main():
    prepare_mesh()
    for name, cfg in CASES.items():
        build_case(name, cfg)


if __name__ == "__main__":
    main()
