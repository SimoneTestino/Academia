"""Generate a full-scale, continuously heated reference stack in quiescent air."""

import argparse
from math import cos, exp, pi, radians, sin, sqrt
from pathlib import Path
import re
import shutil
import subprocess

# The nominal flow and both exit speeds are published in Falocchi et al. (2020).
# Normal and outlet flows refer to an assumed identical water basis and pressure.
Q_NORMAL = 100_000 / 3600
T_NORMAL, T_OUT, T_AMBIENT = 273.15, 413.15, 283.15
P_GROUND, G, R_AIR = 101325.0, 9.80665, 287.05
HEIGHT, SPEED = 60.0, 7.9
P_LIP = P_GROUND * exp(-G * HEIGHT / (R_AIR * T_AMBIENT))
Q_ACTUAL = Q_NORMAL * T_OUT / T_NORMAL * P_GROUND / P_LIP
RADIUS = sqrt(Q_ACTUAL / (pi * SPEED))
HALF_ANGLE = radians(2)


def write(folder, name, kind, body):
    folder.mkdir(exist_ok=True, parents=True)
    (folder / name).write_text(
        f"FoamFile {{ version 2.0; format ascii; class {kind}; object {name}; }}\n{body}\n"
    )


def mesh(n):
    radii = [0, RADIUS, 5 * RADIUS, 32 * RADIUS]
    heights = [0, HEIGHT, HEIGHT + 12 * RADIUS, HEIGHT + 70 * RADIUS]
    vertices, identifiers = [], {}

    def vertex(ir, sign, iz):
        key = (ir, sign if ir else 0, iz)
        if key not in identifiers:
            identifiers[key] = len(vertices)
            r = radii[ir]
            vertices.append(
                f"({r * cos(HALF_ANGLE):.12g} {sign * r * sin(HALF_ANGLE):.12g} {heights[iz]:.12g})"
            )
        return identifiers[key]

    blocks = []
    patches = {
        x: []
        for x in ("exit", "solid", "openSides", "upper", "wedgeFront", "wedgeBack")
    }

    def face(indices):
        return "(" + " ".join(map(str, indices)) + ")"

    for iz in range(3):
        for ir in range(3):
            if ir == 0 and iz == 0:
                continue
            v = [
                vertex(i, s, k)
                for k in (iz, iz + 1)
                for i, s in ((ir, -1), (ir + 1, -1), (ir + 1, 1), (ir, 1))
            ]
            nr = [n, 2 * n, 4 * n][ir]
            nz = [4 * n, 6 * n, 8 * n][iz]
            blocks.append(
                f"hex {face(v)} ({nr} 1 {nz}) simpleGrading ({[1, 3, 7][ir]} 1 {[0.20, 1.8, 5][iz]})"
            )

            def append(name, indices):
                patches[name].append(face(v[i] for i in indices))

            append("wedgeFront", [0, 1, 5, 4])
            append("wedgeBack", [3, 7, 6, 2])
            if iz == 0:
                append("solid", [0, 3, 2, 1])
            if ir == 1 and iz == 0:
                append("solid", [0, 4, 7, 3])
            if ir == 0 and iz == 1:
                append("exit", [0, 3, 2, 1])
            if ir == 2:
                append("openSides", [1, 2, 6, 5])
            if iz == 2:
                append("upper", [4, 5, 6, 7])
    boundaries = []
    for name, faces in patches.items():
        typ = (
            "wedge"
            if name.startswith("wedge")
            else "wall"
            if name == "solid"
            else "patch"
        )
        boundaries.append(f"{name} {{ type {typ}; faces ({' '.join(faces)}); }}")
    return (
        "scale 1;\nvertices ("
        + "\n".join(vertices)
        + ");\nblocks ("
        + "\n".join(blocks)
        + ");\nedges ();\nboundary ("
        + "\n".join(boundaries)
        + ");\n"
    )


def generate(case, n, duration, outlet_temperature):
    system, constant, fields = (case / k for k in ("system", "constant", "0"))
    write(system, "blockMeshDict", "dictionary", mesh(n))
    write(
        system,
        "controlDict",
        "dictionary",
        f"""application buoyantPimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {duration}; deltaT 0.01; adjustTimeStep yes; maxCo 0.65; maxDeltaT 0.25;
writeControl adjustableRunTime; writeInterval {duration / 4:g}; purgeWrite 2;
writeFormat ascii; writePrecision 9; writeCompression off; runTimeModifiable no;""",
    )
    write(
        system,
        "fvSchemes",
        "dictionary",
        """ddtSchemes {default Euler;}
gradSchemes {default cellLimited Gauss linear 1;}
divSchemes {default none; div(phi,U) Gauss upwind; div(phi,h) Gauss upwind;
div(phi,K) Gauss upwind; div(phi,k) Gauss upwind; div(phi,epsilon) Gauss upwind;
div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;}
laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;}
snGradSchemes {default corrected;} wallDist {method meshWave;}""",
    )
    write(
        system,
        "fvSolution",
        "dictionary",
        """solvers {
"rho.*" { solver diagonal; }
p_rgh {solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.02;}
p_rghFinal { $p_rgh; relTol 0; }
"(U|h|k|epsilon)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.03; }
"(U|h|k|epsilon)Final" { $U; relTol 0; }}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; }
""",
    )
    write(
        constant,
        "thermophysicalProperties",
        "dictionary",
        """thermoType {type heRhoThermo; mixture pureMixture;
transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy;}
mixture {specie {molWeight 28.965;} thermodynamics {Cp 1005; Hf 0;} transport {mu 1.85e-5; Pr 0.71;}}""",
    )
    write(
        constant,
        "turbulenceProperties",
        "dictionary",
        "simulationType RAS; RAS {RASModel kEpsilon; turbulence on; printCoeffs on;}",
    )
    write(
        constant,
        "g",
        "uniformDimensionedVectorField",
        f"dimensions [0 1 -2 0 0 0 0]; value (0 0 {-G});",
    )

    def fixed(value):
        return f"type fixedValue; value uniform {value};"

    def openbc(value):
        return f"type inletOutlet; inletValue uniform {value}; value uniform {value};"

    def field(name, dims, value, inlet, solid, far):
        typ = "volVectorField" if name == "U" else "volScalarField"
        write(
            fields,
            name,
            typ,
            f"""dimensions [{dims}]; internalField uniform {value};
boundaryField {{ exit {{ {inlet} }} solid {{ {solid} }} openSides {{ {far} }} upper {{ {far} }}
wedgeFront {{type wedge;}} wedgeBack {{type wedge;}} defaultFaces {{type empty;}} }}""",
        )

    zgrad = "type zeroGradient;"
    calc = "type calculated; value $internalField;"
    flux = "type fixedFluxPressure; value $internalField;"
    pressure_calc = f"type calculated; value uniform {P_GROUND};"
    field("p", "1 -1 -2 0 0 0 0", P_GROUND, pressure_calc, pressure_calc, pressure_calc)
    field("p_rgh", "1 -1 -2 0 0 0 0", P_GROUND, flux, flux, fixed(P_GROUND))
    field(
        "U",
        "0 1 -1 0 0 0 0",
        "(0 0 0)",
        fixed(f"(0 0 {SPEED})"),
        "type noSlip;",
        "type pressureInletOutletVelocity; value uniform (0 0 0);",
    )
    field(
        "T",
        "0 0 0 1 0 0 0",
        T_AMBIENT,
        fixed(outlet_temperature),
        zgrad,
        openbc(T_AMBIENT),
    )
    k = 1.5 * (0.05 * SPEED) ** 2
    eps = 0.09**0.75 * k**1.5 / (0.07 * 2 * RADIUS)
    field(
        "k",
        "0 2 -2 0 0 0 0",
        0.001,
        fixed(k),
        "type kqRWallFunction; value $internalField;",
        openbc(0.001),
    )
    field(
        "epsilon",
        "0 2 -3 0 0 0 0",
        0.0001,
        fixed(eps),
        "type epsilonWallFunction; value $internalField;",
        openbc(0.0001),
    )
    field(
        "nut",
        "0 2 -1 0 0 0 0",
        0,
        calc,
        "type nutkWallFunction; value $internalField;",
        calc,
    )
    field(
        "alphat",
        "1 -1 -1 0 0 0 0",
        0,
        calc,
        "type compressible::alphatWallFunction; Prt 0.85; value $internalField;",
        calc,
    )


def initialise_pressure(case):
    # The boundary receives the undisturbed ambient *static* pressure at face height.
    centres = (case / "0/C").read_text()

    def pressures(text):
        found = re.search(
            r"nonuniform List<vector>\s+(\d+)\s*\((.*?)\)\s*;", text, re.S
        )
        vectors = re.findall(r"\(([^()]+)\)", found[2])
        assert len(vectors) == int(found[1])
        values = [
            P_GROUND * exp(-G * float(row.split()[2]) / (R_AIR * T_AMBIENT))
            for row in vectors
        ]
        return (
            "nonuniform List<scalar> "
            + str(len(values))
            + "(\n"
            + "\n".join(f"{v:.11g}" for v in values)
            + "\n)"
        )

    path = case / "0/p"
    initial = pressures(centres.split("boundaryField", 1)[0])
    path.write_text(
        path.read_text().replace(
            f"internalField uniform {P_GROUND};", f"internalField {initial};"
        )
    )
    path = case / "0/p_rgh"
    field = path.read_text()
    for patch in ("openSides", "upper"):
        data = centres.split(patch, 1)[1].split("}", 1)[0]
        field = field.replace(
            f"{patch} {{ type fixedValue; value uniform {P_GROUND}; }}",
            f"{patch} {{ type prghPressure; p {pressures(data)}; value uniform {P_GROUND}; }}",
        )
    path.write_text(field)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--radial-cells", type=int, choices=(5, 8, 12), default=8)
    parser.add_argument("--duration", type=int, default=120)
    parser.add_argument(
        "--isothermal",
        action="store_true",
        help="Use ambient temperature at the same outlet speed and diameter",
    )
    args = parser.parse_args()
    if args.duration < 20:
        parser.error("Use at least 20 seconds")
    case = args.case.resolve()
    case.mkdir(parents=True, exist_ok=False)
    generate(
        case, args.radial_cells, args.duration, T_AMBIENT if args.isothermal else T_OUT
    )
    for command in (
        ["blockMesh"],
        ["checkMesh"],
        ["postProcess", "-func", "writeCellCentres", "-time", "0"],
        ["buoyantPimpleFoam"],
    ):
        if command[0] == "buoyantPimpleFoam":
            initialise_pressure(case)
        if not shutil.which(command[0]):
            raise RuntimeError(f"Source OpenCFD v2512 before running {command[0]}")
        with (case / ("log." + command[0])).open("w") as log:
            subprocess.run(
                command + ["-case", str(case)],
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
            )


if __name__ == "__main__":
    main()
