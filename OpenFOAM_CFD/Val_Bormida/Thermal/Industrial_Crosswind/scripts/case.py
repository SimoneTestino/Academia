"""Generate the three-dimensional, heated industrial reference case for OpenCFD v2512."""

import argparse
import json
import math
import re
from collections import defaultdict
from pathlib import Path

X = [-380, -130, -48, -18, -5, 5, 45, 150, 560]
Y = [-270, -24, -5, 5, 24, 270]
Z = [0, 24, 48, 60, 78, 130, 300]
H = 60.0
T0, TJ, UJ = 283.15, 413.15, 7.9
P0, G, R = 101325.0, 9.80665, 287.05
Q = (100000 / 3600) * (TJ / 273.15) * math.exp(G * H / (R * T0))
RADIUS = math.sqrt(Q / (math.pi * UJ))
HALLS = [(-130, -48, -24, 24, 48), (-48, -18, -24, 24, 24)]
FACILITY = "https://www.eco-center.it/images/pdf/impianti/termovalorizzatore/page/eco-2204144-fly-scheda-tecnica-termovalorizzatore-bolzano-it-web-def.pdf#page=2"
BTEX = "https://essd.copernicus.org/articles/12/277/2020/"


def write(case, sub, name, contents, kind="dictionary"):
    p = case / sub / name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(
        f"FoamFile {{ version 2.0; format ascii; class {kind}; object {name}; }}\n"
        + contents
        + "\n"
    )


def seq(values):
    return "(" + " ".join(str(x) for x in values) + ")"


def mesh(coarse=False, high=False):
    z_faces = Z + [800] if high else Z
    nx, ny, nz = [11, 10, 5, 5, 6, 12, 12, 16], [11, 5, 6, 5, 11], [6, 7, 6, 12, 12, 13]
    if coarse:
        nx, ny, nz = [
            [max(3, round(n * 0.75)) for n in group] for group in (nx, ny, nz)
        ]
    circ = nx[4]
    assert circ == ny[2]
    gx, gy, gz = (
        [0.2, 1, 1, 0.4, 1, 4, 1.8, 3],
        [0.15, 0.4, 1, 2.5, 6.67],
        [1, 1, 0.55, 2.4, 1.8, 3],
    )
    if high:
        nz.append(16 if coarse else 22)
        gz.append(1.7)
    vertices, ids, blocks, faces, arcs = [], {}, [], {}, {}

    def vert(pt):
        if pt not in ids:
            ids[pt] = len(vertices)
            vertices.append(pt)
        return ids[pt]

    def block(points, z0, z1, cells, grades):
        vs = [vert((*pt, z)) for z in (z0, z1) for pt in points]
        blocks.append(f"hex {seq(vs)} {seq(cells)} simpleGrading {seq(grades)}")
        for idx in (
            (0, 3, 2, 1),
            (4, 5, 6, 7),
            (0, 1, 5, 4),
            (1, 2, 6, 5),
            (2, 3, 7, 6),
            (3, 0, 4, 7),
        ):
            face = [vs[i] for i in idx]
            key = tuple(sorted(face))
            if key in faces:
                del faces[key]
            else:
                faces[key] = face

    def square(half):
        return [(-half, -half), (half, -half), (half, half), (-half, half)]

    inner = square(RADIUS * 0.40)
    lip = square(RADIUS / math.sqrt(2))
    outer = square(5)
    for k, (lo, hi) in enumerate(zip(z_faces, z_faces[1:])):
        for i, (xl, xr) in enumerate(zip(X, X[1:])):
            for j, (yl, yr) in enumerate(zip(Y, Y[1:])):
                if xl == yl == -5:
                    continue
                if any(
                    a <= xl and xr <= b and c <= yl and yr <= d and hi <= h
                    for a, b, c, d, h in HALLS
                ):
                    continue
                block(
                    [(xl, yl), (xr, yl), (xr, yr), (xl, yr)],
                    lo,
                    hi,
                    (nx[i], ny[j], nz[k]),
                    (gx[i], gy[j], gz[k]),
                )
        for side in range(4):
            nxt = (side + 1) % 4
            if lo >= H:
                block(
                    [lip[side], lip[nxt], inner[nxt], inner[side]],
                    lo,
                    hi,
                    (circ, max(2, round(circ / 2)), nz[k]),
                    (1, 1, gz[k]),
                )
            block(
                [outer[side], outer[nxt], lip[nxt], lip[side]],
                lo,
                hi,
                (circ, circ, nz[k]),
                (1, 0.24, gz[k]),
            )
            mx, my = [(0, -RADIUS), (RADIUS, 0), (0, RADIUS), (-RADIUS, 0)][side]
            for z in (lo, hi):
                a, b = vert((*lip[side], z)), vert((*lip[nxt], z))
                arcs[(a, b)] = (mx, my, z)
        if lo >= H:
            block(inner, lo, hi, (circ, circ, nz[k]), (1, 1, gz[k]))
    patches = defaultdict(list)
    for face in faces.values():
        ps = [vertices[n] for n in face]
        x, y, z = list(zip(*ps))
        if max(x) == min(x) == X[0]:
            patch = "inlet"
        elif max(x) == min(x) == X[-1]:
            patch = "outlet"
        elif max(y) == min(y) and y[0] in (Y[0], Y[-1]):
            patch = "symmetrySides"
        elif max(z) == min(z) == z_faces[-1]:
            patch = "top"
        elif max(z) == min(z) == H and all(
            math.hypot(a, b) <= RADIUS * 1.00001 for a, b in zip(x, y)
        ):
            patch = "mouth"
        else:
            patch = "walls"
        patches[patch].append(seq(face))
    assert len(patches["mouth"]) == 5
    boundary = []
    for name, fs in patches.items():
        kind = "wall" if name == "walls" else "patch"
        boundary.append(f"{name} {{ type {kind}; faces ({' '.join(fs)}); }}")
    return "\n".join(
        [
            "scale 1;",
            "vertices (" + " ".join(map(seq, vertices)) + ");",
            "blocks (\n" + "\n".join(blocks) + "\n);",
            "edges ("
            + " ".join(f"arc {a} {b} {seq(p)}" for (a, b), p in arcs.items())
            + ");",
            "boundary (" + "\n".join(boundary) + ");",
        ]
    )


def generate(case, iterations, coarse=False, speed=3, high=False):
    if not math.isfinite(speed) or speed <= 0 or iterations <= 0 or iterations % 2:
        raise ValueError("A positive crosswind and paired half-run diagnostics are required")
    inlet_speed = f"({speed:.15g} 0 0)"
    case.mkdir(parents=True, exist_ok=False)
    write(case, "system", "blockMeshDict", mesh(coarse, high))
    write(
        case,
        "system",
        "controlDict",
        f"""application buoyantSimpleFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime {iterations}; deltaT 1;
writeControl timeStep; writeInterval {iterations // 2}; purgeWrite 2;
writeFormat ascii; writePrecision 9; writeCompression off; runTimeModifiable yes;""",
    )
    write(
        case,
        "system",
        "fvSchemes",
        """ddtSchemes {default steadyState;}
gradSchemes {default cellLimited Gauss linear 1;}
divSchemes {default none; div(phi,U) bounded Gauss upwind; div(phi,h) bounded Gauss upwind;
div(phi,K) bounded Gauss upwind; div(phi,k) bounded Gauss upwind; div(phi,epsilon) bounded Gauss upwind;
div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;}
laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;}
snGradSchemes {default corrected;} wallDist {method meshWave;}""",
    )
    write(
        case,
        "system",
        "fvSolution",
        """solvers {
p_rgh {solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.02;}
"(U|h|k|epsilon)" {solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.05;}}
SIMPLE {momentumPredictor yes; nNonOrthogonalCorrectors 1;}
relaxationFactors {fields {p_rgh 0.25; rho 0.5;} equations {U 0.50; h 0.50; k 0.45; epsilon 0.45;}}""",
    )
    write(
        case,
        "constant",
        "g",
        f"dimensions [0 1 -2 0 0 0 0]; value (0 0 {-G});",
        "uniformDimensionedVectorField",
    )
    write(
        case,
        "constant",
        "thermophysicalProperties",
        """thermoType {type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy;}
mixture {specie {molWeight 28.965;} thermodynamics {Cp 1005; Hf 0;} transport {mu 1.85e-5; Pr 0.71;}}""",
    )
    write(
        case,
        "constant",
        "turbulenceProperties",
        "simulationType RAS; RAS {RASModel kEpsilon; turbulence on; printCoeffs on;}",
    )
    fixed = lambda v: f"type fixedValue; value uniform {v};"
    io = lambda v: f"type inletOutlet; inletValue uniform {v}; value uniform {v};"
    grad = "type zeroGradient;"
    calc = "type calculated; value $internalField;"
    flux = f"type fixedFluxPressure; value uniform {P0};"
    patches = ["inlet", "mouth", "outlet", "walls", "symmetrySides", "top"]

    def fld(name, dims, v, bc):
        kind = "volVectorField" if name == "U" else "volScalarField"
        write(
            case,
            "0",
            name,
            f"dimensions [{dims}]; internalField uniform {v};\nboundaryField {{\n"
            + "\n".join(f"{key} {{ {cond} }}" for key, cond in zip(patches, bc))
            + "\n}",
            kind,
        )

    fld("p", "1 -1 -2 0 0 0 0", P0, [f"type calculated; value uniform {P0};"] * 6)
    fld("p_rgh", "1 -1 -2 0 0 0 0", P0, [flux, flux, fixed(P0), flux, flux, flux])
    fld(
        "U",
        "0 1 -1 0 0 0 0",
        inlet_speed,
        [
            fixed(inlet_speed),
            fixed(f"(0 0 {UJ})"),
            f"type pressureInletOutletVelocity; value uniform {inlet_speed};",
            "type noSlip;",
            "type slip;",
            "type slip;",
        ],
    )
    fld("T", "0 0 0 1 0 0 0", T0, [fixed(T0), fixed(TJ), io(T0), grad, grad, grad])
    for name, dims, ambient, jet, wall in [
        (
            "k",
            "0 2 -2 0 0 0 0",
            1.5 * (speed * 0.07) ** 2,
            1.5 * (UJ * 0.05) ** 2,
            "kqRWallFunction",
        ),
        (
            "epsilon",
            "0 2 -3 0 0 0 0",
            0.09**0.75 * (1.5 * (speed * 0.07) ** 2) ** 1.5 / 5,
            0.09**0.75 * (1.5 * (UJ * 0.05) ** 2) ** 1.5 / (0.07 * 2 * RADIUS),
            "epsilonWallFunction",
        ),
    ]:
        fld(
            name,
            dims,
            ambient,
            [
                fixed(ambient),
                fixed(jet),
                io(ambient),
                f"type {wall}; value $internalField;",
                grad,
                grad,
            ],
        )
    fld(
        "nut",
        "0 2 -1 0 0 0 0",
        0,
        [calc, calc, calc, "type nutkWallFunction; value $internalField;", calc, calc],
    )
    fld(
        "alphat",
        "1 -1 -1 0 0 0 0",
        0,
        [
            calc,
            calc,
            calc,
            "type compressible::alphatWallFunction; Prt 0.85; value $internalField;",
            calc,
            calc,
        ],
    )
    (case / "geometry.json").write_text(
        json.dumps(
            dict(
                height_m=H,
                radius_m=RADIUS,
                halls_m=HALLS,
                domain_m=[[X[0], X[-1]], [Y[0], Y[-1]], [Z[0], 800 if high else Z[-1]]],
                ambient_C=T0 - 273.15,
                outlet_C=TJ - 273.15,
                wind_m_s=speed,
                outlet_m_s=UJ,
                nominal_Nm3_h=100000,
                actual_m3_s=Q,
                operator=FACILITY,
                experiment=BTEX,
            ),
            indent=2,
        )
        + "\n"
    )


def initialise(case):
    points = (case / "0/C").read_text()

    def static_pressures(text, reduced=False):
        found = re.search(
            r"nonuniform List<vector>\s+(\d+)\s*\((.*?)\)\s*;", text, re.S
        )
        heights = [
            float(vec.split()[2]) for vec in re.findall(r"\(([^()]+)\)", found[2])
        ]
        assert len(heights) == int(found[1])
        values = []
        for z in heights:
            p = P0 * math.exp(-G * z / (R * T0))
            values.append(p * (1 + G * z / (R * T0)) if reduced else p)
        return (
            "nonuniform List<scalar> "
            + str(len(values))
            + "(\n"
            + "\n".join(f"{v:.10g}" for v in values)
            + "\n)"
        )

    internal, boundary = points.split("boundaryField", 1)
    for name in ["p", "p_rgh"]:
        file = case / "0" / name
        content = file.read_text().replace(
            f"internalField uniform {P0};",
            "internalField " + static_pressures(internal, name == "p_rgh") + ";",
        )
        if name == "p_rgh":
            vals = static_pressures(boundary.split("outlet", 1)[1].split("}", 1)[0])
            content = content.replace(
                f"outlet {{ type fixedValue; value uniform {P0}; }}",
                f"outlet {{ type prghPressure; p {vals}; value uniform {P0}; }}",
            )
        file.write_text(content)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["build", "initialise"])
    cli.add_argument("case", type=Path)
    cli.add_argument("--iterations", type=int, default=800)
    cli.add_argument(
        "--coarse",
        action="store_true",
        help="Use the companion grid for numerical sensitivity",
    )
    cli.add_argument("--wind", type=float, default=3, help="Positive inlet speed in m/s")
    cli.add_argument("--high", action="store_true", help="Extend the mesh from 300 to 800 m with the lower grid unchanged")
    args = cli.parse_args()
    if args.action == "build":
        generate(args.case, args.iterations, args.coarse, args.wind, args.high)
    else:
        initialise(args.case)
