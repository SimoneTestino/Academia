"""Generate a neutral, three-dimensional steady jet in uniform crosswind (OpenCFD v2512)."""

import argparse
from itertools import product
from math import pi, sqrt
from pathlib import Path

RADIUS = (
    1.3058266937923513  # Circular-equivalent radius from the thermal reference case.
)
WIDTH = sqrt(pi) * RADIUS
WIND, JET = 3.0, 7.9
AXES = (
    (-45, -WIDTH / 2, WIDTH / 2, 240),
    (-55, -WIDTH / 2, WIDTH / 2, 55),
    (0, 60, 78, 150),
)
GRADES = ((0.14, 1, 24), (0.12, 1, 1 / 0.12), (0.14, 3.5, 5))
COUNTS = {
    "coarse": ((12, 4, 33), (12, 4, 12), (14, 10, 10)),
    "base": ((16, 6, 48), (17, 6, 17), (20, 15, 15)),
}
PATCHES = ("inlet", "outlet", "sides", "lid", "ground", "stack", "mouth")
SOLID = (1, 1, 0)
OFFSETS = (
    (0, 0, 0),
    (1, 0, 0),
    (1, 1, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 0, 1),
    (1, 1, 1),
    (0, 1, 1),
)
FACES = (
    (0, 4, 7, 3),
    (1, 2, 6, 5),
    (0, 1, 5, 4),
    (3, 7, 6, 2),
    (0, 3, 2, 1),
    (4, 5, 6, 7),
)
DIRECTIONS = ((-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1))


def seq(numbers):
    return "(" + " ".join(str(n) for n in numbers) + ")"


def mesh(resolution):
    vertices = list(product(range(4), repeat=3))
    vertex_id = {v: i for i, v in enumerate(vertices)}
    coordinates = [seq(AXES[j][v[j]] for j in range(3)) for v in vertices]
    blocks = []
    patches = {name: [] for name in PATCHES}
    for block in product(range(3), repeat=3):
        if block == SOLID:
            continue
        vs = [
            vertex_id[tuple(a + b for a, b in zip(block, offset))] for offset in OFFSETS
        ]
        cells = seq(COUNTS[resolution][j][block[j]] for j in range(3))
        grading = seq(GRADES[j][block[j]] for j in range(3))
        blocks.append(f"hex {seq(vs)} {cells} simpleGrading {grading}")
        for i, direction in enumerate(DIRECTIONS):
            neighbour = tuple(a + b for a, b in zip(block, direction))
            if neighbour == SOLID:
                name = "mouth" if i == 4 else "stack"
            elif any(s < 0 or s > 2 for s in neighbour):
                name = ("inlet", "outlet", "sides", "sides", "ground", "lid")[i]
            else:
                continue
            patches[name].append(seq(vs[j] for j in FACES[i]))
    boundaries = []
    for name, faces in patches.items():
        kind = "wall" if name in {"ground", "stack"} else "patch"
        boundaries.append(f"{name} {{ type {kind}; faces ({' '.join(faces)}); }}")
    return (
        "scale 1;\nvertices (\n"
        + "\n".join(coordinates)
        + "\n);\nblocks (\n"
        + "\n".join(blocks)
        + "\n);\nedges ();\nboundary (\n"
        + "\n".join(boundaries)
        + "\n);\n"
    )


def write(case, subfolder, name, body, kind="dictionary"):
    folder = case / subfolder
    folder.mkdir(exist_ok=True, parents=True)
    (folder / name).write_text(
        f"FoamFile {{ version 2.0; format ascii; class {kind}; object {name}; }}\n{body}\n"
    )


def turbulence(speed, intensity, length):
    k = 1.5 * (intensity * speed) ** 2
    return k, 0.09**0.75 * k**1.5 / length


def generate(case, resolution, end):
    if case.exists() and any(case.iterdir()):
        raise ValueError(f"Destination must be new or empty: {case}")
    write(case, "system", "blockMeshDict", mesh(resolution))
    write(
        case,
        "system",
        "controlDict",
        f"""
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {end}; deltaT 1;
writeControl timeStep; writeInterval {end//2}; purgeWrite 2;
writeFormat ascii; writePrecision 9; writeCompression off; runTimeModifiable no;
functions {{
 markerTransport {{ type scalarTransport; libs (solverFunctionObjects); field marker;
 alphaD 1.0; alphaDt 1.42857142857; nCorr 2; tolerance 1e-8; resetOnStartUp false; executeControl timeStep;
 executeInterval 1; writeControl writeTime; }}
}}
""",
    )
    write(
        case,
        "system",
        "fvSchemes",
        """
ddtSchemes {default steadyState;}
gradSchemes {default cellLimited Gauss linear 1;}
divSchemes {default none; div(phi,U) bounded Gauss linearUpwind grad(U);
div(phi,marker) Gauss limitedLinear 1;
div(phi,k) bounded Gauss upwind; div(phi,epsilon) bounded Gauss upwind;
div((nuEff*dev2(T(grad(U))))) Gauss linear;}
laplacianSchemes {default Gauss linear corrected;}
interpolationSchemes {default linear;} snGradSchemes {default corrected;}
wallDist {method meshWave;}
""",
    )
    write(
        case,
        "system",
        "fvSolution",
        """
solvers {
p {solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.05;}
"(U|k|epsilon|marker)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0.05; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent no; }
relaxationFactors {fields {p 0.25;} equations {U 0.55; k 0.5; epsilon 0.5; marker 0.25;}}
""",
    )
    write(
        case,
        "constant",
        "transportProperties",
        "transportModel Newtonian; nu [0 2 -1 0 0 0 0] 1.5e-5;",
    )
    write(
        case,
        "constant",
        "turbulenceProperties",
        "simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs on; }",
    )

    def fixed(value):
        return f"type fixedValue; value uniform {value};"

    def inout(value):
        return f"type inletOutlet; inletValue uniform {value}; value uniform {value};"

    ki, ei = turbulence(WIND, 0.07, 5)
    kj, ej = turbulence(JET, 0.05, 0.07 * 2 * RADIUS)
    zg = "type zeroGradient;"
    wall = "type noSlip;"
    slip = "type slip;"
    calc = "type calculated; value uniform 0;"
    k_wall = "type kqRWallFunction; value uniform 0.01;"
    eps_wall = "type epsilonWallFunction; value uniform 0.01;"
    nut_wall = "type nutkWallFunction; value uniform 0;"
    values = {
        "p": ("0 2 -2 0 0 0 0", 0, [zg, fixed(0), zg, zg, zg, zg, zg]),
        "U": (
            "0 1 -1 0 0 0 0",
            f"({WIND} 0 0)",
            [
                fixed(f"({WIND} 0 0)"),
                inout(f"({WIND} 0 0)"),
                slip,
                slip,
                wall,
                wall,
                fixed(f"(0 0 {JET})"),
            ],
        ),
        "k": (
            "0 2 -2 0 0 0 0",
            ki,
            [fixed(ki), inout(ki), zg, zg, k_wall, k_wall, fixed(kj)],
        ),
        "epsilon": (
            "0 2 -3 0 0 0 0",
            ei,
            [fixed(ei), inout(ei), zg, zg, eps_wall, eps_wall, fixed(ej)],
        ),
        "nut": ("0 2 -1 0 0 0 0", 0, [calc, calc, zg, zg, nut_wall, nut_wall, calc]),
        "marker": ("0 0 0 0 0 0 0", 0, [fixed(0), inout(0), zg, zg, zg, zg, fixed(1)]),
    }
    for name, (dim, initial, bcs) in values.items():
        boundaries = "\n".join(
            f"{p} {{ {bc} }}" for p, bc in zip(PATCHES, bcs, strict=True)
        )
        write(
            case,
            "0",
            name,
            f"dimensions [{dim}]; internalField uniform {initial};\nboundaryField {{\n{boundaries}\n}}",
            "volVectorField" if name == "U" else "volScalarField",
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--resolution", choices=COUNTS, default="base")
    parser.add_argument("--iterations", type=int, default=800)
    args = parser.parse_args()
    if args.iterations < 2 or args.iterations % 2:
        parser.error(
            "Use a positive even iteration count for the two end-window snapshots."
        )
    generate(args.case, args.resolution, args.iterations)
