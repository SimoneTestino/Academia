"""Independent basin replay for the Bolzano tracer releases on 14 February 2017."""

import argparse
import csv
import hashlib
import io
import json
import os
import sys
import tempfile
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace
from zipfile import ZipFile

import numpy as np
from pyproj import Proj, Transformer
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "data"
DTM_URL = "https://geoservices9.civis.bz.it/geoserver/ows?service=WCS&version=2.0.1&request=GetCoverage&coverageId=p_bz-Elevation__DigitalTerrainModel-2.5m&format=image%2Ftiff&subset=E(670500,685500)&subset=N(5137500,5158500)&scaleFactor=0.25"
CATALOGUE = "https://data.civis.bz.it/it/dataset/modello-digitale-del-terreno-dtm-25m"
CRS = 25832
BBOX = [671000, 5138000, 685000, 5158000]
MAP = Transformer.from_crs(4326, CRS, always_xy=True).transform
TO_LL = Transformer.from_crs(CRS, 4326, always_xy=True).transform
LOCATION = (11.308716, 46.468249)
STACK = complex(*MAP(*LOCATION))
BASE = 247.0
START = datetime(2017, 2, 14, 7)
END = datetime(2017, 2, 14, 18)
SEG = 600
STEPS = int((END - START).total_seconds() // SEG)
FACES = [0, 10, 20, 35, 50, 70, 95, 125, 160, 205, 260, 330, 420, 540, 700]
LID = 3800.0
COAST = Path("Transport/Coastal_December")
SCENE = Path("Transport/December_Valley")


def ensure(ok, why):
    if not ok:
        raise ValueError(why)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def sha(p):
    return digest(p.read_bytes())


def read(p):
    return json.loads(p.read_bytes())


def save(p, r):
    tmp = p.with_suffix(".pending")
    tmp.write_text(
        json.dumps(
            r,
            sort_keys=True,
            allow_nan=False,
            ensure_ascii=False,
            separators=(",", ":"),
        )
        + "\n"
    )
    tmp.replace(p)


def activate(project):
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    coast = project / COAST
    analysis = coast / "Transient" / "Assimilation"
    sys.path[:0] = [
        str(project / "scripts"),
        str(project / SCENE / "scripts"),
        str(project / "Observations/Bolzano_Weather_Holdout"),
        str(project / "Observations/Bolzano_Replay"),
        str(project / "Observations/Bolzano_Sampling_Windows"),
        str(coast / "Transient" / "scripts"),
        str(coast / "Conditioning/scripts"),
        str(analysis / "scripts"),
    ]
    return coast


def env():
    out = os.environ.copy()
    if out.get("WIND_FOAM_LIBRARY_PATH"):
        out["DYLD_LIBRARY_PATH"] = out["WIND_FOAM_LIBRARY_PATH"]
    return out


def climate(i):
    return START + timedelta(seconds=i * SEG)


def arg():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "archives", "dem", "work"):
        p.add_argument(name, type=lambda v: Path(v).resolve())
    p.add_argument("--dx", type=int, choices=[250, 125], default=250)
    p.add_argument("--extend", action="store_true")
    p.add_argument("--write", action="store_true")
    return p


def prepare(a):
    global OUT
    a.bounds = list(BBOX)
    if a.extend:
        from extend import EXPANDED

        ensure(a.dx == 250, "Paired 250 m extension only")
        a.work = a.work / "extended"
        OUT = HERE / "data/extended"
        OUT.mkdir(exist_ok=True)
        a.bounds = list(EXPANDED)
    return a


def directory(a):
    return a.work / ("mesh-" + str(a.dx))


def subgrid(g):
    return (g[..., 0:-1, :-1] + g[..., 1:, :-1] + g[..., :-1, 1:] + g[..., 1:, 1:]) / 4


def interp(geo, column, xy):
    return RegularGridInterpolator((geo.y, geo.x), column, bounds_error=True)(
        np.array([[xy.imag, xy.real]])
    )[0]


def raster(a):
    import rasterio

    with rasterio.open(a.dem) as src:
        ensure(
            src.crs.to_epsg() == CRS and src.read_masks(1).min() == 255, "Invalid DTM"
        )
        arr = src.read(1).astype(float)
        transform = src.transform
        res = (transform.a, -transform.e)
        ensure(
            all(9.9 < v < 10.1 for v in res)
            and transform.b == transform.d == 0
            and np.isfinite(arr).all()
            and arr.min() > 0,
            "Coverage grid",
        )
    x = transform.c + res[0] * (np.arange(arr.shape[1]) + 0.5)
    y = transform.f - res[1] * (np.arange(arr.shape[0]) + 0.5)
    native = RegularGridInterpolator((y[::-1], x), arr[::-1])
    v, n, e, h = BBOX
    pts = np.dstack(
        np.meshgrid(np.arange(n, h + 1, a.dx), np.arange(v, e + 1, a.dx), indexing="ij")
    )
    # Smooth before sampling, from the same official grid. Keep the two scales separate.
    smoothed = gaussian_filter(
        arr, (a.dx * 0.5 / res[1], a.dx * 0.5 / res[0]), mode="nearest"
    )
    grid = RegularGridInterpolator((y[::-1], x), smoothed[::-1])(pts)
    return (
        grid,
        native,
        dict(
            catalogue=CATALOGUE,
            provider="Provincia Autonoma di Bolzano, Ufficio Pianificazione territoriale e cartografia",
            layer="Modello Digitale del Terreno (DTM 2,5m)",
            license="CC0",
            url=DTM_URL,
            tiff_sha256=sha(a.dem),
            sample_resolution_m=list(res),
            sigma_m=a.dx * 0.5,
            numerical_sha256=digest(arr.astype("<f4").tobytes()),
            shape=list(arr.shape),
        ),
    )


def operator(case):
    from solve import write

    patches = ("west", "east", "south", "north", "ground", "top")
    ubc = " ".join(
        k + " {type " + ("slip" if k == "ground" else "zeroGradient") + ";}"
        for k in patches
    )
    pbc = " ".join(
        k
        + (
            " {type zeroGradient;}"
            if k == "ground"
            else " {type fixedValue; value uniform 0;}"
        )
        for k in patches
    )
    write(
        case,
        "0/Uwrf",
        "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {"
        + ubc
        + "}",
        "volVectorField",
    )
    write(
        case,
        "0/correctionPotential",
        "dimensions [0 2 -1 0 0 0 0]; internalField uniform 0; boundaryField {"
        + pbc
        + "}",
        "volScalarField",
    )
    write(
        case,
        "system/fvSchemes",
        "ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default Gauss linear;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;} fluxRequired { default no; correctionPotential; }",
    )
    write(
        case,
        "system/fvSolution",
        "solvers { correctionPotential {solver GAMG; smoother GaussSeidel; tolerance 1e-12; relTol 0.;} }",
    )
    ctl = "application terrainPanel;startFrom startTime;startTime 0;stopAt endTime;endTime 1;deltaT 1;writeControl timeStep;writeInterval 1;writeFormat ascii;writePrecision 14;writeCompression off;runTimeModifiable no;"
    write(case, "system/controlDict", ctl)


def points(a):
    with ZipFile(a.archives / "series.zip") as z:
        rows = csv.DictReader(
            io.StringIO(z.read("datasets/BTEX_SF6.tab").decode().split("*/\n", 1)[1]),
            delimiter="\t",
        )
        out = {}
        for r in rows:
            xy = complex(*MAP(float(r["Longitude"]), float(r["Latitude"])))
            q = xy, float(r["Elevation [m a.s.l.]"])
            ensure(
                out.setdefault(r["Sample ID"], q) == q, "Reused ID at another position"
            )
    ensure(len(out) == 28, "Missing devices")
    return out


def grid(a):
    import solve
    from diagnostics import field, native_centres

    path = directory(a)
    ground, raw, ref = raster(a)
    if a.extend:
        from extend import altitudes

        ground, raw, ref = altitudes(a, ground, raw, ref)
    bounds = a.bounds
    if not path.exists():
        with tempfile.TemporaryDirectory(dir=a.work) as td:
            case = Path(td) / "basin"
            case.mkdir()
            # setup is used for mesh generation only. Its test vector never drives an air field.
            solve.LOWER = np.array(FACES, float)
            solve.LAYERS = len(FACES) + len(solve.UPPER_FRACTION) - 1
            geometry = dict(ground=ground, receipt=ref, bounds=bounds, lid_m=LID)
            forcing = dict(speed_m_s=1.0, from_deg=360.0, grid_convergence_deg=0.0)
            solve.setup(
                case,
                0,
                0,
                0.1,
                False,
                10,
                forcing=forcing,
                domain=geometry,
                prepare_only=True,
            )
            operator(case)
            for cmd in ("writeCellCentres", "writeCellVolumes"):
                solve.native(case, ["postProcess", "-func", cmd, "-time", "0"])
            case.rename(path)
    cfg = read(path / "input.json")
    nx, ny, nz = cfg["grid"]
    n = nx * ny * nz
    with np.load(path / "mesh_input.npz") as m:
        np.testing.assert_array_equal(m["ground_m"], ground)
        z = m["levels_m"]
    c = native_centres(path / "0/C", n)
    vol = field((path / "0/V").read_text(), "internalField", n)
    j, i = (np.floor(k / a.dx).astype(int) for k in (c[:, 1], c[:, 0]))
    ensure(
        i.min() == j.min() == 0
        and i.max() == nx - 1
        and j.max() == ny - 1
        and vol.min() > 0,
        "Cell geometry",
    )
    order = np.lexsort((c[:, 2], i, j))
    ids = order.reshape(ny, nx, nz)
    iy, ix = np.indices(ids.shape[:2])
    np.testing.assert_array_equal(i[ids[:, :, 0]], ix)
    np.testing.assert_array_equal(j[ids[:, :, 0]], iy)
    faces = subgrid(z).transpose(1, 2, 0)
    np.testing.assert_allclose(vol[ids], np.diff(faces, axis=-1) * a.dx**2, rtol=3.0e-8)
    base = faces[:, :, 0]
    agl = c[:, 2][ids] - base[:, :, None]
    ensure(np.diff(agl, axis=-1).min() > 0, "Inverted layer")
    # A warped face need not have its centre at the mean of the corners.
    # In a vertically extruded lower cell the face-centre offset contributes
    # one fourth of its z shift to the OpenFOAM cell centre. Use the actual C.
    from boundary_layer import addressing
    from diagnostics import patches

    owner = addressing(path / "constant/polyMesh")["ground"]
    face = field(
        patches((path / "0/Cz").read_text().split("boundaryField", 1)[1])["ground"],
        "value",
        nx * ny,
    )
    lookup = np.full(n, np.nan)
    lookup[owner] = face
    offset = (lookup[ids[..., 0]] - base) * 0.25
    ensure(
        np.isfinite(offset).all() and np.max(np.abs(offset)) < 0.5 * FACES[1],
        "Ground-face assignment",
    )
    pred = offset[..., None] + np.convolve(FACES, [0.5, 0.5], "valid")
    np.testing.assert_allclose(agl[:, :, : len(FACES) - 1], pred, rtol=0.0, atol=2.0e-6)
    x = bounds[0] + (np.arange(nx) + 0.5) * a.dx
    y = bounds[1] + (np.arange(ny) + 0.5) * a.dx
    xy = x[None, :] + 1j * y[:, None]
    ll = TO_LL(xy.real, xy.imag)
    rot = np.exp(1j * np.deg2rad(Proj(CRS).get_factors(*ll).meridian_convergence))
    audit = read(path / "input.json")
    check = (path / "log.checkMesh").read_text()
    ensure("Mesh OK." in check and audit["grid"] == [nx, ny, nz], "No mesh acceptance")
    reg = SimpleNamespace(
        x=x,
        y=y,
        dx=a.dx,
        xy=xy,
        ids=ids,
        vol=vol[ids],
        terrain=base,
        z=agl,
        rot=rot,
        case=path,
    )
    test = {}
    for s, (q, z0) in dict(**points(a), stack=(STACK, BASE)).items():
        v = interp(reg, base, q)
        i = int((q.real - bounds[0]) / a.dx)
        j = int((q.imag - bounds[1]) / a.dx)
        test[s] = dict(
            raw_minus_m=float(raw([[q.imag, q.real]])[0] - z0),
            cell_minus_m=float(base[j, i] - z0),
            interpolated_minus_m=float(v - z0),
            nearest=[i, j],
        )
    details = dict(
        source=ref,
        dimensions=[nx, ny, nz],
        cells=n,
        shape_utm32=bounds,
        lid=LID,
        levels_m=FACES,
        ground_m=[float(base.min()), float(base.max())],
        elevation_errors=test,
        mesh=sha(path / "constant/polyMesh/points"),
        first_layer_m=[float(agl[..., 0].min()), float(agl[..., 0].max())],
    )
    if a.write:
        save(OUT / ("mesh-" + str(a.dx) + ".json"), details)
    ensure(
        read(OUT / ("mesh-" + str(a.dx) + ".json")) == details,
        "Grid checksum or station-cell change",
    )
    return reg


if __name__ == "__main__":
    a = prepare(arg().parse_args())
    activate(a.project)
    a.work.mkdir(exist_ok=True, parents=True)
    b = grid(a)
    print(
        "Mesh",
        a.dx,
        b.ids.size,
        np.round(b.terrain.min(), 2),
        np.round(b.terrain.max(), 2),
    )
