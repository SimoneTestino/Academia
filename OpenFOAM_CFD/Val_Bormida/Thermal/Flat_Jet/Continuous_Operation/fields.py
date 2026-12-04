"""Verify continuous-source solutions, compare late times and export final native cells."""
import argparse
import base64
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from volume import field

STEP = 0.3
SHAPE = (40, 20, 60)  # z, y, x
N = 47976
ORIGIN = np.array([0., -3., 0.])
FIELDS = dict(temperature=dict(min=294, max=312, unit="K"),
              tracer=dict(min=0, max=1, unit="c/c0"),
              speed=dict(min=0, max=2.5, unit="m/s"))

def encode(values, index, spec):
    lo, hi = spec["min"], spec["max"]
    assert values.min() >= lo-2.e-5 and values.max() <= hi+2.e-5
    output = np.full(SHAPE, 255, dtype=np.uint8)
    output[index] = np.rint(np.clip((values-lo)/(hi-lo), 0, 1)*254).astype(np.uint8)
    assert (output == 255).sum() == np.prod(SHAPE)-N
    decoded = output[index].astype(float)/254*(hi-lo)+lo
    assert np.abs(decoded-values).max() <= (hi-lo)/508+2.e-5
    return base64.b64encode(output.tobytes()).decode()

def volume_file(directory, ambient, t, marker, speed, index):
    import openvdb as vdb
    directory.mkdir(exist_ok=True, parents=True)
    file = directory/"field_0001.vdb"
    transform = vdb.createLinearTransform(STEP)
    transform.postTranslate(tuple(ORIGIN+STEP/2))
    xyz = tuple(reversed(index))
    arrays = {"marker":marker,"temperature_K":t,"thermal_fraction":(t-ambient)/18.,
              "speed_m_s":speed,"density":marker}
    grids = []
    for name, values in arrays.items():
        dense = np.zeros(tuple(reversed(SHAPE)), dtype=np.float32)
        dense[xyz] = values
        grid = vdb.FloatGrid()
        grid.name = name
        grid.transform = transform
        grid.gridClass = vdb.GridClass.FOG_VOLUME
        grid.copyFromArray(dense)
        grids.append(grid)
    vdb.write(str(file), grids=grids)
    for name, values in arrays.items():
        check = np.zeros(tuple(reversed(SHAPE)), dtype=np.float32)
        vdb.read(str(file), name).copyToArray(check)
        assert np.array_equal(check[xyz], values.astype(np.float32))

def one(ambient, vdb_output):
    case = HERE/"runs"/f"A{ambient}"
    check = (case/"log.checkMesh").read_text()
    log = gzip.decompress((case/"log.solve.gz").read_bytes()).decode()
    assert "Mesh OK." in check and re.search(r"cells:\s+47976\b",check)
    assert log.rstrip().endswith("End") and re.search(r"^Time = 120\s*$",log,re.M)
    centres = field(case/"0/C", N, 3)
    ix = np.rint((centres-ORIGIN)/STEP-.5).astype(int)
    index = tuple(ix.T[::-1])
    assert np.allclose(ORIGIN+(ix+.5)*STEP, centres) and len(np.unique(ix, axis=0)) == N
    samples = []
    changes = []
    previous = None
    for sec in (90,100,110,120):
        time_dir = case/str(sec)
        t = field(time_dir/"T", N, 1)
        marker = field(time_dir/"marker", N, 1)
        velocity = field(time_dir/"U", N, 3)
        speed = np.linalg.norm(velocity, axis=1)
        excess = t-ambient
        assert t.min() >= ambient-2.e-5 and t.max() <= 312.00002
        assert marker.min() >= -1.e-7 and marker.max() <= 1.0000001
        gas_weight = marker.sum()
        assert gas_weight > 0
        # The plane nearest 5.4 m downstream is between two columns. Average adjacent columns symmetrically.
        section = np.isclose(abs(centres[:,0]-10.5), STEP/2)
        assert section.sum() == 2*SHAPE[0]*SHAPE[1]
        z = centres[section,2]
        samples.append(dict(t_s=sec,marker_inventory_m3=float(gas_weight*STEP**3),
            integrated_excess_K_m3=float(excess.sum()*STEP**3),
            marker_centroid_z_m_at_x10p5=float(np.average(z,weights=marker[section])),
            heat_centroid_z_m_at_x10p5=float(np.average(z,weights=excess[section]))))
        if previous is not None:
            m0, e0, u0 = previous
            changes.append(dict(t_s=sec,
                relative_L1_marker=float(np.abs(marker-m0).sum()/m0.sum()),
                relative_L1_excess=float(np.abs(excess-e0).sum()/e0.sum()),
                relative_velocity_change=float(np.linalg.norm(velocity-u0,axis=1).sum()/np.linalg.norm(u0,axis=1).sum())))
        previous = marker, excess, velocity
    passed = all(row["relative_L1_marker"]<=.02 and row["relative_L1_excess"]<=.02 and row["relative_velocity_change"]<=.01 for row in changes)
    fields = dict(temperature=t,tracer=marker,speed=speed)
    frame = {"t_s":120, **{k:encode(v, index, FIELDS[k]) for k,v in fields.items()}}
    if vdb_output:
        volume_file(HERE/"vdb"/f"A{ambient}", ambient, t, marker, speed, index)
    case_id = f"A{ambient}"
    run = dict(id=case_id,ambient_temperature_K=ambient,wind_m_s=.7,source_temperature_K=312,
        source_density_kg_m3=101325/(287.05*312),beta_mode="active",frames=[frame])
    audit = dict(id=case_id,beta_per_K=1/ambient,max_relative_temperature_contrast=(312-ambient)/ambient,
        late_window_pass=passed,samples=samples,interval_changes=changes,
        max_Courant=max(float(v) for v in re.findall(r"Courant Number mean:\s*\S+ max:\s*([\d.eE+\-]+)",log)),
        native_field_sha256={k:hashlib.sha256((case/"120"/k).read_bytes()).hexdigest() for k in ("marker","T","U","phi")})
    return run,audit

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vdb", action="store_true")
    args = parser.parse_args()
    pairs = [one(k,args.vdb) for k in (294,300,306)]
    axes = {name:(origin+(np.arange(count)+.5)*STEP).round(3).tolist()
            for name, origin, count in zip(("x_m","y_m","z_m"),ORIGIN,reversed(SHAPE))}
    out = HERE/"assets"
    out.mkdir(exist_ok=True)
    diag = dict(native_cells=N,late_times_s=[90,100,110,120],
        criterion="For each of three 10 s intervals: relative L1 change in marker and temperature excess <= 0.02 and relative sum of vector velocity differences <= 0.01. The denominator is the preceding field norm. Engineering repeatability diagnostic for this finite window, not a proof of stationarity.",
        cases=[b for a,b in pairs])
    payload = dict(schema=1,axes=axes,fields=FIELDS,cases=[a for a,b in pairs],
        source=dict(solver="OpenCFD OpenFOAM v2512 buoyantBoussinesqPimpleFoam + scalarTransport",
            domain_m=[18,6,12],duct_bounds_m=[[4.8,-.3,0],[5.4,.3,1.8]],mouth_xy_m=[5.1,0],
            mouth_area_m2=.36,exit_speed_m_s=1.5,volume_flow_m3_s=.54,source_temperature_K=312,
            ambient_temperature_K_by_case=[294,300,306],reference_pressure_Pa=101325,native_cell_m=.30,
            web_cell_m=.30,order="zyx",solver_times_s=[120],native_cells=N,
            numerical_scope="Flat laboratory with a continuously imposed inlet. Two cells per side of the mouth. The last solved snapshot is visualised against the same physical colour scales for every ambient temperature."))
    data = (json.dumps(payload,separators=(",",":"),allow_nan=False)+"\n").encode()
    (out/"explorer.json").write_bytes(data)
    diag["explorer_sha256"] = hashlib.sha256(data).hexdigest()
    (out/"stability.json").write_text(json.dumps(diag,indent=2,allow_nan=False)+"\n")
    for row in diag["cases"]:
        print(row["id"],row["late_window_pass"],row["samples"][-1],row["interval_changes"][-1])

if __name__ == "__main__":
    main()
