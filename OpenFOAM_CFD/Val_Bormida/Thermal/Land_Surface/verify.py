"""Read back every 3D subset and check storage, signed energy exchange, units and time refinement."""
from pathlib import Path
import base64,hashlib,json
import numpy as np
HERE=Path(__file__).resolve().parent
def check():
    d=json.loads((HERE/"assets/index.json").read_text())
    out={"solver":d["solver"],"cases":{}}
    def energy(x):
        checkpoints=x["checkpoints"]
        assert [r["t_s"] for r in checkpoints]==d["times_s"]
        for f in checkpoints[1:]:
            a,b,c,e=[np.asarray(f[k]) for k in ("supplied_surface_J","returned_to_ground_J","outward_air_J","stored_J")]
            assert np.all(a>0) and np.all(b>=0) and np.all(c>=0)
            np.testing.assert_allclose(a-b-c,e,rtol=3e-12)
        return float(np.max(np.abs([x["relative_energy_error"] for x in checkpoints])))
    out["largest_relative_energy_error"]=max(map(energy,[d["primary"],*d["sensitivity"].values()]))
    p=np.asarray(d["primary"]["checkpoints"][-1]["peak_delta_degC"])
    p2=np.asarray(d["sensitivity"]["half_time_step"]["checkpoints"][-1]["peak_delta_degC"])
    out["max_change_in_peak_on_halving_dt_degC"]=float(np.max(abs(p-p2)))
    assert out["max_change_in_peak_on_halving_dt_degC"]<.0001
    for key,v in d["cases"].items():
        f=HERE/"assets"/v["file"];assert hashlib.sha256(f.read_bytes()).hexdigest()==v["sha256"]
        case=json.loads(f.read_text());z=np.asarray(case["z_centres_m"]);ground=np.asarray(case["ground_cell_m"])
        assert np.all(z[0]>ground) and np.all(np.diff(z,axis=0)>0)
        assert np.sum(case["heated_ground_mask_yx"])==64 and np.shape(case["heated_ground_mask_yx"])==(12,12)
        maximum=np.zeros(4)
        for i,rec in enumerate(case["frames"]):
            raw=np.frombuffer(base64.b64decode(rec["delta_degC_f32_base64"]),"<f4").reshape(rec["shape_zyx"])
            assert raw.shape==(12,12,12) and np.all(np.isfinite(raw)) and raw.min()>=0 and raw.max()<=d["common_colour_scale_degC"][1]
            assert raw.max()==rec["cut_max_degC"] and rec["seconds"]==d["times_s"][i]
            maximum[i]=raw.max()
        assert maximum[0]==0 and np.all(np.diff(maximum)>0)
        out["cases"][key]={"native_subset_cells_per_frame":1728,"four_frame_values":6912,"maxima_degC":maximum.tolist(),
                           "lowest_layer_centre_height_agl_m":[float(np.min(z[0]-ground)),float(np.max(z[0]-ground))]}
    # Closed, single, well-mixed control volume: compare the same heat-exchange law and RK2 polynomial to its exact solution.
    scale=8/1206/15;step=d["primary"]["dt_s"];count=d["primary"]["total_steps"];x=0
    for _ in range(count):
        y=x+step*scale*(2-x);x=.5*x+.5*(y+step*scale*(2-y))
    exact=2*(1-np.exp(-scale*step*count));out["analytic_closed_cell_error_degC"]=abs(x-exact)
    assert abs(x-exact)<.0001
    (HERE/"verification.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
if __name__=="__main__":check()
