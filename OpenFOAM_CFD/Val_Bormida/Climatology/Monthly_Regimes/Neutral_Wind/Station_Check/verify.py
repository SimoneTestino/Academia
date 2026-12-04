"""Verify cohort sizes, independent scalar-error identities, and native sampling checks."""
import argparse
import json
from pathlib import Path

from evaluate import fit_line, metrics


def verify(data, spatial=None):
    assert fit_line([(1,4),(2,6),(3,8)]) == (2.,2.)
    assert fit_line([(1,4),(1,8)]) == (6.,0.)
    assert fit_line([(1,8),(3,4)]) == (6.,0.)
    score=metrics([1,1,1],[0,1,2])
    assert (score["over"],score["under"],score["ties"],score["bias"]) == (1,1,1,0.)
    assert data["periods"]["train"]["last_utc"] < data["periods"]["year_2025"]["first_utc"]
    assert data["periods"]["year_2025"]["last_utc"] < data["periods"]["nov_2026"]["first_utc"]
    assert data["catalogue_times_excluded"]==39 and len(data["input_sha256"])==13
    for phase,groups in data["scores"].items():
        total=groups["all"]
        for estimator,score in total.items():
            groups_for_model=[scores[estimator] for key,scores in groups.items() if key!="all"]
            n=sum(s["n"] for s in groups_for_model)
            assert n == score["n"] == (36 if phase=="catalogue" else data["periods"][phase]["n"])
            for key in ("over","ties","under"):
                assert sum(s[key] for s in groups_for_model)==score[key]
            assert score["over"]+score["under"]+score["ties"]==n
            for key,power in (("bias",1),("mae",1),("rmse",2)):
                pooled=sum(s["n"]*s[key]**power for s in groups_for_model)/n
                assert abs(pooled-score[key]**power)<1e-10
            assert score["rmse"]+1e-10 >= score["mae"] >= abs(score["bias"])-1e-10
        assert ("rans" in total) == (phase=="catalogue")
    if spatial:
        rans=data["scores"]["catalogue"]["all"]["rans"]
        a=spatial["scores"]["nearest"]
        assert spatial["n"]==len(set(r["id"] for r in spatial["rows"]))==rans["n"]
        for k in ("bias","mae","rmse"): assert abs(rans[k]-a[k]) < 0.000051
        for k in ("over","under","ties"): assert rans[k]==a[k]
        for k in ("nearest","interpolated"):
            assert spatial["scores"][k]==metrics([r["observed"] for r in spatial["rows"]],[r[k] for r in spatial["rows"]])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("comparison",type=Path)
    cli.add_argument("--spatial",type=Path)
    args=cli.parse_args()
    verify(json.loads(args.comparison.read_bytes()),json.loads(args.spatial.read_bytes()) if args.spatial else None)
    print("Cohort, grouping, error identities and available native-file checks passed.")
