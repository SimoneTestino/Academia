"""Run only measured, eligible conditions. Avoid building the same wind twice for the two candidate areas."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

HERE=Path(__file__).resolve().parent
def run(item):
    root,month,rank=item
    key=f"M{month:02d}-R{rank}"
    folder=root/key
    if (folder/"continuation.txt").is_file() and (folder/"1300/U").is_file():
        return key,"present"
    with (root/(key+".log")).open("a") as out:
        subprocess.run([str(HERE/"run.sh"),str(folder),str(month),str(rank)],stdout=out,stderr=subprocess.STDOUT,check=True)
    return key,"solved"

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--workers",type=int,choices=range(1,5),default=2)
    a=parser.parse_args()
    a.root.mkdir(parents=True,exist_ok=True)
    months=json.loads((HERE.parent/"monthly-regimes.json").read_text())["months"]
    # Prioritise the January and December examples, then remaining monthly modal classes.
    order=[months[0],months[-1],*months[1:-1]]
    jobs=[(a.root,m["month"],rank) for rank in (1,2,3) for m in order
          if m["regimes"][rank-1].get("forcing_alternative",m["regimes"][rank-1]["representative"])["cadibona_from_deg"] is not None]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        for key,status in pool.map(run,jobs):
            print(key,status,flush=True)
