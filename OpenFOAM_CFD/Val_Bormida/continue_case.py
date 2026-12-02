"""Tighten the pressure solve and retain two extra snapshots to quantify steady-state drift."""
from pathlib import Path
import re,sys
from solve import native
case=Path(sys.argv[1]).resolve()
times=sorted(int(p.name) for p in case.iterdir() if p.name.isdigit())
base=times[-1]
if len(times)!=2: raise ValueError(f"Expected untouched primary run times, got {times}")
control=case/"system/controlDict"
sol=case/"system/fvSolution"
for f in (control,sol): (case/("initial_"+f.name)).write_bytes(f.read_bytes())
control.write_text(re.sub(r"writeInterval \d+; purgeWrite 1;", "writeInterval 100; purgeWrite 0;",
                          re.sub(r"endTime \d+;",f"endTime {base+200};",control.read_text().replace("startFrom startTime;","startFrom latestTime;"))))
sol.write_text(sol.read_text().replace("p 0.0001;","p 1e-14;").replace("tolerance 1e-8; relTol 0.05;","tolerance 1e-9; relTol 0.001;"))
(case/"log.simpleFoam").rename(case/"log.simpleFoam.initial")
native(case,["simpleFoam"])
native(case,["postProcess","-func","writeCellCentres","-latestTime"])
(case/"continuation.txt").write_text(f"initial {base}\nfinal {base+200}\n")
