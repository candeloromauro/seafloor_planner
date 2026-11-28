"""Score finite and ideal pivot clocks without altering the existing moving-turn study."""
import argparse
import subprocess
import sys
from pathlib import Path

from pivot_routes import CASES, CONTROLS

HERE=Path(__file__).resolve().parent


def phases(name):
    return (0,.25,.5,.75) if name in ("A","O","T") else (0,.5)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--cases",nargs="+",choices=CASES+CONTROLS,default=CASES+CONTROLS)
    args=p.parse_args()
    for name in args.cases:
        mission=args.out/name/"mission"
        if not (mission/"preparation.json").is_file(): raise ValueError(f"Missing complete preparation: {mission}")
        for clock in ("timed","ideal"):
            for phase in phases(name):
                dest=args.out/name/clock/f"phase_{int(100*phase):02d}"
                dest.mkdir(parents=True,exist_ok=True)
                cmd=[sys.executable,"-Bu",str(HERE/"run.py"),"--route-study",str(mission),
                     "--out",str(dest),"--phase",str(phase),"--spatial-cross-pass","--case1-core",
                     "--overlap-sensitivity",".55",".65"]
                if clock=="ideal": cmd.append("--ideal-pivots")
                with (dest/"score.log").open("w") as log: subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        print(f"Scored {name}: {2*len(phases(name))} clock/phase combinations",flush=True)


if __name__=="__main__": main()
