"""Run from repository root with python3 -m cycle2."""
import argparse
import json
from pathlib import Path

from jets.core import decimal
from .bench import benchmark
from .certificate import generate
from .panels import ROOT, SCRATCH, RANGES
from .practical import solve, MODES
from .split import power_search


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command",required=True)
    word = commands.add_parser("witness")
    word.add_argument("--m",required=True,type=decimal)
    word.add_argument("--mode",choices=MODES+("power",),default="practical")
    cert = commands.add_parser("certificate")
    cert.add_argument("--templates",type=int,default=80)
    cert.add_argument("--out",type=Path,default=SCRATCH/"replay")
    bench = commands.add_parser("benchmark")
    bench.add_argument("--panel",choices=list(RANGES)+["all"],default="frozen")
    bench.add_argument("--workers",type=int,default=1)
    bench.add_argument("--resume",action="store_true")
    bench.add_argument("--out",type=Path,default=SCRATCH/"replay")
    args = parser.parse_args()
    if args.command=="certificate":
        print("local union bound",generate(args.out,args.templates))
    elif args.command=="witness":
        if args.m%2!=1:
            parser.error("odd target required")
        data = power_search(args.m) if args.mode=="power" else solve(args.m,args.mode)
        print(json.dumps(data,sort_keys=True,indent=2))
    else:
        for name in (RANGES if args.panel=="all" else [args.panel]):
            benchmark(name,args.out,args.workers,args.resume)


if __name__=="__main__":
    main()
