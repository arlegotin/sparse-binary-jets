"""Run from the root with python3 -m cycle3."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from .model import parse
from .plan import WORK,PANELS
from .solver import witness,pattern


def cli():
    p=argparse.ArgumentParser(description="Eight distinct powers for a signed odd cubic jet")
    actions=p.add_subparsers(dest="action",required=True)
    a=actions.add_parser("degree",help="exhaust all weight-eight words up to an inclusive degree")
    a.add_argument("--m",required=True,type=parse)
    a.add_argument("--limit",required=True,type=parse,help="maximum degree from 0 to 1500")
    for name in ("witness","pattern"):
        a=actions.add_parser(name,help="solve one signed odd target" if name=="witness"
                             else "decide a height-limited indefinite nonsquare family")
        a.add_argument("--m",required=True,type=parse,help="canonical signed odd decimal")
        a.add_argument("--height",type=parse,help="maximum component of a pattern, at most 256")
        a.add_argument("--degree",type=parse,help="report success against this degree limit")
        if name=="witness":
            a.add_argument("--mode",choices=("bounded","combined"),default="combined")
            a.add_argument("--legacy",action="store_true",help="also retain the v0.2.0 union")
            a.add_argument("--native",action="store_true",dest="accelerate",help="compile C++17 box search")
            a.add_argument("--scale",type=parse,help="positive-discriminant y multiplier")
            a.add_argument("--best",action="store_true",help="continue within the box and work budget")
            a.add_argument("--orbit-height",type=parse,default=40)
        else:
            a.set_defaults(height=40)
            a.add_argument("--minimize",action="store_true",help="least degree within this family")
            a.add_argument("--exhaustive",action="store_true",help="disable all local shortcuts")
            a.add_argument("--only",action="append",dest="selected",
                           type=lambda x:tuple(map(parse,x.split(","))),help="one a,b,c (repeatable)")
    for name in ("benchmark","orbit","experiments","interval","lower"):
        a=actions.add_parser(name)
        a.add_argument("--out",type=Path,default=WORK)
        if name=="benchmark":
            a.add_argument("--panel",choices=PANELS,required=True)
        if name=="interval":
            a.add_argument("--limit",required=True,type=parse)
            a.add_argument("--degree-policy",dest="policy",choices=("sharp","any"),default="sharp")
            a.add_argument("--sanitize",action="store_true")
        if name in ("benchmark","orbit","experiments"):
            a.add_argument("--workers",type=parse,choices=range(1,5),default=1)
            a.add_argument("--resume",action="store_true")
    return vars(p.parse_args())


def main():
    args=cli()
    name=args.pop("action")
    try:
        if name=="degree":
            from .degree import query
            data=query(**args)
        elif name in ("witness","pattern"):
            data=(witness if name=="witness" else pattern)(**args)
        else:
            from . import benchmark,interval,experiments,orbit_run
            if name=="orbit":
                data=orbit_run.run(**args)
            elif name=="benchmark":
                data=benchmark.run(**args)
            elif name=="experiments":
                data=experiments.run(**args)
            else:
                data=getattr(interval,"run" if name=="interval" else "lower")(**args)
        print(json.dumps(data,sort_keys=True))
    except ValueError as exc:
        print(json.dumps(dict(status="invalid_input",why=str(exc))),file=sys.stderr)
        return 2
    except (RuntimeError,subprocess.CalledProcessError,OSError) as exc:
        print(json.dumps(dict(status="budget_exhausted",why=str(exc))),file=sys.stderr)
        return 1


if __name__=="__main__":
    sys.exit(main())
