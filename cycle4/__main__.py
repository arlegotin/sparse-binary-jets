"""Opt-in commands. No command invokes an earlier dispatcher."""
import argparse
import json
import sys

from .core import classify,dec,parse,rational,require
from .obstruction import small,split_only
from .radius import density,Incomplete
from .solver import construct,search,METHODS


class Arguments(argparse.ArgumentParser):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,allow_abbrev=False,**kwargs)

    def error(self,message):
        raise ValueError(message)


def parser():
    cli = Arguments(prog="python3 -m cycle4",description="Exact cubic words and matched prime densities")
    commands = cli.add_subparsers(dest="op",required=True)
    for name,help_ in (("square","test one reciprocal template and divisor"),
                      ("search","search the base-bit grid, with no rescue"),
                      ("classify","check a signed square word and residue tests")):
        p = commands.add_parser(name,help=help_)
        p.add_argument("--base",required=True,type=parse,help="odd integer >= 3, primality assumed for theory")
        p.add_argument("--target-sign",default=1,type=parse,choices=(-1,1))
        if name=="square":
            p.add_argument("--t",type=parse,required=True)
            p.add_argument("--ell",type=parse,required=True)
            p.add_argument("--sign",type=parse,choices=(-1,1),default=1,help="raw sign")
        elif name=="search":
            p.add_argument("--method",choices=METHODS,default="reciprocal")
        else:
            p.add_argument("--word",required=True,help="comma-separated increasing exponents")
    p = commands.add_parser("density",help="exact literal and weak relative prime limits")
    p.add_argument("--radius",type=rational,required=True,help="nonnegative integer or a/b")
    p.add_argument("--target-sign",type=parse,choices=(-1,1),default=1)
    p.add_argument("--budget",type=parse,default=2000000,
                   help="maximum orientation and CRT work per stage")
    p.add_argument("--details",action="store_true",help="include oriented certificates")
    p = commands.add_parser("obstruction",help="progression at 3 or split-only projection at 170")
    p.add_argument("--radius",type=rational,required=True)
    return cli


def run(x):
    if x.op=="square":
        return construct(x.base,x.t,x.ell,x.sign,"reciprocal",x.target_sign) or dict(
            status="budget_exhausted",scope="one reciprocal candidate, congruence failed or collision",
            base=dec(x.base),t=dec(x.t),ell=dec(x.ell),sign=x.sign,target_sign=x.target_sign)
    if x.op=="search":
        return search(x.base,x.method,x.target_sign)
    if x.op=="classify":
        s = list(map(parse,x.word.split(",")))
        tests = classify(x.base,s,x.target_sign)
        return dict(status="verified_word",base=dec(x.base),target=dec(x.target_sign*x.base**2),
                    word=x.word.split(","),degree=dec(s[-1]),weight=8,**tests)
    if x.op=="obstruction":
        if x.radius==3:
            return small()
        if x.radius==170:
            return split_only()
        raise Incomplete("explicit obstruction implemented only at 3 and split-only at 170")
    require(x.budget>0,"positive work budget")
    result = density(x.radius,x.target_sign,x.budget)
    if not x.details:
        result["class_count"] = len(result.pop("classes"))
        result["oriented_count"] = sum(i["accepted"] for i in result.pop("oriented"))
    return result


def main():
    try:
        result = run(parser().parse_args())
        code = 0
    except ValueError as exc:
        result,code = dict(status="invalid_input",reason=str(exc)),2
    except (Incomplete,KeyboardInterrupt,MemoryError,OverflowError) as exc:
        result,code = dict(status="incomplete",scope=sys.argv[1:2],reason=str(exc) or type(exc).__name__),3
    print(json.dumps(result,sort_keys=True))
    return code


if __name__=="__main__":
    sys.exit(main())
