"""Public command line, using canonical CSV integers and JSON output."""
import argparse
import json
from .core import decimal
from .solve import solve_target
from .records import sweep, witness


def numbers(s):
    return tuple(map(decimal, s.split(","))) if s else ()


def main():
    parser = argparse.ArgumentParser(prog="python3 -m jets")
    commands = parser.add_subparsers(dest="action", required=True)
    verify = commands.add_parser("verify")
    verify.add_argument("--support", required=True, type=numbers)
    verify.add_argument("--target", required=True, type=numbers)
    construct = commands.add_parser("construct")
    construct.add_argument("--target", required=True, type=numbers)
    construct.add_argument("--weight", type=decimal)
    construct.add_argument("--objective", choices=["weight","length"], default="weight")
    scan = commands.add_parser("sweep")
    scan.add_argument("--engine", required=True, choices=["triples", "quartets"])
    scan.add_argument("--degree", required=True, type=decimal)
    scan.add_argument("--coefficients", required=True, type=numbers)
    scan.add_argument("--parts", type=int, default=1)
    scan.add_argument("--workers", type=int, default=1)
    scan.add_argument("--folder")
    scan.add_argument("--resume", action="store_true")
    audit = commands.add_parser("audit")
    audit.add_argument("--profile", choices=["core", "research"], default="core")
    audit.add_argument("--out", default=".runs/replay")
    audit.add_argument("--workers", type=int, default=1)
    audit.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    try:
        if args.action == "sweep":
            data = sweep(args.engine, args.degree, args.coefficients, args.parts,
                         args.workers, args.folder, args.resume)
        elif args.action == "verify":
            data = witness(args.support, args.target, "input")
        elif args.action == "audit":
            from .audit import run
            data = run(args)
        else:
            t = args.target
            s = solve_target(t,args.weight,args.objective)
            data = s if isinstance(s, dict) else witness(s, t, "construct")
    except (ValueError, ArithmeticError) as e:
        parser.error(str(e))
    print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
