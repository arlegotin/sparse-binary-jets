"""Classify primitive unmatched affine directions or try the explicit seed."""

import argparse
import json
import re
from .local import classify
from .evidence import SEED


def decimal(s):
    if not re.fullmatch("0|-?[1-9][0-9]*", s):
        raise argparse.ArgumentTypeError("use canonical signed decimal integers")
    return int(s)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cmds = parser.add_subparsers(dest="action", required=True)
    c = cmds.add_parser("classify", help="six centered half steps, up to finite symmetries")
    c.add_argument("slopes", type=decimal, nargs=6)
    w = cmds.add_parser("seed", help="try one signed specialization of the height-42 seed")
    w.add_argument("base", type=decimal)
    w.add_argument("--reciprocal", action="store_true", help="target the square")
    w.add_argument("--sign", type=decimal, choices=(-1, 1), default=1, help="raw sign")
    args = parser.parse_args()
    try:
        if args.action == "classify":
            result = classify(args.slopes)
        elif args.base <= 0 or not args.base % 2:
            raise ValueError("use an odd positive base")
        else:
            try:
                result = SEED.specialize(args.base, args.sign, args.reciprocal)
            except ValueError as exc:
                result = dict(status="miss", scope="one seed specialization", reason=str(exc))
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
