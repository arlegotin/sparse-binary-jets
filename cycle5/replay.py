"""Generate all deterministic records, publishing the manifest last."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform
import resource
import sys
import time

from .algebra import require
from .cost import search
from .directions import slopes
from .evidence import OLD, ROOT, seed, coverage, cases, cost_examples
from .local import classify

HERE = Path(__file__).resolve().parent
BASELINE = "57cb6971ae1b256da3cd6bde85221519cae5c692"


def pack(a):
    return (json.dumps(a, allow_nan=False, sort_keys=True, separators=(",", ":")) + "\n").encode()


def digest(b):
    return hashlib.sha256(b).hexdigest()


def fingerprints():
    paths = list(HERE.glob("*.py")) + [OLD, OLD.with_name("manifest.json")]
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in paths}


def write(out, name, data):
    payload = pack(data)
    tmp = out / (name + ".tmp")
    with tmp.open("xb") as f:
        f.write(payload)
    tmp.replace(out / name)
    return digest(payload)


def overview(rows):
    return [
        dict(
            height=h,
            total=len(part),
            one_odd=sum(r["parity"] for r in part),
            counts=dict(Counter(r["status"] for r in part)),
        )
        for h in (41, 42, 80, 120)
        for part in [[r for r in rows if r["height"] <= h]]
    ]


def generate(out):
    start = time.monotonic()
    cpu = time.process_time()
    out.mkdir(parents=True, exist_ok=True)
    require(not out.is_symlink() and not any(out.iterdir()), "output must be empty")
    source = fingerprints()
    files = {}
    positive = [classify(v) for v in slopes(120)]
    zero = [classify(v) for v in slopes(120, False)]
    for name, rows in (("positive", positive), ("zero", zero)):
        require(all(r["status"] != "incomplete" for r in rows), "incomplete classification")
        key = name + ".json"
        files[key] = write(out, key, dict(counts=overview(rows), rows=rows))
    files["seed.json"] = write(out, "seed.json", seed())
    files["coverage.json"] = write(out, "coverage.json", coverage(zero))
    files["cases.json"] = write(out, "cases.json", cases())
    candidates = slopes(500, one_odd=True)
    result = search(candidates)
    # Work counts depend on the basis. Keep them out of the mathematical payload.
    work = {name: result.pop(name) for name in ("pairs", "isotropic", "inside")}
    result["slope_sha256"] = digest(pack(candidates))
    for row in result["rows"]:
        row["examples"] = cost_examples(row["line"])
        row.pop("transform")  # Signed v and U in the line fix the final orientation.
    files["cost.json"] = write(out, "cost.json", result)
    require(source == fingerprints(), "source changed during replay")
    manifest = dict(schema=1, baseline=BASELINE, source=source, files=files)
    key = write(out, "manifest.json", manifest)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return dict(
        status="complete",
        sha256=key,
        wall_seconds=time.monotonic() - start,
        cpu_seconds=time.process_time() - cpu,
        system=platform.platform(),
        python=platform.python_version(),
        peak_rss_bytes=rss if sys.platform == "darwin" else rss * 1024,
        cost_work=work,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    try:
        log = generate(parser.parse_args().out)
    except (ValueError, OSError) as exc:
        sys.exit(f"incomplete replay ({exc})")
    print(json.dumps(log, sort_keys=True))


if __name__ == "__main__":
    main()
