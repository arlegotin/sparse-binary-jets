"""Rebuild every mathematical result without reading cycle 3 certificates."""
import argparse
from . import benchmark,degree,experiments,extensions,interval,minimum,orbit_run
from .plan import WORK,PANELS,freeze,save


def replay(workers=1,resume=False):
    out=WORK/"replay"
    save(out/"plan.json",freeze())
    interval.lower(out)
    save(out/"degrees.json",degree.examples())
    for panel in PANELS:
        report=benchmark.run(panel,out,workers,resume,reuse_projection=panel=="prefix")
        if report["misses"]:
            raise RuntimeError((panel,report["misses"]))
    experiments.run(out,workers,resume,reuse_shared=True)
    orbit_run.run(out,workers,resume)
    extensions.run(out,workers,resume)
    extensions.measure(out)
    save(out/"minimum.json",minimum.threshold_certificate())
    print("Rebuilt mathematical records in .runs/cycle3/replay")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,5),default=1)
    parser.add_argument("--resume",action="store_true")
    args=parser.parse_args()
    replay(args.workers,args.resume)
