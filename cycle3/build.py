"""Portable C++17 builds in untracked scratch space."""
import os
import platform
import resource
import subprocess
import sys
import time

from .plan import ROOT,WORK,digest

FLAGS = ["-std=c++17","-O3","-DNDEBUG","-Wall","-Wextra"]


def compile_tool(tool,sanitize=False):
    if tool not in ("interval","check_interval","check_37","bounded","degrees","limits"):
        raise ValueError("tool")
    args = [os.environ.get("CXX","c++"),*FLAGS]
    if sanitize:
        args += ["-O1","-fsanitize=undefined","-fno-sanitize-recover=all"]
    dest = WORK/("checked" if sanitize else "opt")/tool
    dest.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run([*args,str(ROOT/(tool+".cpp")),"-o",str(dest)],check=True)
    return dest


def machine():
    return dict(os=platform.platform(),cpu=platform.machine(),python=sys.version,flags=FLAGS,
                compiler=subprocess.check_output([os.environ.get("CXX","c++"),"--version"],
                                                 text=True).splitlines()[0],
                rss_units="bytes" if sys.platform=="darwin" else "KiB")


def stamp():
    cpu = 0.
    rss = []
    for who in (resource.RUSAGE_SELF,resource.RUSAGE_CHILDREN):
        u = resource.getrusage(who)
        cpu += u.ru_utime+u.ru_stime
        rss.append(u.ru_maxrss)
    return time.monotonic(),cpu,rss


def elapsed(start):
    end = stamp()
    return dict(wall=end[0]-start[0],cpu=end[1]-start[1],rss_self_child=end[2])
