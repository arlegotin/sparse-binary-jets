"""Public, deterministic single-target API. No batch files or benchmark imports on lookup."""
import subprocess

from .model import (Limit, bounded, cap, decimal, eligible, integer, odd, reflect,
                    sharp, validate)
from .orbit import solve
from .plan import digest,encode


def word(m,s,method,degree,h=None,sig=None):
    if len(s)==8:
        validate(s,m)
    else:
        from jets.construct import checked
        checked(s,(0,0,0,m),24)
    eight=len(s)==8
    return dict(status="witness" if eight else "upper_bound",
                m=decimal(m),method=method,degree=decimal(s[-1]),
                support=list(map(decimal,s)),weight=len(s),minimum_weight=eight,
                degree_limit=decimal(degree),within_limit=eight and s[-1]<=degree,
                sharp_both=eight and sharp(s,m),pattern=h,sigma=sig)


def pattern(m,height=40,exhaustive=False,selected=None,degree=None,minimize=False):
    odd(m)
    if type(exhaustive) is not bool or type(minimize) is not bool or not 1<=integer(height)<=256:
        raise ValueError("invalid pattern settings")
    if selected is not None:
        selected=tuple(tuple(h) for h in selected)
        if not selected or len(set(selected))!=len(selected) or any(
                not eligible(h,True) or h[2]>height for h in selected):
            raise ValueError("invalid selected pattern list")
    degree=cap(m) if degree is None else integer(degree)
    if degree<0:
        raise ValueError("negative degree")
    family=dict(definition="primitive-positive-strict-triangle-gap-nonsquare-v1",
                height=height,selected=selected,signs=[1,-1])
    scope=dict(family=family,fingerprint=digest(encode(family)),filters=not exhaustive,
               objective="minimum_in_family" if minimize else "existence")
    from .minimum import minimize as optimize
    try:
        hit,counts=(optimize if minimize else solve)(m,height,not exhaustive,selected)
    except Limit as e:
        return dict(m=decimal(m),scope=scope,status="budget_exhausted",why=str(e))
    if hit is None:
        return dict(m=decimal(m),scope=scope,status="no_in_family",work=dict(counts))
    s,h,sig=hit
    return dict(word(m,s,"orbit-minimum" if minimize else "orbit",degree,h,sig),
                scope=scope,work=dict(counts))


def native(m,H,scale,degree,best):
    from .build import compile_tool
    from .batch import KEYS
    tool=compile_tool("bounded")
    tries=[]
    out=[]
    for policy in ("sharp","any"):
        # The accelerator has a two-sign cutoff. Also try the unrestricted
        # box on a miss, or when the user requests a different cutoff.
        proc=subprocess.run([tool,str(H),str(scale),"7","3",policy,"best" if best else "first"],
                            input=decimal(abs(m))+"\n",text=True,capture_output=True,check=True)
        target,a,b,c,sig,*tail=map(int,proc.stdout.split())
        if target!=abs(m):
            raise ArithmeticError("wrong accelerator target")
        tries.append(dict(policy=policy,counts=dict(zip(KEYS,tail[8:],strict=True))))
        if sig:
            s=tuple(tail[:8])
            if m<0:
                s=reflect(s)
                sig=-sig
            out.append(word(m,s,"native-"+policy,degree,(a,b,c),sig))
            if s[-1]<=degree and not best:
                break
    return out,tries


def witness(m,mode="combined",*,height=None,scale=None,degree=None,best=False,
            legacy=False,accelerate=False,steps=5000000,orbit_height=40):
    """Use a bounded box, optionally the exact family and the sealed v0.2 union."""
    odd(m)
    if (mode not in ("bounded","combined") or (legacy and mode!="combined")
            or any(type(x) is not bool for x in (best,legacy,accelerate))
            or integer(steps)<0):
        raise ValueError("invalid query settings")
    H=(256 if accelerate else 64) if height is None else integer(height)
    L=(64 if abs(m)<10000 else 3) if scale is None else integer(scale)
    limit=cap(m) if degree is None else integer(degree)
    if not (1<=H<=256 and 1<=L<=128 and limit>=0):
        raise ValueError("height 1..256, scale 1..128 and nonnegative degree required")
    candidates=[]
    work=dict(height=H,scale=L,best=best)
    if accelerate and abs(m)<=400000000000000:
        candidates,work["native"]=native(m,H,L,limit,best)
    else:
        result,work["reference"]=bounded(m,H,L,limit,best=best,max_steps=steps)
        if result:
            _,s,h,sig=result
            candidates.append(word(m,s,"reference",limit,h,sig))
    if mode=="combined":
        exact=pattern(m,orbit_height,degree=limit,minimize=True)
        work["orbit"]={k:exact[k] for k in ("status","work","scope","why") if k in exact}
        if exact["status"]=="witness":
            candidates.append({k:v for k,v in exact.items() if k not in ("scope","work")})
        if legacy:
            if abs(m).bit_length()>4096:
                work["legacy"]="budget_exhausted"
            else:
                from cycle2.combine import union
                r=union(m)["best"]
                candidates.append(word(m,tuple(map(int,r["support"])),"v0.2",limit))
        if not candidates:
            from jets.construct import pure
            candidates.append(word(m,pure(3,m),"general",limit))
    if not candidates:
        return dict(m=decimal(m),status="budget_exhausted",work=work)
    def score(rec):
        from .model import parse
        return rec["weight"],parse(rec["degree"]),tuple(map(parse,rec["support"])),rec["method"]
    winner=min(candidates,key=score)
    return dict(winner,work=work,alternatives=[r for r in candidates if r is not winner])
