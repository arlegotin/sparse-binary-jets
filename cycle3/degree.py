"""Complete, opt-in small-cap query by all signed triples."""
import subprocess
from .build import compile_tool
from .model import integer,odd,validate
from .plan import save,WORK
from .solver import word


def query(m,limit):
    odd(m)
    if not 0<=integer(limit)<=1500 or abs(m)>4000000000:
        raise ValueError("the degree accelerator supports degrees 0..1500 and magnitudes up to 4e9")
    raw=subprocess.check_output([compile_tool("degrees"),str(abs(m)),str(limit)])
    magnitude,d,count,diff,add,*pair=map(int,raw.split())
    if magnitude!=abs(m) or d!=limit or len(pair)!=16:
        raise ArithmeticError("degree response")
    s=pair[:8] if m>0 else pair[8:]
    work=dict(triples=count,differences=diff,sums=add)
    if not any(s):
        return dict(m=str(m),degree_limit=str(d),status="budget_exhausted",
                    complete_within_cap=True,absent_within_cap=True,work=work)
    return dict(word(m,s,"all-triples",limit),minimum_degree=True,work=work)


def examples():
    records=[]
    for line in subprocess.check_output([compile_tool("degrees")]).splitlines():
        m,d,count,diff,add,*pair=map(int,line.split())
        records.append(dict(m=m,cap=d,triples=count,differences=diff,sums=add,
                            positive=validate(pair[:8],m),negative=validate(pair[8:],-m)))
    return records


if __name__=="__main__":
    save(WORK/"degrees.json",examples())
