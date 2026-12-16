"""Write the local catalogue. Hash uncompressed evidence independently of timings."""
import gzip
from .plan import ROOT,BASE,save,digest,freeze


def seal(folder):
    save(folder/"plan.json",freeze())
    sources={p.name:digest(p.read_bytes()) for p in ROOT.iterdir() if p.suffix in (".py",".hpp",".cpp")}
    records={}
    for p in folder.iterdir():
        if p.name.endswith(".time.json") or p.name=="manifest.json":
            continue
        payload=p.read_bytes()
        if p.suffix==".gz":
            payload=gzip.decompress(payload)
        records[p.name]=dict(sha256=digest(payload),bytes=len(payload))
    save(folder/"manifest.json",dict(schema=1,baseline=BASE,workers=3,shard=1000,
         sources=sources,files=records,novelty="unresolved"))


if __name__=="__main__":
    seal(ROOT/"results")
