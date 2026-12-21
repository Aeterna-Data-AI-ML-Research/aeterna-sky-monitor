"""Extract six fixed 31-pixel WFI09 scenes sequentially from the local 45-frame archive."""
from pathlib import Path
import sys, json, hashlib
import asdf
import numpy as np

base = Path("outputs/roman-wfi09-blind45/20261214T110711Z")
manifest = base/"manifest.json"
assert hashlib.file_digest(manifest.open("rb"),"sha256").hexdigest()+"  manifest.json" in (base/"SHA256SUMS").read_text().splitlines()
sources = [r for r in json.loads(next(Path("outputs/roman-verification").glob("*/producer_summary.json")).read_text()) if r["bucket"]=="parked"]
sky = np.array([(r["ra_deg"], r["dec_deg"]) for r in sources])
frames = json.loads(manifest.read_text())
assert len(sources)==6 and len(frames)==45
out = []
for r in frames:
    sha = hashlib.sha256()
    size = int(sys.stdin.buffer.readline())
    with open("native.asdf","wb") as f:
        while size:
            buf = sys.stdin.buffer.read(min(size,2**20))
            if not buf:
                raise IOError(r["visit"])
            f.write(buf)
            sha.update(buf)
            size -= len(buf)
    assert sha.hexdigest()==r["sha256"],r["visit"]
    with asdf.open("native.asdf", lazy_load=True) as f:
        im = f["roman"]
        m = im["meta"]
        assert str(m["observation"]["visit_id"])==r["visit"] and m["instrument"]["detector"]=="WFI09"
        xy = np.array(m["wcs"].invert(*sky.T,with_bounding_box=False)).T
        origin = np.rint(xy).astype(int)-15
        data = {}
        for name in ("data","err","dq"):
            a = np.asarray(im[name])
            data[name] = np.stack([a[y:y+31,x:x+31].copy() if 0<=x<=4057 and 0<=y<=4057
                                   else np.full((31,31),1 if name=="dq" else np.nan,dtype=a.dtype)
                                   for x,y in origin])
        out.append(dict(visit=r["visit"],sha=r["sha256"],origin=origin,xy=xy,**data))
        if len(out)%5==0:print("Verified full frames",len(out),file=sys.stderr)
np.savez_compressed("six.npz",keys_order=[r["candidate_id"] for r in sources],**{k:np.array([r[k] for r in out]) for k in out[0]})

