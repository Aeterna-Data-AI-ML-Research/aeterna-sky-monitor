"""Independent quiet screen on previously unused WFI09 visits for each patch."""
import asdf
from photutils.psf import ImagePSF
from roman_lmc_discovery_pixels import batch_apertures
from roman_lmc_sprint3 import (np, Path, verify, load, save, archive, progress_run, require,
    file_sha256, parse_sha256sums, batch, patches, O, DB, preflight)
import gc
import resource


def measure(row, targets):
    path=Path("/data")/row["path"]
    verify(path,row["sha256"])
    with asdf.open(path,lazy_load=True) as af:
        a=af["roman"]
        require(str(a["meta"]["observation"]["visit_id"])==row["visit"],path)
        im,e,q=(np.array(a[k]) for k in ("data","err","dq"))
        w=a["meta"]["wcs"]
        bad=(q!=0)|~np.isfinite(im)|~np.isfinite(e)|(e<=0)
        im[bad]=0
        e[bad]=1
        for d in targets.values():
            xy=np.column_stack(w.invert(*d["sky"],with_bounding_box=False))
            ix=np.flatnonzero(((xy>=14)&(xy<4073)).all(1))
            rates=np.full((len(xy),2),np.nan)
            if len(ix):
                rates[ix]=batch_apertures((im,e,q,bad,0.),xy[ix],d["psf"])[:,:2]
            d["rates"].append(rates)


def run(record):
    previous=load(O/"inputs.json")
    preflight()
    require(load(O/"inputs.json")==previous,"Source drift")
    root=Path("outputs/roman-wfi09-blind45/20261214T110711Z")
    verify(root/"manifest.json",parse_sha256sums((root/"SHA256SUMS").read_text())["manifest.json"])
    targets={}
    used=set()
    for p in patches:
        a=archive(p)
        used.update(a["visit"])
        ix=np.flatnonzero(a["eligible"] & ~a["saturated"])
        with np.load(Path("tmp/roman-lmc-discovery")/(p+"_pixels.npz")) as z:
            psf=ImagePSF(z["fitted"],oversampling=4)
        targets[p]=dict(ix=ix,sky=a["sky"][:,ix],cal=(a["role"][ix]==0)&(a["ratio"][ix]<.25),
                        psf=psf,rates=[])
    rows=[r for r in load(root/"manifest.json") if r["block"]==2 and r["visit"] not in used]
    require(len(set(r["visit"] for r in rows))==len(rows)>=12,"Need 12+ separate visits")
    for k,row in enumerate(rows):
        require(row["filter"]=="F146" and row["detector"]=="WFI09",row)
        measure(row,targets)
        gc.collect()
        record("apertures","succeeded",batch=batch,visit=row["visit"],path=row["path"],sha256=row["sha256"])
        print(k+1,row["visit"],flush=True)
    save(O/"quiet_frames.json",rows)
    for p,d in targets.items():
        rates=np.array(d["rates"])
        flux=rates[:,:,0]
        good=d["cal"]&(np.isfinite(flux).sum(axis=0)>=12)
        good[good]=np.nanmedian(flux[:,good]/rates[:,good,1],axis=0)>30
        require(good.sum()>=8,(p,good.sum()))
        normalized=flux[:,good]/np.nanmedian(flux[:,good],axis=0)
        factor=np.nanmedian(normalized,axis=1)
        require(np.all(np.isfinite(factor)&(factor>0)),(p,factor))
        path=O/(p+"-quiet.npz")
        np.savez(path,rates=rates,factor=factor,indices=d["ix"],refs=d["ix"][good],
                 visits=np.array([r["visit"] for r in rows]))
        record("quiet_frames","succeeded",batch=batch,patch=p,sha256=file_sha256(path),
               refs=int(good.sum()),source=file_sha256(Path(__file__)))
    record("memory","succeeded",peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)


if __name__=="__main__":
    with progress_run(DB,"sprint3-quiet") as log:
        run(log)

