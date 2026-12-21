"""Sprint 13. Offline WFI09-2986 tests after separate calibration acquisition."""
import csv
import os
import resource
import sys
from pathlib import Path

import numpy as np
from progress import progress_run, network_disabled, file_sha256 as sha
from roman_lmc_sprint7 import rows, check, read, BATCH, SEED
from roman_lmc_sprint11 import (SCENE, A, M, S, T, UID, save, seal, integrity, header,
                                header_tree, points)
from roman_lmc_sprint12 import whiten

OUT=Path("sprint13")
DB=OUT/"progress.sqlite3"
R=Path("sprint12")
P=Path("sprint11")
PLAN=read(R/"plan.json")
SOURCE=PLAN["icrs"]
VISITS=rows(R/"combined.csv")
TIME=(np.array([float(r["bjd_tdb"]) for r in VISITS])-PLAN["origin_bjd_tdb"])*24
PERIOD=4.2


def table(name,data):
    with (OUT/name).open("w") as f:
        writer=csv.DictWriter(f,fieldnames=data[0].keys())
        writer.writeheader()
        writer.writerows(data)


def fetch(log):
    from concurrent.futures import ThreadPoolExecutor
    import roman_lmc_source_820_pl as pl
    folder=OUT/"calibration"
    folder.mkdir()
    calls=[(k,pl.FILTER_URLS,{"ID":"Roman/WFI."+k},pl.filter_info,k+".xml")
           for k in ("F087","F129","F146","F184")]
    calls.append(("reddening",pl.VIZIER_MIRRORS,
         {"-source":pl.VIZIER_MAP,"-c":f"{SOURCE['ra_deg']:.9f} {SOURCE['dec_deg']:.9f}",
          "-c.rm":"8","-out.add":"_RAJ2000,_DEJ2000,_r","-out":"**","-out.max":"1500"},
         pl.map_info,"reddening.tsv"))

    def get(item):
        k,urls,params,validate,name=item
        try:
            rec=pl.download(urls,params,validate,folder/name)
            if k!="reddening":
                check(rec["filter_id"]==params["ID"],k)
            return k,dict(status="verified",path=name,**rec)
        except ValueError as e:
            return k,dict(status="unavailable",reason=str(e))
    results={}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for k,r in pool.map(get,calls):
            print(k,r,flush=True)
            log("calibration_asset","succeeded",batch=BATCH,asset=k,receipt=r)
            results[k]=r
    save(OUT/"assets.json",results)


def spatial(log):
    import io
    import tarfile
    import hashlib
    import json
    import roman_lmc_sprint9 as nine
    from roman_lmc_microstamps_science import frame_for, reference_shift

    stars=points()
    check(list(stars)==PLAN["stars"] and list(stars)[0]==UID,"stamp order")
    old={r["visit"]:i for i,r in enumerate(rows(S/"visits.csv"))}
    with np.load(S/"frames.npz") as z:
        prior={k:z[k] for k in z.files}
    with np.load(M/"M_measurements.npz") as z:
        base=z["rates"][[r["arm"]=="0" for r in rows(M/"M_native.csv")],0,0]
    mean,level=base.mean(),np.median(base)
    gain_level=read(M/"M_inputs.json")["level"]
    gain_mean=gain_level*np.mean([float(r["flux"]) for r in rows(M/"M_native.csv") if r["arm"]=="0"])
    extra=read(S/"inputs.json")["neighbors"][-1]
    fields=["data","err","dq","centers","gain","rate"]
    frames=[]
    with tarfile.open(R/"stamps.tar") as tar:
        for r in VISITS:
            v=r["visit"]
            rate=mean+float(r["raw_pp"])*level/100
            if v in old:
                frame=[prior[k][old[v]] for k in fields]
                check(np.isclose(frame[-1],rate),"old visit alignment")
                frames.append(frame)
                continue
            key="stamps/"+v
            if r["cohort"]=="S11":
                stamp=(P/(key+".npz")).read_bytes()
                meta=read(P/(key+".json"))
            else:
                stamp=tar.extractfile(key+".npz").read()
                meta=json.load(tar.extractfile(key+".json"))
            check(meta["stamp_sha256"]==hashlib.sha256(stamp).hexdigest()
                  and meta["header_sha256"]==sha(header(v)),v)
            _,w,ident=header_tree(header(v).read_bytes())
            check(ident==(v,"WFI09","F146"),v)
            with np.load(io.BytesIO(stamp)) as z:
                views=[frame_for(z,i) for i in range(len(stars))]
                sky=[s["sky_deg"] for s in stars.values()]
                xy=np.asarray(w.invert(*np.concatenate(sky).T,with_bounding_box=False)).T
                c=[a-b for a,b in zip(np.split(xy,np.cumsum(list(map(len,sky)))[:-1]),z["origins"],strict=True)]
            shifts=[d for j in range(1,len(stars)) if
                    (d:=reference_shift(views[j],c[j][0])) is not None]
            check(len(shifts)>=3,v)
            a=c[0]+np.median(shifts,axis=0)
            center=np.vstack([a,a[0]+extra])
            gain=rate/(gain_mean+float(r["gain_pp"])*gain_level/100)
            frames.append([*views[0][:3],center,gain,rate])
    data=dict(zip(fields,map(np.asarray,zip(*frames)),strict=True))
    for j,r in enumerate(VISITS):
        check(np.isclose(data["rate"][j]/data["gain"][j],gain_mean+float(r["gain_pp"])*gain_level/100),r["visit"])
    arm=np.array([int(r["cohort"]!="M0") for r in VISITS])
    check(len(frames)==522 and sum(arm==0)==208,"sample")
    nine.OUT=OUT
    np.savez(OUT/"frames.npz",**data,psfs=prior["psfs"],ids=prior["ids"],arm=arm,t=TIME)
    nine.extract(log)
    nine.phased(log)
    (OUT/"frames.npz").unlink()
    with np.load(OUT/"projection.npz") as z, np.load(S/"projection.npz") as orig:
        i=[j for j,r in enumerate(VISITS) if r["visit"] in old]
        check(np.allclose(z["rates"][i],orig["rates"],atol=1e-6,rtol=1e-5),"prior scene replay")
    log("native_recheck","succeeded",batch=BATCH,n=522,replayed=402,additional=120)


def quant(x):
    return np.quantile(x,[.16,.5,.84]).tolist()


def physics(log):
    import shutil
    from scipy.special import softmax
    import roman_lmc_source_820_pl_science as pl
    pl.CALIBRATION=OUT/"calibration"
    for f in (T/"calibration").iterdir():
        shutil.copyfile(f,pl.CALIBRATION/f.name)
    assets={**read(T/"assets.json"),**read(OUT/"assets.json")}
    prior=pl.map_prior(pl.map_cells(assets["reddening"],SOURCE))
    print("reddening",prior)
    filters=read(T/"pl.json")["filters"]
    alt={a["band"]:a for a in rows(M/"phase_sensitivity.csv")}
    scene=read(T/"scene.json")
    bands=sorted(filters)
    names=bands+["V","I"]
    check(len(bands)==8,"bands")
    profiles=[pl.passband(k,assets[k]) for k in names]
    weights=np.array([r[0] for r in profiles])
    zp=np.array([pl.AB_JY if k in bands else r["zero_point_jy"] for k,(_,r) in zip(names,profiles)])
    shapes,kind,library=pl.templates(assets)
    native,grid,evi,grad=pl.forward(shapes,weights,8,9)
    mags=-2.5*np.log10(grid/zp)
    intrinsic=-2.5*np.log10(native/zp)
    sig=np.array([filters[k]["total_err_mag"] for k in bands])
    rng=np.random.default_rng(SEED)
    summary=[]
    n=30000
    logp=np.log10(PERIOD/24)
    ridges={"delta_Sct":(-2.94,-1.34,.06,.06,.34),
            "SX_Phe":(-3.389,-1.640,.090,.110,.104)}
    for reduction in ("raw","two_harmonics","eclipses","scene"):
        y=np.array([(-2.5*np.log10(scene[k]["fit_uJy"]/3.631e9) if reduction=="scene"
                    else float(alt[k][reduction]) if k in alt else filters[k]["ab_mag"]) for k in bands])
        diff=y-mags[...,:8]
        offset=np.average(diff,weights=1/sig**2,axis=-1)
        chi=(((diff-offset[...,None])/sig)**2).sum(-1)
        for family in ("calspec","blackbody"):
            for dust in ("map","broad","zero"):
                score=np.where(kind==family,np.log(grad)-chi/2,-np.inf)
                if dust=="map":
                    score-=.5*((evi-prior["E_V_minus_I"])/prior["sigma"])**2
                if dust=="zero":
                    score[:,1:]=-np.inf
                ii=np.unravel_index(rng.choice(score.size,n,p=softmax(score.ravel())),score.shape)
                norm=rng.normal(offset[ii],1/np.sqrt(np.sum(sig**-2)))
                v0=intrinsic[ii[2],8]+norm+rng.normal(0,.05,n)
                i0=intrinsic[ii[2],9]+norm+rng.normal(0,.05,n)
                av=mags[ii][:,8]-intrinsic[ii[2],8]
                result=dict(reduction=reduction,family=family,dust=dust,
                            best_chi2=chi[np.isfinite(score)].min(),E_VI=quant(evi[ii]),A_V=quant(av),
                            V0=quant(v0),I0=quant(i0),V=quant(v0+av),M_V_LMC=quant(v0-18.49),
                            RRc_V_offset=quant(v0+av-19.32))
                for label,(s,b,ds,db,scatter) in ridges.items():
                    mv=rng.normal(s,ds,n)*logp+rng.normal(b,db,n)+rng.normal(0,scatter,n)
                    result[label]=dict(predicted_MV=s*logp+b,delta_LMC_mag=quant(v0-18.49-mv),
                                       distance_kpc=quant(10**((v0-mv-10)/5)))
                for mode,relation in pl.RIDGE.items():
                    s,b,ds,db=relation["I0"]
                    result[mode+"_I_offset"]=quant(i0-(s*logp+b))
                summary.append(result)
                if family=="calspec" and (reduction=="raw" or dust=="map"):
                    print(reduction,dust,result)
    save(OUT/"physics.json",dict(bands=bands,errors_mag=sig,prior=prior,library=library,ridges=ridges,
                                 quantiles=[.16,.50,.84],cases=summary))
    log("eight_band_fits","succeeded",batch=BATCH,n=len(summary),sha256=sha(OUT/"physics.json"))


def spectrum(t,y,harmonics,noise,seed,nsim=4096):
    """Refit nuisance harmonics, project out the local frequency tangent in every null."""
    from scipy.linalg import cholesky, solve_triangular
    from scipy.optimize import minimize_scalar
    span=np.ptp(t)
    dt=t-t.mean()
    sigma,rho,white=noise
    r=np.sqrt(3)*abs(t[:,None]-t)/rho
    L=cholesky(sigma**2*(1+r)*np.exp(-r)+white**2*np.eye(len(t)),lower=True)

    def w(a):
        return solve_triangular(L,a,lower=True)

    def basis(f):
        a=2*np.pi*dt[:,None]*np.arange(1,harmonics+1)*f
        return np.column_stack([np.ones(len(t)),np.sin(a),np.cos(a)])

    def merit(f):
        x=w(basis(f))
        return np.linalg.lstsq(x,w(y),rcond=None)[1][0]

    fit=minimize_scalar(merit,bounds=(1/4.35,1/4.05),method="bounded",options={"xatol":1e-10})
    check(fit.success,"primary")
    f=fit.x
    b=basis(f)
    beta=np.linalg.lstsq(w(b),w(y),rcond=None)[0]
    tangent=(basis(f+1e-6)-basis(f-1e-6))@beta/2e-6
    q=np.linalg.qr(w(np.column_stack([b,tangent])))[0]
    residual=y-b@beta
    # Exclude unresolved peaks within one Rayleigh interval of fitted harmonics.
    fs=np.linspace(.1,1/.3,1+int(np.ceil((1/.3-.1)*span*12)))
    fs=fs[np.all(abs(fs[:,None]-f*np.arange(1,harmonics+1))>1/span,axis=1)]
    phase=2*np.pi*dt[:,None]*fs
    z=np.stack([np.sin(phase),np.cos(phase)],axis=2).reshape(len(t),-1)
    u=w(z)
    u-=q@(q.T@u)
    ortho,upper=np.linalg.qr(u.reshape(len(t),-1,2).transpose(1,0,2))
    op=ortho.transpose(0,2,1).reshape(-1,len(t))
    proj=(op@w(residual)).reshape(-1,2)
    amp=np.linalg.norm(np.linalg.solve(upper,proj[:,:,None])[:,:,0],axis=1)
    delta=np.sum(proj**2,axis=1)
    best=delta.argmax()
    rng=np.random.default_rng(seed)
    nulls={}
    for mode in ("GP","block30","block60"):
        # Operate on raw residual blocks, then whiten and project as for the data.
        if mode=="GP":
            matrix=op
            draws=rng.normal(size=(len(t),nsim))
        else:
            block=np.unique(np.floor((t-t.min())*60/int(mode[5:])),return_inverse=True)[1]
            matrix=op@w(np.eye(block.max()+1)[block]*residual[:,None])
            draws=rng.choice([-1.,1.],size=(matrix.shape[1],nsim))
        peaks=np.max(np.sum((matrix@draws).reshape(len(fs),2,nsim)**2,axis=1),axis=0)
        nulls[mode]=dict(p_global=(1+np.sum(peaks>=delta[best]))/(1+nsim),
                         threshold99=np.quantile(peaks,.99))
    ratio=np.minimum(fs/f,f/fs)
    radial=(ratio>=.76)&(ratio<=.80)
    top=[]
    for j in np.argsort(-delta):
        if all(abs(fs[j]-p["freq_hr"])>1/span for p in top):
            top.append(dict(period_hr=1/fs[j],freq_hr=fs[j],amplitude_pp=amp[j],delta_chi2=delta[j]))
        if len(top)==5:
            break
    summary=dict(primary_hr=1/f,rms_pp=np.std(residual),rayleigh_per_hr=1/span,
                 tested=len(fs),peaks=top,simulations=nsim,nulls=nulls,
                 max_radial_delta=float(delta[radial].max()) if radial.any() else None)
    series=[dict(frequency_per_hr=a,period_hr=1/a,semiamp_pp=b,delta_chi2=d,
                 radial_window=bool(g)) for a,b,d,g in zip(fs,amp,delta,radial)]
    return summary,series


def modes(log):
    from scipy.stats import chi2
    results={}
    def run(label,mask,k=3,noise=(1.,.5,2.5),gain=False):
        y=np.array([float(r["gain_pp" if gain else "raw_pp"]) for r in VISITS])
        res,grid=spectrum(TIME[mask],y[mask],k,noise,SEED,4096 if label=="primary" else 1024)
        results[label]=res
        table("scan_"+label+".csv",grid)
        print(label,res["primary_hr"],res["peaks"][0],res["nulls"],flush=True)
        log("secondary_scan","succeeded",batch=BATCH,label=label,n=int(mask.sum()),points=len(grid))

    all_vis=np.ones(len(TIME),bool)
    run("primary",all_vis)
    run("gain",all_vis,gain=True)
    run("four_harmonics",all_vis,k=4)
    run("short_memory",all_vis,noise=(1,.15,2.0))
    train=np.array([r["cohort"]=="M0" for r in VISITS])
    test=np.array([r["cohort"]=="M1" for r in VISITS])
    check(TIME[test].min()-TIME[train].max()>.49,"buffer")
    run("M0",train)
    run("M1",test)
    # Only the M0 peak enters this single fixed-frequency holdout check.
    f=results["M0"]["peaks"][0]["freq_hr"]
    t=TIME[test]
    y=np.array([float(r["raw_pp"]) for r in VISITS])[test]
    phase=2*np.pi*t[:,None]*np.arange(1,4)/PERIOD
    x=np.column_stack([np.ones(len(t)),np.sin(phase),np.cos(phase),np.sin(2*np.pi*f*t),np.cos(2*np.pi*f*t)])
    d,_=whiten(t,np.column_stack([x,y]),1.,.5,2.5)
    def fit(stop):
        return np.linalg.lstsq(d[:,:stop],d[:,-1],rcond=None)[1][0]
    delta=fit(7)-fit(9)
    results["M0_to_M1"]=dict(period_hr=1/f,delta_chi2=delta,p_free_phase=chi2.sf(delta,2))
    print(results["M0_to_M1"])
    save(OUT/"modes.json",results)


def harmonics(log):
    from scipy.stats import chi2
    result={}
    for column in ("raw_pp","gain_pp"):
        y=np.array([float(r[column]) for r in VISITS])
        scan,grid=spectrum(TIME,y,8,(1,.5,2.5),SEED,4096)
        table("scan_eight_"+column+".csv",grid)
        t=TIME-TIME.mean()
        p=scan["primary_hr"]
        freq=1/p
        angles=2*np.pi*freq*t[:,None]*np.arange(1,9)
        x=np.column_stack([np.ones(len(t)),np.sin(angles),np.cos(angles)])
        d,_=whiten(t,np.column_stack([x,y]),1,.5,2.5)
        w,v=d[:,:-1],d[:,-1]
        b=np.linalg.lstsq(w,v,rcond=None)[0]
        derivative=t*((np.cos(angles)*np.arange(1,9))@b[1:9]-(np.sin(angles)*np.arange(1,9))@b[9:])
        derivative=whiten(t,derivative,1,.5,2.5)[0]
        # Fixed frequency harmonic test. Ratios include a frequency nuisance tangent.
        full=np.sum((v-w@b)**2)
        def omit(i):
            a=np.delete(w,[i,i+8],axis=1)
            return np.linalg.lstsq(a,v,rcond=None)[1][0]-full
        checks=[]
        for factor in [.76,.78,.80,1/.76,1/.78,1/.80]:
            period=p*factor
            phi=2*np.pi*t/period
            waves=whiten(t,np.column_stack([np.sin(phi),np.cos(phi)]),1,.5,2.5)[0]
            a=np.column_stack([w,derivative,waves])
            coeff=np.linalg.lstsq(a,v,rcond=None)[0][-2:]
            cov=np.linalg.inv(a.T@a)[-2:,-2:]
            test=coeff@np.linalg.solve(cov,coeff)
            # Conservative radius enclosing each two-parameter confidence ellipse.
            checks.append(dict(factor=factor,period_hr=period,amp_pp=np.linalg.norm(coeff),
                conditional_upper95_pp=np.linalg.norm(coeff)+np.sqrt(chi2.ppf(.95,2)*np.linalg.eigvalsh(cov).max()),
                delta_chi2=test,p_local=chi2.sf(test,2)))
        result[column]=dict(scan=scan,fifth_delta_chi2=omit(5),eighth_delta_chi2=omit(8),radial=checks)
        print(column,p,scan["peaks"][0],scan["nulls"],omit(5),omit(8),checks[1],checks[4])
    save(OUT/"harmonics.json",result)
    log("harmonic_audit","succeeded",batch=BATCH,sha256=sha(OUT/"harmonics.json"))


def report(log):
    phy=read(OUT/"physics.json")
    primary=phy["cases"][0]
    modes=read(OUT/"modes.json")
    harm=read(OUT/"harmonics.json")
    loc=rows(OUT/"localization.csv")
    check(len(loc)==12 and len(phy["cases"])==24 and len(rows(OUT/"leakage.csv"))==48,"completeness")
    def interval(v):
        return f"{v[1]:.2f} ({v[0]:.2f}–{v[2]:.2f})"
    lines=[f"""# Sprint 13 · WFI09-2986

Run {BATCH} · exploratory follow-up to Sprint 12 · prior tier TIER_3_EXPLORATORY

The 4.2 h variation localizes to the target. No independent second period survives the checks. Standard radial pulsator relations predict a substantially brighter star at the LMC distance. The physical class, membership and novelty remain open. The earlier verification receipt stands.

## Native pixels

The 522 unique WFI09 F146 visits span {np.ptp(TIME):.3f} h on BJD TDB. Replayed the original 402 scenes and reconstructed 120 from calibrated stamps, checking stamp and header hashes, registration from reference stars, native error weights, DQ masks and aperture agreement. Raw and gain-corrected series each use their own training mean and median. Both PSFs fit four neighbors plus a tilted sky and target derivatives. The phased fit includes 8.4, 4.2 and 2.1 h terms. Errors use deletion of 30-minute blocks. Leakage sums modeled bounds as a percentage of the target semiamplitude.

| Sample | Visits | PSF | Period (h) | S/N | dx ± SE (px) | dy ± SE (px) | Offset (px) | 2D p | Neighbor flags | Leakage |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"""]
    for r in loc:
        if r["period_h"]=="8.4" and r["split"]!="combined":
            continue
        lines.append(f"""| {r['split']} | {r['n']} | {r['psf']} | {r['period_h']} | {float(r['snr']):.2f} | """+
                     (f"""{float(r['dx']):+.3f} ± {float(r['se_x']):.3f} | {float(r['dy']):+.3f} ± {float(r['se_y']):.3f} | {float(r['radius']):.3f} | {float(r['p_2d']):.4f} | {r['projected_flags']} | {100*float(r['leakage_fraction']):.2f}% |"""
                      if r["centroid_supported"]=="True" else "Unsupported | — | — | — | — | — |"))
    lines.append("""
Here holdout denotes all 314 nontraining measurements, including previously examined visits. This is a robustness split. Both combined 4.2 h offsets agree with zero under the diagonal 2D test. The 8.4 h fundamental falls below the 4σ localization floor. An equal-depth binary remains possible.

## Secondary frequencies

The primary search fits three harmonics near 4.2 h with a Matérn 3/2 covariance (1 pp correlated amplitude, 0.5 h scale, 2.5 pp white). Fit periods are local estimates within this observing block. The scan covers 0.3–10 h, excludes one inverse span around fitted harmonics and projects out a linearized frequency shift. Each p compares the maximum across the grid to simulated maxima conditional on the fitted primary. Block tests flip residual signs within time blocks. The main scan and eight-harmonic checks use 4,096 trials per null, sensitivity runs use 1,024.

| Reduction | Main h | Peak h | Semiamplitude (pp) | Global GP p | 30 min p | 60 min p |
|---|---:|---:|---:|---:|---:|---:|""")
    for name,a in [(k,v) for k,v in modes.items() if "peaks" in v]+[("8 harmonics "+k,v["scan"]) for k,v in harm.items()]:
        p=a["peaks"][0]
        vals=" | ".join(f"{a['nulls'][k]['p_global']:.4f}" for k in ("GP","block30","block60"))
        lines.append(f"| {name} | {a['primary_hr']:.5f} | {p['period_hr']:.5f} | {p['amplitude_pp']:.3f} | {vals} |")
    lines.append(f"""
The raw and gain peaks fall within one inverse span of harmonics five and eight. The 60-minute result for the raw series is sensitive to block length. At the 208-visit M0 peak, the 194-visit M1 free-phase test gives p = {modes['M0_to_M1']['p_free_phase']:.3f}. The expanded harmonic fit is a post-hoc sensitivity check. It removes sensitivity to modes close to those harmonics. The short-memory test uses 0.15 h and 2 pp white noise.

At a fixed 0.78 radial period ratio, conservative individual 95% semiamplitude bounds in the raw series are {harm['raw_pp']['radial'][1]['conditional_upper95_pp']:.2f} pp near 3.28 h and {harm['raw_pp']['radial'][4]['conditional_upper95_pp']:.2f} pp near 5.39 h. Each bound encloses a two-coefficient confidence ellipse assuming the specified noise. These are pointwise tests. A longer baseline is needed for closely spaced modes.

## Extinction and class tests

Used eight [Roman passbands](https://svo2.cab.inta-csic.es/theory/fps/) and five CALSPEC A/F spectra. The closest [OGLE red-clump map cell](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/252/23/table1) is 46.5 arcsec away. Its E(V−I) is 0.075 mag. The map prior includes a local scatter floor, giving σ = 0.066 mag. The prior describes a sightline through the field. A foreground star could see less dust.

Model intervals are 16th–84th percentiles. Eight-band aperture fits give E(V−I) {interval(primary['E_VI'])}, A_V {interval(primary['A_V'])}, synthetic V₀ {interval(primary['V0'])} and I₀ {interval(primary['I0'])} mag. At distance modulus 18.49 this implies M_V {interval(primary['M_V_LMC'])} mag. Positive offsets below mean fainter than expected.

| Hypothesis | Photometric test | Interpretation |
|---|---|---|
| LMC δ Scuti | I₀ offsets +{primary['fundamental_I_offset'][1]:.2f} / +{primary['first_overtone_I_offset'][1]:.2f} mag | Both [OGLE radial ridges](https://acta.astrouw.edu.pl/Vol73/n2/pdf/pap_73_2_1.pdf#page=16) disfavored |
| Galactic δ Scuti | {interval(primary['delta_Sct']['distance_kpc'])} kpc if fundamental | [Ziaali et al. Eq. 4](https://arxiv.org/pdf/1904.08101#page=4) strains a foreground interpretation |
| SX Phoenicis | {interval(primary['SX_Phe']['distance_kpc'])} kpc if fundamental | [Cohen & Sarajedini](https://academic.oup.com/mnras/article/419/1/342/1001831) extrapolation only, no metallicity constraint |
| LMC overtone RR Lyrae | Synthetic V about {primary['RRc_V_offset'][1]:.2f} mag fainter than [OGLE modal V](https://arxiv.org/abs/0903.2482) | 4.2 h is shorter than the [usual range](https://ogle.astrouw.edu.pl/atlas/RR_Lyr.html). Doubling gives a plausible period but weak fundamental and a brightness mismatch |

Distances assume one star on the specified relation at 4.2 h. There is no geometric distance measurement. Adopted scatter is 0.34 and 0.104 mag respectively with independently sampled slope and intercept errors. These intervals omit uncertainty from applying a relation outside its calibration population. I offsets include photometric uncertainty only.

| Aperture or scene | Library | Dust assumption | A_V (mag) | V₀ (mag) | δ Scuti distance (kpc) |
|---|---|---|---:|---:|---:|""")
    for a in phy["cases"]:
        if a["dust"]=="map" or a["reduction"]=="raw":
            lines.append(f"| {a['reduction']} | {a['family']} | {a['dust']} | {interval(a['A_V'])} | {interval(a['V0'])} | {interval(a['delta_Sct']['distance_kpc'])} |")
    lines.append(f"""
Fits use independent Sprint 10 magnitude errors including phase and calibration terms, a free magnitude offset, uniform template weights, CCM extinction scales 0–1.6 mag and R_V of 2.5, 3.1 or 3.7. Broad dust uses uniform E(V−I) over the grid. Blackbody fits span 5,000–18,000 K. The phase alternatives adjust seven bands and retain the raw F146 magnitude. Colors are non-simultaneous. Template mismatch, correlated calibration and crowding can bias the estimates.

## Reproduction

Run bash scripts/run_roman_lmc_sprint13.sh with the existing local archives. The calibration acquisition used network access for four filter responses and the reddening table. No new images were needed. Science used offline read-only Docker, 1.5 CPUs, 2 GiB combined memory and swap, single-thread numerics and seed {SEED}. The archive outputs/roman-verification/{BATCH}/ includes the SQLite ledger, calibration receipts, source snapshots, phased images, leakage and localization tables, frequency scans, model summaries and SHA256SUMS.
""")
    (OUT/"report.md").write_text("\n".join(lines))
    log("report","succeeded",batch=BATCH,sha256=sha(OUT/"report.md"))

if __name__=="__main__":
    job=sys.argv[1]
    check(network_disabled()==(job!="fetch"),"network")
    check(sha(R/"SHA256SUMS")=="cb99d771b5c803b8579aa6be7f438cd0edb751b7b42db0b23a2f3b3a64c7f97e","Sprint 12 digest")
    for path in (SCENE,A,P/"SHA256SUMS",M/"SHA256SUMS",S/"SHA256SUMS",T/"SHA256SUMS"):
        check(sha(path)==PLAN["versions"][str(path)],str(path))
    check(len(set(r["visit"] for r in VISITS))==len(TIME)==522 and np.all(np.diff(TIME)>0),"roster")
    check(os.environ["IMAGE"]==PLAN["image"] and SEED==PLAN["seed"],"environment")
    OUT.mkdir(exist_ok=True)
    code=Path(__file__)
    (OUT/"code").mkdir(exist_ok=True)
    (OUT/"code"/(job+".py")).write_bytes(code.read_bytes())
    with progress_run(DB,"sprint13-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(code),image=os.environ["IMAGE"],seed=SEED,
            input_sha256=sha(R/"SHA256SUMS"),cpu=1.5,memory_gib=2,offline=network_disabled())
        globals()[job](log)
        log("end","succeeded",batch=BATCH,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    integrity(DB)
    seal(OUT)
