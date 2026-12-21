"""WFI09-2986 independent coverage and free-phase centroid stability, Sprint 16."""
from contextlib import closing
from collections import Counter
from datetime import datetime
from pathlib import Path
import json, os, sqlite3, sys, shutil
import numpy as np
from progress import progress_run, file_sha256 as sha, network_disabled
from roman_lmc_sprint7 import rows, read, check, SEED, BATCH
import roman_lmc_sprint10 as s
import roman_lmc_sprint15 as prior
from roman_lmc_sprint10 import fit, save, ledger, seal
import roman_verification as v

O=Path("sprint16")
L=Path("sprint15")
P=Path("sprint14")
plan=read(L/"input/run.json")

def coverage(log):
    prior.O=O
    prior.coverage(log)

def screen(log):
    import contextlib, io
    prior.last.O=O
    with contextlib.redirect_stdout(io.StringIO()):
        prior.last.sky(log)
    past=read(L/"products.json")
    allrows=read(O/"products.json")
    used=set(plan["followup14"]["holdout"])
    used.update(r["visit"] for r in past if r["seen"])
    taken=set(plan["followup15"]["products"])
    fresh=[r for r in allrows if r["margin"]>0 and r["kind"]=="WFI_IMAGE"
           and r["visit"] not in used and r["product"] not in taken]
    def independent(r):
        day=r["mid"][:10]
        return not ("2026-11-08"<=day<="2026-11-11" or "2026-11-28"<=day<="2026-12-01")
    free=[r for r in fresh if independent(r)]
    def describe(g):
        t=sorted(datetime.fromisoformat(r["mid"]).timestamp() for r in g)
        return dict(n=len(t),span_minutes=(max(t)-min(t))/60,blocks=len(set(int((i-min(t))//1800) for i in t)))
    def group(key):
        return {k:describe([r for r in free if key(r)==k]) for k in sorted(set(map(key,free)))}
    d=dict(total=len(allrows),new=sorted({r["product"] for r in allrows}-{r["product"] for r in past}),
           unused=len(fresh),off_epoch=len(free),by_band=group(lambda r:r["band"]),
           by_day=group(lambda r:r["mid"][:10]),by_day_band=group(lambda r:r["mid"][:10]+"_"+r["band"]),
           eligible=[r["product"] for r in free],pixel_bytes=0)
    save(O/"screen.json",d)
    print("coverage counts",d["total"],d["new"][:3],d["by_band"],d["by_day"])
    log("screen","succeeded",sha256=sha(O/"screen.json"),new=len(d["new"]),off_epoch=len(free))

def analysis(log):
    check(sha(P/"SHA256SUMS")==read(L/"plan.json")["previous_seal"],"Sprint14")
    for root in (L,L/"input",L/"verified",P):
        ledger(root/"progress.sqlite3")
    a=read(L/"input/stage_0_provenance.json")
    ids=a["discovery_visit_ids"]+a["holdout_visit_ids"]
    check(len(set(ids))==len(ids)==402,"split")
    check(not any(read(L/"verified/gate_receipt.json")[k]["status"]=="FAIL" for k in v.STAGES),"hard veto")
    screen(log)
    localize(log)

def deblend(log):
    localize(log,True)

def localize(log,joint=False):
    from roman_verification import dia
    oldtie=read(P/"registration_check.json")
    mat=np.array(oldtie["matrix"])
    base=read(P/"input/stage_3_localization.json")["per_detector_dia"][0]
    delta=np.array([base["dx_px"],base["dy_px"]])
    cm=np.array([[base["sigma_x_px"]**2,base["cov_xy_px2"]],[base["cov_xy_px2"],base["sigma_y_px"]**2]])
    period=read(L/"plan.json")["period_hr"]
    scene=read(s.OUT/"scene.json")["F146"]
    _,refs,_=prior.last.reference_pool()
    samples=prior.frames("F146")
    models=read(L/"stability.json")["psfs"]
    ii=np.array([j for j,r in enumerate(samples) if r[1]=="WFI08"])
    visits=[r["visit"] for r in rows(s.S7/"Q_series.csv") if r["valid"]=="True" and float(r["radius"])==3]
    with np.load(P/"epochs.npz") as z:
        times=dict(zip(visits,z["tq"],strict=True))
    t=np.array([times[r[0]] for r in samples])
    waves=s.basis(t,period)[:,1:3]
    shifts=np.array([[0.,0.],[.20,0.],[-.20,0.],[0.,.20],[0.,-.20]])
    # Alternate-PSF artificial stars sweep 12 uniformly spaced phases.
    phi=np.arange(12)*np.pi/6
    injected=1+.21*waves@np.stack([np.cos(phi),np.sin(phi)])
    extra=np.array([-2.,-7.])@np.linalg.inv(mat[:2])
    allps=[scene]+models
    previous=read(L/"free.json")
    blocks=np.floor(2*(t[ii]-min(t[ii])))
    rng=np.random.default_rng(SEED)
    splits={f"block_{k}":ii[blocks!=k] for k in np.unique(blocks)}
    splits.update({f"visit_{k}":ii[ii!=k] for k in ii})
    splits.update({f"random_{k}":np.sort(rng.choice(ii,len(ii)-3,replace=False)) for k in range(128)})
    positions=np.array([r[5][2986] for r in samples])
    for axis in [0,1]:
        phase=positions[ii,axis]%1
        splits["phase"+str(axis)]=ii[(phase>.10)&(phase<.9)]
    quality=[]
    for j in ii:
        y,x=np.indices(samples[j][2].shape)
        dist=np.hypot(x-positions[j,0],y-positions[j,1])
        quality.append((np.sum(~samples[j][4]&(dist<11)),np.any((samples[j][6]&4>0)&(dist<3.5))))
    splits["no_jump"]=ii[~np.array([q[1] for q in quality])]
    splits["low_dq"]=ii[np.argsort([q[0] for q in quality])[:22]]
    roll=np.array(read(L/"stress.json")["roll"])
    coord=positions[ii]
    keys=np.rint(coord).astype(int)
    for pos in np.unique(keys,axis=0):
        splits["position_"+str(pos)]=ii[np.any(keys!=pos,axis=1)]
    for name,u in [("roll",roll),("jitter",np.linalg.norm(coord-keys,axis=1))]:
        for sign in (1,-1):
            splits[name+str(sign)]=ii[np.argsort(u*sign)[:22]]
    results=[]
    from scipy.stats import t as student
    for ind,model in enumerate([scene]+models):
        alt=models[ind%2]
        entries=[]
        free=[]
        joint_fit=[]
        for j,(v,det,img,err,good,xy,dq) in enumerate(samples):
            yy,xx=np.indices(img.shape)
            x,y=xx-xy[2986,0],yy-xy[2986,1]
            use=good&(np.hypot(x,y)<11)
            x,y=x[use],y[use]
            def ps(d,m=model):
                return np.interp(np.hypot(x-d[0],y-d[1]),m["knots"],np.maximum(m["psf"],0),right=0)
            sigma=err[use]
            src=np.array([ps(jj-xy[2986]) for jj in xy[scene["xy_ids"]]]).T
            grad=np.stack([(ps(d)-ps(-d))/.04 for d in np.eye(2)*.02],axis=1)
            local=np.column_stack([src[:,0],grad,np.ones_like(x),x,y])/sigma[:,None]
            neighbors=src[:,1:]/sigma[:,None]
            nbr=np.vstack([xy[scene["xy_ids"][1:]]-xy[2986],extra])
            synth=np.column_stack([ps(d,alt) for d in shifts])
            sims=(synth[:,:,None]*injected[j]).reshape(len(x),-1)
            basis_n=np.column_stack([ps(d,other) for other in allps for d in nbr])
            harm=(basis_n[:,:,None]*waves[j]).reshape(len(x),-1) if det=="WFI08" else np.zeros((len(x),24))
            obs=np.column_stack([img[use],sims,harm])/sigma[:,None]
            # Independent per-visit scene for neighbor amplitude limits.
            F=np.column_stack([local[:,:3],basis_n[:,4*ind:4*ind+4]/sigma[:,None],local[:,3:]])
            joint_fit.append(fit(F,obs)[:7])
            free.append(joint_fit[-1][:,0])
            op=np.linalg.pinv(local)
            proj=neighbors-local@(op@neighbors)
            entries.append((proj.T@proj,proj.T@(obs-local@(op@obs)),op@obs,op@neighbors))
        N,B,Y,R=map(np.array,zip(*entries))
        def estimate(keep,p=period):
            used=np.setdiff1d(np.arange(len(t)),np.setdiff1d(ii,keep))
            pars=(Y[keep]-R[keep]@np.linalg.solve(N[used].sum(0),B[used].sum(0)))[:,:3]
            if joint:
                pars=np.array(joint_fit)[keep,:3]
            windows=(t[keep]>min(t[ii])+4).astype(int)
            offsets=np.eye(2)[windows]
            offsets=offsets[:,offsets.sum(0)>0]
            # Remove separate intercepts from both Fourier columns and data.
            C=s.basis(t[keep],p)[:,1:3]
            D=C-offsets@fit(offsets,C)
            Q,sv,_=np.linalg.svd(D,full_matrices=False)
            check(sv[-1]>1e-8,"rank deficient")
            obs=pars[:,:,:61]
            def center(c):
                return np.einsum("ki,kji->ij",c[:,0],c[:,1:])/np.sum(c[:,0]**2,axis=0)[:,None]
            # In sampled time, a weakly constrained quadrature carries less weight.
            # Q spans both free sine and cosine. No predicted phase enters the fit.
            c=(Q.T@obs.reshape(len(keep),-1)).reshape(2,3,-1)
            pos=center(c)
            classic=center(fit(D,obs[:,:,0]).reshape(2,3,1))[0]
            static=pars[:,1:,0].sum(0)/pars[:,0,0].sum()
            sim=pos[1:].reshape(len(shifts),12,2)
            free_amp=fit(D,np.array(free)[keep])
            info=dict(variable=pos[0],delta=pos[0]-static,static=static,classic=classic,
                      singular=sv,condition=sv[0]/sv[-1],amp=free_amp,
                      bias=np.max(np.linalg.norm(sim[0],axis=1)),
                      recovered_signed=(sim[1:]*shifts[1:,None,:]).sum(-1)/.2,
                      phase_support=sv[-1]**2,remaining=len(keep))
            if len(keep)==len(ii):
                response=fit(D,pars[:,0,61:]).reshape(2,3,4,2).transpose(1,2,0,3)
                info.update(transfer=np.linalg.norm(response,ord=2,axis=(2,3)).max(0),
                            sims=sim,flux=pars[:,0,0],coeff=fit(D,pars[:,:,0]))
            return info
        full=estimate(ii)
        cuts={name:estimate(keep) for name,keep in splits.items() if len(keep)>=6}
        blocks_out=[val for name,val in cuts.items() if name.startswith("block")]
        def movement(key,subset):
            return max(np.linalg.norm(vv[key]-full[key]) for vv in subset)
        old=estimate(ii,4.2)
        reproduction=max(np.linalg.norm(estimate(keep,4.2)["classic"]-old["classic"])
                         for name,keep in splits.items() if name.startswith("block"))
        if not joint: check(abs(reproduction-previous[ind]["maximum"])<1e-6,"S15 reproduction")
        cov=s.jack(np.array([r["delta"] for r in blocks_out]))
        tie=np.r_[full["variable"],1]@mat-oldtie["m_static"]-delta
        tie_cov=mat[:2].T@s.jack(np.array([r["variable"] for r in blocks_out]))@mat[:2]+oldtie["registration_covariance"]+cm
        def stat(pos,cv,rot):
            nbr=[]
            for row in base["neighbor_projections"]:
                x,y=np.array([row["dx_px"],row["dy_px"]])@rot
                nbr.append(dict(neighbor_id=row["neighbor_id"],dx_px=x,dy_px=y))
            d=dict(dx_px=pos[0],dy_px=pos[1],sigma_x_px=np.sqrt(cv[0,0]),sigma_y_px=np.sqrt(cv[1,1]),
                   cov_xy_px2=cv[0,1],neighbor_projections=nbr)
            dia(d,True)
            return d
        amp=np.linalg.norm(full["amp"],axis=0)
        # Conservative per-neighbor 95% box on the two Fourier components.
        jk=np.array([r["amp"] for r in blocks_out])
        se=jk.std(axis=0)*np.sqrt(len(jk)-1)
        upper=amp[3:]+student.ppf(1-.05/4,len(jk)-1)*np.linalg.norm(se[:,3:],axis=0)
        leak=full["transfer"]*upper/amp[0]
        trials=[full]+list(cuts.values())
        limits=[estimate(ii,p) for p in read(P/"refined.json")["primary"]["period_hr"]]
        offsets=np.eye(2)[(t[ii]>min(t[ii])+4).astype(int)]
        z=np.array(free)[ii]
        def rss(M):
            return ((z-M@fit(M,z))**2).sum(0)
        support=len(z)*np.log(rss(offsets)/rss(np.column_stack([offsets,waves[ii]])))
        trial=dict(model=ind,support=support,wfi08=stat(full["delta"],cov,np.linalg.inv(mat[:2])),
            tie=stat(tie,tie_cov,np.eye(2)),full=full,cuts=cuts,reproduction=reproduction,
            classic_max=movement("classic",blocks_out),block_max=movement("variable",blocks_out),
            all_max=movement("variable",cuts.values()),period_max=movement("variable",limits),
            bias=max(q["bias"] for q in trials),minimum_signed=min(q["recovered_signed"].min() for q in trials),
            upper_uJy=upper,amplitudes_uJy=amp,leak_fraction=leak,combined=leak.sum())
        print(ind,{k:trial[k] for k in ["reproduction","classic_max","block_max","all_max","period_max","bias","minimum_signed","combined"]},
              "offset/tie",trial["wfi08"]["offset_px"],trial["tie"]["offset_px"],
              "blocks",[(round(r["condition"],2),round(float(np.linalg.norm(r["classic"]-full["classic"])),3)) for r in blocks_out])
        results.append(trial)
    path=O/("deblend.json" if joint else "localization.json")
    save(path,dict(fits=results,n=len(ii),period=period,blocks=blocks,times=t[ii],
        references=len(oldtie["refs"]),neighbors=scene["xy_ids"][1:]+["extra_peak"]))
    log("centroids","succeeded",sha256=sha(path))

def grade(log):
    roots=[s.S7,s.S8,s.S9,s.OUT,Path("sprint11"),Path("sprint12"),Path("sprint13"),P,L]
    files=sum(len((r/"SHA256SUMS").read_text().splitlines()) for r in roots+[O])
    log("seals","succeeded",batch=BATCH,files=files,manifests={str(r):sha(r/"SHA256SUMS") for r in roots})
    with closing(sqlite3.connect(O/"progress.sqlite3")) as db:
        peak=max(json.loads(r[0])["peak_mib"] for r in db.execute("select details from events where stage='end'"))
    for path in ["src/roman_verification.py","src/progress.py","src/roman_lmc_sprint15.py",
                 "docs/protocols/gate_schema.json","scripts/run_roman_lmc_sprint16.sh"]:
        shutil.copy(path,O/Path(path).name)
    ctrl=read(s.OUT/"timing.json")
    s.OUT=O
    s.INP=O/"input"
    s.INP.mkdir()
    d=read(O/"screen.json")
    original=read(O/"localization.json")
    trial=read(O/"deblend.json")
    models=trial["fits"]
    baseline=original["fits"]
    allfits=baseline+models
    check(all(v.v4_localized(row[k]) for row in allfits for k in ("wfi08","tie")),"localization consistency")
    check(all(r["support"][0]>max(r["support"][3:]) for r in models),"rival support")
    primary=models[0]
    n=trial["n"]
    bias=max(r["bias"] for r in models)
    leak=max(r["combined"] for r in models)
    per=max(max(r["leak_fraction"]) for r in allfits)
    maxmove=max(r["all_max"] for r in models)
    group=max(r["combined"] for r in baseline)
    displaced=np.concatenate([np.ravel(r["full"]["recovered_signed"]) for r in models])
    cuts=np.concatenate([np.ravel(c["recovered_signed"]) for r in models for c in r["cuts"].values()])
    save(O/"sensitivity.json",dict(full_trials=len(displaced),wrong_full=int(sum(displaced<=0)),
        cuts=len(cuts),wrong_cuts=int(sum(cuts<=0)),locked_period_hr=trial["period"],
        leakage_per_neighbor_max=per,models=trial["neighbors"],
        method="Variable neighbors fit per frame. Two free quadratures after two time-window offsets. Transfer is the largest singular value over input phases and PSFs. Per-neighbor 95% limits use a two-component t box with five jackknife blocks."))
    provenance=dict(prior=sha(L/"verified/gate_receipt.json"),source=plan["run_id"],
        checks={k:sha(O/(k+".json")) for k in ("screen","deblend","localization","sensitivity")})
    save(s.INP/"run.json",dict(plan,schema_version="2026.4",policy_revision=v.POLICY_REVISION,
                                run_id=BATCH,followup16=provenance))
    stages=[read(L/"input"/(k+".json")) for k in v.STAGES]
    for fields in stages:
        fields.pop("sqlite_run_id")
    f=d["by_band"]["F146"]
    stages[0].update(archived_files_verified=files,peak_memory_mib=max(peak,s.peak()),precommitted_freeze_verified=False,
        reason=f"Disjoint retrospective 208/194 split. {d['total']:,} MAST detector products, {len(d['new'])} new IDs. "
        f"{f['n']} unused off-epoch F146 images span {f['span_minutes']:.2f} minutes ({f['blocks']} block). "
        f"At most {max(x['blocks'] for x in d['by_band'].values())} occupied blocks per unused filter. No new image download or future-epoch freeze.")
    a=stages[2]
    b=a["block_null_tests"][0]
    check(ctrl["controls_passing"]==0 and len(ctrl["controls"])==7,"references")
    sparse=read(L/"sparse.json")["2986"]["test"]
    a.update(independent_epoch_or_detector=False,reference_stars_passing=ctrl["controls_passing"],
        reason=f"Original 194-visit holdout has {b['occupied_blocks']} blocks, adjusted p={b['adjusted_p']:.7f}, 0/7 reference alerts. "
        f"The separate Sprint 15 prediction remains {sparse['outcome']} with {sparse['active_blocks']} active dates and exact p={sparse['adjusted_p']:.6f}. No pooling or new timing test.")
    st=stages[3]
    st["per_detector_dia"][1]=dict(primary["wfi08"],detector="WFI08",artificial_source_max_bias_px=bias,
                                    jackknife_stable=maxmove<.10)
    st["cross_detector_dia_to_dia"]=dict(primary["tie"],from_detector="WFI08",to_detector="WFI09",reference_stars=trial["references"])
    check(set(map(str,trial["neighbors"]))==set(st["required_neighbor_ids"]),"neighbors")
    check(per<.05 and leak<.05,"leakage review")
    st.update(reason=st["reason"].split("WFI08 frozen")[0]+
        f"On {n} WFI08 images, the old free-phase shift of {baseline[0]['reproduction']:.3f} px falls to {baseline[0]['block_max']:.3f} px using the sampled waveform. "
        f"Fitting four neighbors per frame yields {primary['wfi08']['offset_px']:.3f} px displacement and {primary['tie']['offset_px']:.3f} px cross-detector separation. "
        f"Across three PSFs maximum deletion shift {maxmove:.3f} px, injected central bias {bias:.3f} px. "
        f"Combined WFI08 leakage bound {100*leak:.3f}% with free neighbors versus up to {100*group:.3f}% with a shared scene. Worst individual bound across both fits {100*per:.3f}%. "
        f"Displaced injections reversed direction in {sum(displaced<=0)}/{len(displaced)} full and {sum(cuts<=0)}/{len(cuts)} deletion trials. These sensitivity tests reuse the frames.")
    a=stages[4]
    a.update(multi_epoch_phase_locked=False,reason=a["reason"]+
        f" Primary conditional GP weight {max(x['primary_weight'] for x in a['alias_hypotheses']):.7f}. No independent season phase lock.")
    stages[5]["reason"]+=" The stellar colors remain compatible with both pulsation and binarity."
    for i,fields in enumerate(stages):
        if not s.stage(i,fields,log):
            break
    seal(s.INP)
    data=v.verify(s.INP,O/"verified")
    check(data["run_id"]==BATCH and data["policy_revision"]=="2026.4","receipt")
    log("validated","succeeded",sha256=sha(O/"verified/gate_receipt.json"),batch=BATCH)
    lines=["# Sprint 16 · WFI09-2986","",BATCH+" · v"+data["policy_revision"],"",
           (O/"verified/summary.md").read_text().replace("# WFI09-2986","## WFI09-2986"),
           "## Audit trail","",
           "The two-phase fit weights the fitted sine and cosine by their support at observed times. A poorly sampled phase can otherwise dominate the centroid. This retrospective estimator was checked against the original scene and a fit with individual neighbor fluxes. Synthetic stars test noiseless instrument response through the actual masks. The deletion trials overlap and cannot estimate a false-alert rate.",
           "",f"See outputs/roman-verification/{BATCH}/ for the sealed archive. The metadata-only query used MAST. Pixel analysis and grading ran offline on previously verified cutouts in the pinned Docker image with 1.5 CPUs, 2 GiB including swap, one numerical thread and seed {SEED}. See screen.json, localization.json, deblend.json, sensitivity.json, progress.sqlite3 and verified/gate_receipt.json.",
           "","Run bash scripts/run_roman_lmc_sprint16.sh replay for an offline verification of the archived grade."]
    (O/"report.md").write_text("\n".join(lines)+"\n")
    print(data["stage_7_decision"],[data[k]["status"] for k in v.STAGES])
    paths=[f for f in O.rglob("*") if f.is_file() and f not in [O/"progress.sqlite3",O/"SHA256SUMS"]]
    for root in roots:
        paths.extend([root/"SHA256SUMS",root/"progress.sqlite3"])
        paths.extend(root.rglob("*.json"))
    with closing(sqlite3.connect(O/"progress.sqlite3")) as db,db:
        db.execute("create table receipt_hashes(batch text,path text,sha256 text,primary key(batch,path))")
        db.executemany("insert into receipt_hashes values(?,?,?)",[(BATCH,str(f),sha(f)) for f in paths])
    log("index","succeeded",batch=BATCH,peak_mib=peak,receipt=sha(O/"verified/gate_receipt.json"))


if __name__=="__main__":
    job=sys.argv[1]
    check(network_disabled()==(job!="coverage") and os.environ["IMAGE"]==plan["image"] and SEED==20261213,"runtime")
    check(sha(L/"SHA256SUMS")=="80d6c335fd469e6efda35e5c00e81286c8fc0a35ed2218806e29486c6695a3cf","prior")
    O.mkdir(exist_ok=True)
    code=O/(job+".py")
    shutil.copy(__file__,code)
    with progress_run(O/"progress.sqlite3","sprint16-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(code),image=os.environ["IMAGE"],cpu=1.5,memory_gib=2,
            seed=SEED,offline=network_disabled())
        globals()[job](log)
        log("end","succeeded",batch=BATCH,peak_mib=s.peak())
    ledger(O/"progress.sqlite3")
    seal(O)

