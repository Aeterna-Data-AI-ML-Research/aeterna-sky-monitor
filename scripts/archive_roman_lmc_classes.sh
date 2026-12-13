#!/usr/bin/env bash
# Export a closed search volume with its ledger, receipts, scores and science products.
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:?Supply the finished UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
work="$PWD/tmp/roman-lmc-class-search/$run"
out="$PWD/outputs/roman-lmc-class-search/$run"
volume="roman-classes-$run"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
docker volume inspect "$volume" >/dev/null
[[ ! -e "$out" ]]
mkdir -p "$work" "$(dirname "$out")"
dest="$(mktemp -d "$work/verified-XXXXXXXX")"
docker run --rm -i --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --workdir /output --mount "type=volume,src=$volume,dst=/output,readonly" \
  --entrypoint python "$image" - <<'PY' | tar -xf - -C "$dest"
import csv, hashlib, io, json, pathlib, sqlite3, sys, tarfile
from xml.etree import ElementTree
from contextlib import closing

root=pathlib.Path('.')
summary=json.loads((root/'summary.json').read_text())
a3=summary.get('after',{}).get('sprint')=='A3'
production=summary.get('sprint')=='B'
with closing(sqlite3.connect('file:progress.sqlite3?mode=ro&immutable=1',uri=True)) as db:
    assert db.execute('pragma integrity_check').fetchall()==[('ok',)]
    assert not db.execute('pragma foreign_key_check').fetchall()
    states = dict(db.execute('select job,status from runs order by id'))
    v2 = 'roman-class-v2-ingest_dedup' in states
    if production:
        assert states=={'roman-class-sprint-b':'succeeded'}
        events = dict(db.execute('SELECT stage,status FROM events'))
        for stage in ('provenance','dry_run','periodic_eclipse_replay','phased_pixel_triage','catalog_triage','report'):
            assert events[stage]=='succeeded', stage
        assert not db.execute("SELECT stage FROM events WHERE status='failed'").fetchall()
    elif v2:
        stages=('ingest_dedup','dry_run','noise_and_canary','class_scan','holdout_gate','pixels_v2','report_v2')
        for stage in stages:
            attempts=db.execute('SELECT status FROM runs WHERE job=? ORDER BY id',('roman-class-v2-'+stage,)).fetchall()
            if stage=='report_v2':
                assert attempts[-1:]==[('succeeded',)] and all(r==('failed',) for r in attempts[:-1]),stage
            elif a3 and stage=='dry_run' and attempts==[('failed',)]:
                failures=db.execute("SELECT e.stage FROM events e JOIN runs r ON r.id=e.run_id "
                                    "WHERE r.job='roman-class-v2-dry_run' AND e.status='failed'").fetchall()
                assert failures==[('common_mode_sanity',)] and not summary['exit_passed'],stage
            else:
                assert attempts==[('succeeded',)],stage
    else:
        for stage in ('scan','pixels','repeat','long','shape','aperture_check','catalog','review',
                      'supplement','flare_check','pulse_pixels','report'):
            assert states['roman-class-'+stage]=='succeeded',stage
if production:
    assert summary['ready'] and summary['flares_status']=='experimental_off' and summary['catalog_requests']==0
    dry=json.loads((root/'dry_run.json').read_text())
    assert dry['stars']==200 and dry['shuffled_controls']==20 and dry['shuffled_alerts']==0
    recall=json.loads((root/'canary_recall.json').read_text())
    assert recall['exact_replay_parity'] and len(recall['trials'])==100
    assert recall['flares_status']=='experimental_off'
    assert recall['positive_flare_triggers']==recall['sign_reversed_flare_triggers']==0
    shortlist=json.loads((root/'shortlist.json').read_text())
    assert len(shortlist)==summary['shortlist'] and all(r['verification_protocol']=='v2026.2' for r in shortlist)
    assert (root/'README.md').is_file() and (root/'survey_config.json').is_file()
elif v2:
    for name in ('summary.json','canary_recall.json','benchmark_recovery.json','shortlist.csv','README.md'):
        assert (root/name).is_file(), name
    assert summary['catalog_mode']=='offline_cache_only' and summary['catalog_requests']==0
    assert sum(r['trials'] for r in summary['canary_recall'].values())==150
    assert summary['after']['resources'].keys()==set(stages)
    assert summary['dry_run']['passing_periodic_or_flare_nulls']==0
    if summary['after'].get('sprint') in ('A2','A3'):
        assert all(r['trials']==r['coverage_eligible']==50 for r in summary['canary_recall'].values())
        canaries=json.loads((root/'canary_recall.json').read_text())['trials']
        assert len({r['star_uid'] for r in canaries})==150
        assert summary['dry_run']['permutation_invariant'] and summary['dry_run']['disjoint_buffered_splits']
        assert summary['dry_run']['stars']==200 and summary['dry_run']['shuffled_quiet_stars']==20
    rows=list(csv.DictReader((root/'shortlist.csv').open()))
    assert len(rows)==len({(r['star_uid'],r['kind']) for r in rows})
    if summary['after'].get('sprint') in ('A2','A3'):
        vet=json.loads((root/'pixel_vetting.json').read_text())
        assert {(r['star_uid'],r['kind']) for r in vet}=={(r['star_uid'],r['kind']) for r in rows}
        assert all(
            (r['disposition']=='tested' and 'fitted' in r and 'truth' in r)
            or (r['disposition']=='no_comparable_native_coverage' and 'pixel_reason' in r)
            for r in vet
        )
    if summary['after'].get('sprint')=='A3':
        assert summary['periodic_parity']['identical']
        assert len(summary['common_mode']['shared'])==10
        assert set(summary['flare_veto']['live'])=={'pre_asymmetry','pre_common_mode','post_common_mode'}
else:
    assert len(list(csv.DictReader(open('catalog.csv'))))==summary['catalog_names']
    assert len(list(csv.DictReader(open('review.csv'))))==summary['reviewed']
    assert len(json.loads((root/'repeat.json').read_text()))==12
    assert len(json.loads((root/'native_apertures.json').read_text()))>0
    ElementTree.parse('phase_folds.svg')
digests=[]
with tarfile.open(mode='w|', fileobj=sys.stdout.buffer) as tar:
    for f in sorted(root.rglob('*')):
        if not f.is_file() or f.is_symlink() or any(part.startswith('.') for part in f.parts):
            continue
        if f.suffix not in ('.csv','.json','.sqlite3','.npz','.svg','.md'):
            continue
        if f.suffix=='.json':
            json.dumps(json.loads(f.read_bytes()),allow_nan=False)
        with f.open('rb') as src:
            h=hashlib.file_digest(src,'sha256').hexdigest()
        digests.append(f'{h}  {f.as_posix()}\n')
        tar.add(f,arcname=f.as_posix())
    payload=''.join(digests).encode()
    entry=tarfile.TarInfo('SHA256SUMS')
    entry.size=len(payload)
    tar.addfile(entry,io.BytesIO(payload))
print('Sealed',len(digests),'artifacts',file=sys.stderr)
PY
(cd "$dest" && shasum -a 256 --check --quiet SHA256SUMS)
mv "$dest" "$out"
printf 'Verified %s\n' "$out"
