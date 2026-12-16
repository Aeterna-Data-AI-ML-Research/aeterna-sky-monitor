# Discovery browser

Read-only web UI over the local Roman LMC discovery ledger: `progress.sqlite3`, screening JSON, light curves, and native stamps.

## Start

From the repository root, with Docker running and discovery files under `tmp/`:

```sh
bash scripts/run_discovery_browser.sh
```

Open [http://127.0.0.1:8080](http://127.0.0.1:8080).

The launcher refuses to start if `tmp/roman-lmc-discovery/progress.sqlite3` is missing (so Docker cannot create empty bind-mount dirs). It builds [`Dockerfile`](Dockerfile) (tar stream, so macOS `._*` xattr errors are skipped) and mounts:

| Host path | Container path | Mode |
| --- | --- | --- |
| `tmp/roman-lmc-discovery` | `/data/discovery` | read-only |
| `tmp/roman-verification` | `/data/verification` | read-only |

Stop with Ctrl-C. The container uses `--rm`.

## What you can do

- Scoreboard for the latest screening (`Scanned · Confirmed · Real Leads · Rejected · Parked`)
- Search stars by id, patch, period, or disposition
- Open a star: period, catalog cone, light curve, median stamp
- Browse SQLite tables (`possible_leads_needs_data`, `receipts`, and the rest of the ledger)

This does not download MAST exposures or re-run discovery.

## Dockerfile (manual)

```sh
cd web/discovery-browser
docker build -t roman-discovery-browser .
docker run --rm --read-only --tmpfs /tmp --cpus 1.5 --memory 1g --memory-swap 1g \
  -p 127.0.0.1:8080:8080 \
  -e ROMAN_DISCOVERY_ROOT=/data/discovery \
  -e ROMAN_VERIFICATION_ROOT=/data/verification \
  --mount "type=bind,src=$(cd ../.. && pwd)/tmp/roman-lmc-discovery,dst=/data/discovery,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/tmp/roman-verification,dst=/data/verification,readonly" \
  roman-discovery-browser
```

On a macOS volume where `docker build .` fails with `failed to xattr …/._*`, use the root launcher instead of a directory build.

Health check: `GET /api/health`.
