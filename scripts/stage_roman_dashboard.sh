#!/bin/sh
set -eu

output=${1:?Specify a new directory for the dashboard artifact}
case "$output" in
  /*) ;;
  *) output="$PWD/$output" ;;
esac
cd "$(dirname "$0")/.."

set -- docs/discoveries/variable-stars/*/files/card_*.png
if [ ! -f "$1" ]; then
  echo 'No discovery cards found under docs/discoveries' >&2
  exit 1
fi

mkdir "$output"
cp index.html "$output/"
cp -R site "$output/site"

# Pages supplies the current owner/repository, even after a rename. Resolve
# external report links for readers without JavaScript. Local previews derive
# the project from the mount path in site/repository.js instead.
if [ -n "${GITHUB_REPOSITORY:-}" ]; then
  case "$GITHUB_REPOSITORY" in
    *[!a-zA-Z0-9._/-]*) echo 'Invalid GITHUB_REPOSITORY' >&2; exit 1 ;;
  esac
  repo="https://github.com/$GITHUB_REPOSITORY"
  for page in "$output/site/index.html" "$output"/site/*/*/index.html; do
    sed -E "s|href=\"https://github.com/[^\"]+\" data-github=\"\"|href=\"$repo\"|g;
            s|href=\"https://github.com/[^\"]+\" data-github=\"(docs/[^\"]+)\"|href=\"$repo/blob/main/\\1\"|g" \
      "$page" > "$page.new"
    if grep -q 'data-github=' "$page.new"; then
      echo "Unresolved GitHub link in $page" >&2
      exit 1
    fi
    mv "$page.new" "$page"
  done
fi

for asset in "$@" docs/discoveries/variable-stars/files/fig1_lmc_sky_and_detector_locations.png \
  docs/discoveries/variable-stars/files/fig1_lmc_sky_and_detector_locations.pdf \
  docs/discoveries/variable-stars/*/files/finder.png \
  docs/discoveries/variable-stars/*/files/measurements.json \
  docs/discoveries/variable-stars/*/files/light_curves.csv \
  docs/discoveries/variable-stars/wfi01-820/files/verification-gate-receipt.json \
  docs/discoveries/variable-stars/wfi09-184508/files/verification-gate-receipt.json \
  docs/discoveries/variable-stars/wfi01-820/files/detector-history.csv \
  docs/discoveries/variable-stars/wfi01-820/files/psf-wing-injections.csv \
  docs/discoveries/variable-stars/wfi01-820/files/verification-SHA256SUMS \
  docs/discoveries/variable-stars/wfi09-180283/files/map.svg \
  docs/discoveries/variable-stars/wfi09-180283/files/gate_receipt.json \
  docs/discoveries/variable-stars/wfi09-180283/files/SHA256SUMS \
  docs/discoveries/variable-stars/wfi09-180283/files/cadence_comparison.json \
  docs/discoveries/variable-stars/wfi09-180283/files/wing_leakage_limits.csv \
  docs/discoveries/variable-stars/wfi09-2986/files/gate_receipt.json \
  docs/discoveries/variable-stars/wfi09-2986/files/v2026.4-gate-receipt.json \
  docs/discoveries/variable-stars/wfi09-2986/files/v2026.4-summary.md \
  docs/discoveries/variable-stars/wfi09-2986/files/sprint16-gate-receipt.json \
  docs/discoveries/variable-stars/wfi09-2986/files/sprint16-summary.md \
  docs/discoveries/variable-stars/wfi09-2986/files/sprint17-gate-receipt.json \
  docs/discoveries/variable-stars/wfi09-2986/files/sprint17-summary.md \
  docs/discoveries/variable-stars/wfi09-2986/files/SHA256SUMS \
  docs/discoveries/variable-stars/wfi09-2986/files/sprint9_diagnostics.svg \
  docs/discoveries/variable-stars/wfi09-2986/files/sprint11_minimum.svg \
  docs/discoveries/variable-stars/wfi09-2986/files/sprint12_alternation.svg \
  docs/discoveries/variable-stars/wfi09-2986/files/phased_images.png \
  docs/discoveries/variable-stars/*/files/illustration.jpg \
  docs/discoveries/variable-stars/*/files/illustration.gif; do
  test -f "$asset"
  mkdir -p "$output/$(dirname "$asset")"
  cp "$asset" "$output/$asset"
done

# Nginx workers need read access even when the source volume reports owner-only modes.
find "$output" -type d -exec chmod 755 {} +
find "$output" -type f -exec chmod 644 {} +
