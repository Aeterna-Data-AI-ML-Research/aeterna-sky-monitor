"""Build the static sky explorer from the two archived F146 observations."""
import json
from pathlib import Path

import asdf
import numpy as np
from astropy.coordinates import SkyCoord
from PIL import Image

from roman_lmc_graphics_inputs import (
    Checks, DISCOVERY, DISCOVERY_SHA, compass, inverse, pixels, world,
)

DOCS = Path("docs/discoveries/variable-stars")
OUT = Path("site/sky-map")
ARCHIVE = Path("/independent")
CHECKS = Checks()


def verified(root, name, manifest="SHA256SUMS"):
    digest, = [line.split()[0] for line in (root / manifest).read_text().splitlines()
               if line.split()[1] == name]
    CHECKS.file(root / name, digest)
    return json.loads((root / name).read_text())


def sample_grid(frame, width, height):
    # Sky coordinates at the edges of equally spaced display cells, north
    # determined by WCS (detector +y points up). Validate cell midpoints.
    n = 64
    x = np.linspace(-.5, width - .5, n + 1) + frame.origin[0]
    y = np.linspace(height - .5, -.5, n + 1) + frame.origin[1]
    grid = world(frame.wcs, *np.meshgrid(x, y)).round(9)
    center = world(frame.wcs, *np.meshgrid((x[:-1]+x[1:])/2, (y[:-1]+y[1:])/2))
    approx = (grid[:, :-1, :-1]+grid[:, 1:, :-1]+grid[:, :-1, 1:]+grid[:, 1:, 1:])/4
    err = SkyCoord(*center, unit="deg").separation(SkyCoord(*approx, unit="deg")).arcsec
    if not np.isfinite(err).all() or err.max() > .01:
        raise ValueError(f"Excessive WCS interpolation error {err.max()} arcsec")
    return grid.tolist(), float(err.max())


def render(detector, path, digest, origin, targets):
    frame = pixels(CHECKS, path, digest, origin, schema="roman" if detector == "WFI09" else "wcs")
    h, w = frame.image.shape
    objects = []
    for name, sky in targets.items():
        x, y = inverse(frame.wcs, np.array(sky)) - frame.origin
        if not (0 <= x < w and 0 <= y < h):
            raise ValueError(f"{name} outside {detector}")
        objects.append(dict(id=name, sky=sky, x=x+.5, y=h-y-.5))
    grid, error = sample_grid(frame, w, h)
    axes = compass(frame.wcs, np.array(grid)[:, 32, 32])
    good = frame.valid()
    lo, hi = np.percentile(frame.image[good], [20, 99.7])
    signal = np.where(good, frame.image, lo)
    level = np.arcsinh(np.clip((signal-lo)/(hi-lo), 0, 1)*12)/np.arcsinh(12)
    display = np.rint(level*255).astype(np.uint8)
    display[~good] = 28
    Image.fromarray(display[::-1]).save(OUT / f"{detector}.webp", quality=93, method=5)
    print(detector, w, h, objects, "max midpoint error (arcsec)", error)
    return dict(width=w, height=h, product=path.name, sha256=digest,
                origin=frame.origin.tolist(), objects=objects, grid=grid,
                compass=axes, maxMidpointArcsec=error)


def main():
    meta = verified(DOCS, "files/figure_metadata.json")
    targets = {("LMC-" if k == "1272" else "WFI09-")+k: v["sky"]
               for k, v in meta["sources"].items()}
    coords = verified(DOCS/"wfi09-180283/files", "gate_receipt.json")["icrs_coords"]
    targets["WFI09-180283"] = [coords["ra_deg"], coords["dec_deg"]]
    coords_2986 = verified(DOCS/"wfi09-2986/files", "gate_receipt.json")["icrs_coords"]
    targets["WFI09-2986"] = [coords_2986["ra_deg"], coords_2986["dec_deg"]]
    obj = meta["overview_source_820"]
    source = ARCHIVE/"cutouts"/obj["product"]
    digest, = [line.split()[0] for line in (ARCHIVE/"SHA256SUMS").read_text().splitlines()
               if line.split()[1] == "cutouts/"+source.name]
    CHECKS.file(source, digest)
    with asdf.open(source) as stamp:
        origin = list(stamp["provenance"]["bounds"])
    maps = {
        "WFI01": render("WFI01", source, digest, origin, {"WFI01-820": obj["sky"]}),
        "WFI09": render("WFI09", DISCOVERY, DISCOVERY_SHA, [0, 0], targets),
    }
    (OUT/"fields.json").write_text(json.dumps(maps, allow_nan=False, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    main()
