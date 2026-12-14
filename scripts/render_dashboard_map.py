"""Render the five-source web map without changing the sealed publication figure.

Run in the science image with the project's graphics wheels, src on PYTHONPATH,
data mounted at /science and the repository root as working directory.
"""
import json
from pathlib import Path

import numpy as np
from roman_lmc_graphics_inputs import DISCOVERY, DISCOVERY_SHA, Checks, inverse, pixels
from roman_lmc_graphics_render import figure_one, save, stretch
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle


def main():
    docs = Path('docs/discoveries/variable-stars')
    target = docs / 'wfi09-180283/files'
    checks = Checks()
    for folder, manifest, name in [
        (docs, 'SHA256SUMS', 'files/figure_metadata.json'),
        (target, 'SHA256SUMS', 'gate_receipt.json'),
    ]:
        hashes = {line.split()[1]: line.split()[0] for line in (folder / manifest).read_text().splitlines()}
        checks.file(folder / name, hashes[name])
    meta = json.loads((docs / 'files/figure_metadata.json').read_text())
    obj = json.loads((target / 'gate_receipt.json').read_text())
    assert obj['candidate_id'] == 'WFI09-180283'
    coord = obj['icrs_coords']
    sky = np.array([coord['ra_deg'], coord['dec_deg']])
    raw = pixels(checks, DISCOVERY, DISCOVERY_SHA, [0, 0], schema='roman')
    xy = inverse(raw.wcs, sky)
    assert np.all((xy >= 0) & (xy < 4088))
    for row in meta['sources'].values():
        np.testing.assert_allclose(inverse(raw.wcs, np.array(row['sky'])),
                                   row['discovery_pixel_xy'], atol=1e-4, rtol=0)
    image = np.where(raw.valid(), raw.image, np.float32(np.nan))
    fig = figure_one(meta, image)
    a, b = fig.axes
    fig.texts[-1].set_text('Panel A locates five sources. Panel B shows the WFI09 exposure. Gray pixels are masked.')
    teal = '#00726f'
    a.scatter(*sky, s=30, facecolors=teal, edgecolors='white', lw=.65, zorder=6)
    a.annotate(obj['candidate_id'], sky, xytext=(-102, -38), textcoords='offset points',
               fontsize=8, color=teal, weight='bold', zorder=7,
               arrowprops=dict(arrowstyle='-', lw=.7, color=teal))
    b.add_patch(Rectangle(xy - 52, 104, 104, fill=False, lw=1.1, ec='white'))
    label = b.annotate(obj['candidate_id'], xy, xytext=(37, -5), textcoords='offset points',
                       color='white', fontsize=8, weight='bold',
                       bbox=dict(boxstyle='round,pad=.22', fc=teal, ec='white', lw=.55),
                       arrowprops=dict(arrowstyle='-', color='white', lw=.8, shrinkB=6))
    fig.canvas.draw()
    box = label.get_bbox_patch().get_window_extent()
    print('WFI09 pixel', xy, 'homepage label left, center y, width at 300 dpi',
          np.round(np.array([box.x0, fig.bbox.height - box.y0 - box.height/2, box.width])*300/fig.dpi))
    save(fig, Path('site/images'), 'lmc-five-sources', pdf=True)

    # Keep the native pixel grid. Draw the ring at the fractional WCS position.
    x, y = np.rint(xy).astype(int) - [40, 22]
    finder = plt.figure(figsize=(8, 4.5))
    ax = finder.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    stretch(ax, image[y:y+45, x:x+80])
    ax.add_patch(Circle(xy - [x, y], 3, fill=False, lw=1.4, ec='#75fff0'))
    finder.savefig('site/images/wfi09-180283-finder.png', dpi=120)
    plt.close(finder)


if __name__ == '__main__':
    main()
