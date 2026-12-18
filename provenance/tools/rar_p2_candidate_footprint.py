"""Compare two selected moment-zero footprints and r-band images, without kinematics."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import label


def read_map(filename, expected):
    path = Path(filename)
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Input checksum mismatch: {path}")
    image, header = fits.getdata(path, header=True)
    image = np.asarray(image.squeeze(), dtype=float)
    if image.ndim != 2 or header.get("BUNIT", "").lower().replace(" ", "") != "jy/beam*hz":
        raise ValueError("Expected a two-dimensional integrated H I intensity map")
    wcs = WCS(header).celestial
    positive = np.isfinite(image) & (image > 0)
    labels, n = label(positive)
    if not n:
        raise ValueError("Empty positive footprint")
    weights = np.bincount(labels[positive], weights=image[positive])
    weights[0] = 0
    main = labels == weights.argmax()
    return image, wcs, positive, main


def overlap(first, second, component):
    image1, wcs1, positive1, main1 = first
    _, wcs2, positive2, main2 = second
    sel1, sel2 = (main1, main2) if component else (positive1, positive2)
    y, x = np.where(sel1)
    sky = wcs1.pixel_to_world(x, y)
    xx, yy = wcs2.world_to_pixel(sky)
    finite = np.isfinite(xx) & np.isfinite(yy)
    ix = np.zeros(len(xx), dtype=int)
    iy = np.zeros(len(yy), dtype=int)
    ix[finite] = np.rint(xx[finite]).astype(int)
    iy[finite] = np.rint(yy[finite]).astype(int)
    inside = finite & (ix >= 0) & (iy >= 0) & (ix < sel2.shape[1]) & (iy < sel2.shape[0])
    common = np.zeros(len(xx), dtype=bool)
    common[inside] = sel2[iy[inside], ix[inside]]
    weights = image1[y, x]
    covered_pixels = int(inside.sum())
    covered_intensity = float(weights[inside].sum())
    return {"source_pixels": int(len(x)), "inside_other_cutout": covered_pixels,
            "source_fraction_covered": float(inside.mean()),
            "overlapping_pixels": int(common.sum()),
            "overlap_fraction_of_covered_pixels": float(common.sum() / covered_pixels) if covered_pixels else None,
            "overlap_fraction_of_covered_intensity": float(weights[common].sum() / covered_intensity) if covered_intensity else None}


def main():
    base = Path('/gpfs/kjhan/RAR_QUMOND/analysis')
    maps = base / 'rar_p2_dr2h_maps_1769277/maps'
    optical = base / 'rar_p2_skymapper_images_1778922/images'
    names = ['WALLABY J130311-172230', 'WALLABY J130323-172339']
    paths = [maps / ('WALLABY_' + n.split()[-1] + '_NGC_5044_High-Res_TR1_mom0.fits') for n in names]
    hashes = ['50f90ee6725b32a9da1fe512ba961f48977c09ba7b413aa5048cc861c4f6bc8f',
              '2aa71a5f31d4f4776167172896fd290b4de067f9d6a6283f6be53f07c72df5ab']
    hi = [read_map(p, h) for p, h in zip(paths, hashes)]
    results = {'definition': 'Native positive moment-zero pixels mapped to nearest other pixel; no beam dilation',
               'limits': 'Two-dimensional selected moment-zero products only. Outside the other cutout, emission is unknown, not zero; no channel or line-of-sight separation information.',
               'directions': {}}
    for a, b in [(0, 1), (1, 0)]:
        results['directions'][f'{names[a]} -> {names[b]}'] = {
            'all_positive': overlap(hi[a], hi[b], False),
            'largest_flux_component': overlap(hi[a], hi[b], True)}
    fig = plt.figure(figsize=(10, 4.7))
    inventory = json.loads((base / 'rar_p2_skymapper_images_1778922/images.json').read_text())
    for i, name in enumerate(names):
        path = optical / f'candidate{i+1}_r_image.fits'
        row = next(v for v in inventory['results'] if v['name'] == name and v['band'] == 'r')
        if hashlib.sha256(path.read_bytes()).hexdigest() != row['image']['sha256']:
            raise ValueError('Optical input checksum mismatch')
        data, header = fits.getdata(path, header=True)
        data = np.asarray(data, dtype=float)
        wcs = WCS(header).celestial
        finite = data[np.isfinite(data)]
        low, high = np.percentile(finite, [15, 99.7])
        ax = fig.add_subplot(1, 2, i + 1, projection=wcs)
        ax.imshow(data, origin='lower', cmap='gray_r', vmin=low, vmax=high)
        for j, color in [(i, 'tab:blue'), (1-i, 'tab:orange')]:
            im, hwcs, _, component = hi[j]
            peak = float(im[component].max())
            ax.contour(np.where(component, im, np.nan), levels=peak*np.array([.15, .35, .65]),
                       colors=[color], linewidths=.8, transform=ax.get_transform(hwcs))
        ax.text(.03, .97, name.replace('WALLABY ', ''), transform=ax.transAxes,
                va='top', fontsize=10, color='black', bbox={'facecolor':'white', 'alpha':.8, 'edgecolor':'none'})
        ax.text(.03, .03, 'blue: target H I\nother H I: no contours in crop', transform=ax.transAxes,
                va='bottom', fontsize=9, color='black', bbox={'facecolor':'white', 'alpha':.8, 'edgecolor':'none'})
        ax.set_xlabel('RA')
        ax.set_ylabel('Dec')
    fig.tight_layout()
    fig.savefig('candidate_footprints.pdf', bbox_inches='tight')
    fig.savefig('candidate_footprints.png', dpi=150, bbox_inches='tight')
    Path('overlap.json').write_text(json.dumps(results, indent=2) + '\n')


if __name__ == '__main__':
    main()
