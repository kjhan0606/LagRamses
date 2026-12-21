"""Compare DDO 154 circular-speed profiles on the same 13 published rings."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from bimond_ddo154_convergence import read_run
from ngc2403_external_halo import DARK_FRACTION, dm_v2, write_table

ANGLES = np.arange(120, 301, 15)


def mismatch(x, y, error):
    """Minimum largest ring residual in quoted error widths, with one scale on x."""
    ratio = y / x
    widths = error / x
    gap = (ratio[:, None] - ratio[None, :]) / (widths[:, None] + widths[None, :])
    i, j = np.unravel_index(np.argmax(gap), gap.shape)
    t = gap[i, j]
    scale = ratio[i] - t * widths[i]
    residual = np.abs(y - scale * x) / error
    np.testing.assert_allclose(residual.max(), t, atol=1e-10)
    # Independent primal solution, including the nonnegative-scale constraint.
    design = np.column_stack([np.r_[x, -x], -np.tile(error, 2)])
    fit = linprog([0, 1], A_ub=design, b_ub=np.r_[y, -y], bounds=(0, None))
    if not fit.success:
        raise ValueError(fit.message)
    np.testing.assert_allclose(fit.fun, t, atol=1e-9)
    return dict(fixed_max_widths=float(np.max(np.abs(x-y)/error)),
                shape_max_widths=float(t), speed_multiplier=float(scale),
                limiting_low_arcsec=int(ANGLES[j]), limiting_high_arcsec=int(ANGLES[i]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', nargs='+', type=Path)
    args = parser.parse_args()
    source = json.loads(Path('source_contract.json').read_text())
    halo = json.loads(Path('halo.json').read_text())
    assert source['distance_mpc']==halo['distance_mpc']==4.04 and source['stellar_mass_to_light']==.5
    assert halo['dark_fraction_of_dmo_halo']==DARK_FRACTION
    table = np.loadtxt('iorio.txt')
    rows = table[np.isin(table[:,0], ANGLES)]
    np.testing.assert_array_equal(rows[:,0], ANGLES)
    vr, vd, observed, error = rows[:,[2,4,6,7]].T
    assert np.all(error > 0) and np.max(abs(np.hypot(vr,vd)-observed))<.008
    radii = ANGLES * (source['distance_mpc']*1000*np.pi/648000)
    anchors = halo['observations']['SPARC']['anchors']
    scores, curves, seen = [], [], set()
    for directory in args.runs:
        grid, _, _ = read_run(directory)
        if grid in seen:
            raise ValueError('Duplicate grid')
        seen.add(grid)
        data = np.genfromtxt(directory/'curves.csv', delimiter=',', names=True)
        data = np.sort(data[data['fraction']==0],order='radius_kpc')
        np.testing.assert_allclose(data['radius_kpc'],radii,rtol=1e-13)
        q, b = data['opposite_eh_kms'], data['positive_eh_kms']
        def compare(x_name, y_name, x, y, **params):
            scores.append(dict(box_kpc=grid[0], mesh=grid[1], scaled_profile=x_name,
                               reference=y_name, anchor=params.get('anchor',''),
                               stellar_offset_dex=params.get('ds',''), concentration_offset_dex=params.get('dc',''),
                               **mismatch(x,y,error)))
        compare('rational_BIMOND','QUMOND',b,q)
        compare('QUMOND','observed',q,observed)
        compare('rational_BIMOND','observed',b,observed)
        nominal = {}
        for anchor, cases in anchors.items():
            assert len(cases)==9
            for case in cases:
                dark2=dm_v2(radii,case['dmo_m200c_msun'],case['r200c_kpc'],case['c200c'])
                nfw=np.sqrt(data['bar_kms']**2+dark2)
                ds,dc=case['stellar_offset_dex'],case['concentration_offset_dex']
                params=dict(anchor=anchor,ds=ds,dc=dc)
                compare('NFW_plus_baryons','QUMOND',nfw,q,**params)
                compare('NFW_plus_baryons','observed',nfw,observed,**params)
                if ds==dc==0:
                    nominal[anchor]=nfw
        for i,angle in enumerate(ANGLES):
            curves.append(dict(box_kpc=grid[0],mesh=grid[1],arcsec=int(angle),radius_kpc=radii[i],
                               observed_kms=observed[i],uncertainty_kms=error[i],
                               qumond_kms=q[i],rational_bimond_kms=b[i],baryon_kms=data['bar_kms'][i],
                               nfw_sparc_kms=nominal['sparc_m_l_0p5'][i],nfw_zhang_kms=nominal['zhang_photometry'][i]))
    write_table(Path('scores.csv'),scores)
    write_table(Path('rings.csv'),curves)


if __name__ == '__main__':
    main()
