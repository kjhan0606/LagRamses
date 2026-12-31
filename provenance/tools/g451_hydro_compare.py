"""Measure the G451 solver and cosmology contrasts at one epoch."""
import json
import math
from pathlib import Path
import sys

import numpy as np

from g451_centre_rings import RADII, aperture_moments
from rar_zoom_ring_forces import measure


MODELS = ('lcdm_hllc', 'lcdm_llf', 'qumond_llf')


def load(path):
    return json.loads(path.read_text())


def contrast(a, b, c):
    if any(x is None for x in (a, b, c)):
        solver = matched = mixed = None
    else:
        assert all(math.isfinite(x) for x in (a, b, c))
        solver, matched, mixed = b-a, c-b, c-a
        assert math.isclose(solver+matched, mixed, abs_tol=1.e-13)
    return dict(lcdm_hllc=a, lcdm_llf=b, qumond_llf=c,
                lcdm_llf_minus_hllc=solver, qumond_minus_lcdm_llf=matched,
                qumond_minus_lcdm_hllc=mixed)


def observables(root, model):
    report = load(root/'report.json')['models'][model]
    measures = load(root/'measurements.json')
    full = report['full']
    condition = measures['conditions'][model]
    assert full['cells'] == 2015
    data = dict(
        enclosed_mass_change_since_previous_output=full['change_since_last'],
        mean_density_over_cosmic_mean=full['density_over_mean'],
        enclosed_tagged_gas_fraction=full['fraction_tagged'],
        peak_tagged_hydrogen_density_cm3=condition['peak_sf_nh_cm3'],
        finest_tagged_amr_level=condition['finest_tagged_level'],
        active_stars=report['active_stars'],
        stellar_births=report['births'],
        sinks=report['sinks'],
    )
    expansion = measures['fixed_sites']['expansion'].get(model)
    if expansion is not None:
        data['expansion_over_H_at_fixed_g451_site'] = expansion['sites']['g451_4']['proper_over_H']
    assert all(math.isfinite(x) for x in data.values())
    return data


def ring_metrics(snapshot, centre, normal, bulk):
    profile = measure(snapshot, RADII, [0.], np.asarray(centre), normal, 64,
                      ideal_gas_systemic_kms=bulk)
    stencils = {tuple(row['radii_kpc']):row for row in profile['radial_support']}
    rings = profile['rings']
    resolved = [row['azimuths_in_center_leaf'] == 0 and
                row['radius_physical_kpc'] >= 2*row['cell_width_physical_min_median_max_kpc'][-1]
                for row in rings]
    results = []
    for i, row in enumerate(rings):
        r = row['radius_physical_kpc']
        assert r == RADII[i]
        g = row['gas']
        stencil = stencils.get(tuple(RADII[i-1:i+2]))
        gradient_ok = bool(stencil and stencil['disjoint_rings'] and all(resolved[i-1:i+2]))
        data = dict(vphi_kms=g['mean_vphi_km_s'], vr_kms=g['mean_vr_km_s'],
                    vr_rms_kms=g['rms_vr_km_s'], sigma_phi_kms=math.sqrt(g['variance_vphi_km2_s2']),
                    inward_force_m_s2=row['inward_force_median_m_s2'],
                    thermal_support_km2_s2=g['thermal_support_km2_s2'] if gradient_ok else None,
                    radial_momentum_flux_km2_s2=g['radial_flux_term_km2_s2'] if gradient_ok else None)
        results.append(dict(radius_kpc=r, cells=row['distinct_leaf_cells'],
                            centre_cell_samples=row['azimuths_in_center_leaf'],
                            largest_cell_kpc=row['cell_width_physical_min_median_max_kpc'][-1],
                            resolved=resolved[i], radial_stencil_resolved=gradient_ok,
                            streaming_dominates=abs(data['vphi_kms']) > max(
                                data['vr_rms_kms'], data['sigma_phi_kms']),
                            measurements=data))
    return results


def common_frames(snapshots, states):
    """Hold each centre and plane fixed, while removing each local gas bulk velocity."""
    centres = {'lcdm_peak':tuple(states['lcdm_hllc']['peaks']['full']['xyz_box']),
               'qumond_peak':tuple(states['qumond_llf']['peaks']['full']['xyz_box'])}
    distinct = set(centres.values())
    cache = {}
    for key, path in snapshots.items():
        for name in ('aexp', 'box_kpc'):
            assert math.isclose(states[key][name], states['lcdm_hllc'][name], rel_tol=1.e-11)
        if path not in cache:
            cache[path] = aperture_moments(path, distinct, states[key])
    sites = {}
    for name, centre in centres.items():
        moments = {k:cache[path][centre] for k,path in snapshots.items()}
        site = dict(centre_box=centre,
                    local_gas_cells={k:v.count for k,v in moments.items()})
        sites[name] = site
        reference = moments['lcdm_hllc']
        if any(v.count < 3 for v in moments.values()):
            site['status'] = 'too_few_cells_in_bulk_aperture'
            continue
        j = reference.specific()
        norm = np.linalg.norm(j)
        if not math.isfinite(float(norm)) or norm <= 0:
            site['status'] = 'no_reference_gas_spin'
            continue
        normal = j/norm
        arms = [ring_metrics(snapshots[k], centre, normal, moments[k].bulk) for k in MODELS]
        rings = []
        for rows in zip(*arms, strict=True):
            assert all(row['radius_kpc'] == rows[0]['radius_kpc'] for row in rows)
            different = {k:contrast(*(row['measurements'][k] for row in rows))
                         for k in rows[0]['measurements']}
            rings.append(dict(radius_kpc=rows[0]['radius_kpc'], differences=different,
                              sampling={k:{f:v for f,v in row.items() if f not in (
                                  'radius_kpc','measurements')} for k,row in zip(MODELS,rows,strict=True)}))
        site.update(status='measured', normal=normal.tolist(),
                    bulk_velocity_kms={k:v.bulk.tolist() for k,v in moments.items()}, rings=rings)
    return dict(bulk_aperture_proper_kpc=2.,
                plane='Normal from the local LCDM HLLC gas angular momentum',
                sites=sites)


def main(base, mixed, matched, stage):
    left, right = (Path(base)/'analysis'/f'g451_pair_update_{i}' for i in (mixed, matched))
    left_files, right_files = [(p/'snapshots.txt').read_text().split() for p in (left, right)]
    assert len(left_files) == len(right_files) == 3
    assert left_files[0] == right_files[0] == stage and left_files[2] == right_files[2]
    reports = [load(root/'report.json') for root in (left, right)]
    assert all(r['stage'] == stage and r['scope'] == 'pair' for r in reports)
    assert reports[0]['preceding_stage'] == reports[1]['preceding_stage']
    assert math.isclose(reports[0]['z'], reports[1]['z'], rel_tol=1.e-11)
    files = dict(zip(MODELS, map(Path, (left_files[1], right_files[1], right_files[2])), strict=True))
    if stage == 'z39':
        assert files['lcdm_hllc'] != files['lcdm_llf'] and reports[0]['preceding_stage'] == 'step621'
        policies = [load(path.parents[1]/'policy.json') for path in files.values()]
        assert policies[0].get('hydro_transport', 'hllc_minmod') == 'hllc_minmod'
        assert [p['hydro_transport'] for p in policies[1:]] == ['llf_sonic_minmod'] * 2
        assert math.isclose(reports[0]['z'], 39., rel_tol=1.e-11)

    hllc = observables(left, 'l')
    llf = observables(right, 'l')
    qumond = observables(right, 'q')
    assert qumond == observables(left, 'q')
    comparison = {name:contrast(hllc[name], llf[name], qumond[name])
                  for name in hllc if name in llf and name in qumond}
    states = dict(zip(MODELS, (reports[0]['models']['l'], reports[1]['models']['l'],
                              reports[1]['models']['q']), strict=True))
    profiles = common_frames(files, states)
    if mixed == matched:
        assert profiles['sites']['lcdm_peak']['status']=='measured'
        assert all(q['lcdm_llf_minus_hllc'] in (0.,None)
                   for site in profiles['sites'].values() for ring in site.get('rings',())
                   for q in ring['differences'].values())
    print(json.dumps(dict(stage=stage, redshift=reports[0]['z'],
        compared_pair_reports=dict(mixed=int(mixed), matched=int(matched)),
        snapshots={name:str(path) for name,path in files.items()},
        purpose='Self-check with one native pair' if stage == 'step621'
        else 'Fixed-epoch gas and stellar response to matching the LCDM and QUMOND fluxes',
        measurements=comparison, common_frame_rings=profiles), indent=2, allow_nan=False))


if __name__ == '__main__':
    assert __debug__
    main(*sys.argv[1:])
