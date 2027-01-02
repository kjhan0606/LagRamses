"""Measure each original G451 stellar-frame rotation curve on its own observed support."""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

from g451_equal_acceleration import FINE, interpolate, segments
from g451_z29_transfer import bridge_pair, check_transfer
from g451_first_rar_observer import job_id, parse_manifest, receipt
from g451_joint_rar import profile_statistics
from g451_l13_history import LATE_SUCCESSORS, axis_depends_on_one_star
from g451_sky_rotation import measure, RING_METHOD
from g451_sparc import INPUTS, context, read_points, samples_for
from rar_zoom_matched_rar import G_DAGGER, streaming_radii_by_model

WATCH = '1f1bae12226062ac0e4dee6b3ed6d0088e05d835'
RADII = [.25,.5,1.,2.,4.,8.,12.,16.,20.87]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def intervals(rings, radii, support, views):
    for segment in segments(rings, radii, support, views, check_fit_radius=True):
        if not np.all(np.diff(segment.log_gbar, axis=1) < 0):
            continue
        lower, upper = segment.bracket()
        hi = min(10.**upper, G_DAGGER)
        if 10.**lower < hi:
            yield segment, float(10.**lower), float(hi)


def compare(segment, lo, hi, samples):
    ref = context(samples, lo, hi)
    observed = ref['strict']
    x = ref['log_gbar']
    rows = []
    for inc, angles in sorted(segment.projected.items()):
        # A single position angle must give two accepted, co-rotating fits.
        values = np.asarray([angles[pa] for pa in sorted(angles)])
        projected = [interpolate(values, segment.weights(g)) for g in x]
        residual = profile_statistics(projected, np.asarray(ref['empirical_log_g']))
        offset = None
        if observed['galaxies']:
            offset = dict(
                fine_median_dex=np.subtract(residual['fine_median_dex'],observed['residual_dex'][1]).tolist(),
                outer_minus_inner_dex=residual['outer_minus_inner_fine_median_dex']-
                observed['outer_minus_inner_dex'][1])
        rows.append(dict(inclination_deg=inc, position_angles_deg=sorted(angles),
                         projected_residual=residual, projected_minus_sparc_median=offset))
    return dict(radii_kpc=segment.radii.tolist(), gbar_bounds_m_s2=[lo,hi],
                fine_sample_radii_kpc=[float(10.**interpolate(np.log10(segment.radii)[None,:],
                                                segment.weights(g))[0,FINE]) for g in x],
                sparc=ref, views=rows)


def native_quality(model, row, resolved):
    chosen, group = row['selected'], row['group']
    check(chosen == resolved['stellar_association'] and
          all(chosen[k]==group[k] for k in ('centre_box','stars','first_star_id','stellar_mass_msun')),
          'stellar centre mismatch')
    bad_spin = axis_depends_on_one_star(group['stars'],group['kinematics']['leave_one_out_spin'])
    result = dict(stars=group['stars'], unstable_spin=bad_spin, cdm_resolution=None)
    if model == 'l':
        halo = resolved['overdensity_at_stellar_centre']
        low,high = halo['fine_cdm_count_bounds']
        check(halo['centre_box']==chosen['centre_box'] and halo['finest_cdm_target']==1_000_000
              and 0<=low<=high, 'invalid stellar-centred CDM resolution')
        result['cdm_resolution'] = dict(fine_count_bounds=[low,high],
            meets_target=halo['status']=='radius_bracketed' and low>=1_000_000)
    return result


def individual(profile, sky, resolution, model, samples, project):
    row = profile['models'][model]
    r = np.asarray(profile['proper_radii_kpc'],float)
    usable = streaming_radii_by_model(profile)[model]
    output = dict(native_status=row['status'], native_streaming_kpc=sorted(usable),
                  projection=None, intervals=[])
    check(usable == {p['radius_kpc'] for p in row['rings'] if not p['flags']},'wrong native support')
    if not usable:
        return dict(output,status='no_resolved_streaming')
    check(row['status']=='stellar_frame' and row['stars']>0, 'missing stellar frame')
    for ring, shell in zip(row['rings'],row['particle_profile']['apertures'],strict=True):
        check(ring['radius_kpc']==shell['radius_kpc'] and
              bool(shell['coarse_cdm_count'])==('enclosed_coarse_cdm' in ring['flags']),
              'inconsistent CDM contamination')
    quality = output['quality'] = native_quality(model,row,resolution['models'][model])
    if quality['unstable_spin']:
        return dict(output,status='stellar_axis_lost_on_omission')
    if model=='l' and not quality['cdm_resolution']['meets_target']:
        return dict(output,status='insufficient_cdm_resolution')
    if not any(intervals(row['rings'],r,usable,[])):
        return dict(output,status='no_outward_low_acceleration_interval')
    if sky['status']=='evaluated':
        check(sky['stage']==profile['stage'] and np.array_equal(sky['radii_kpc'],r)
              and sky['radial_method']==RING_METHOD,'different projection geometry')
        source = 'paired_projection'
        fields = sky['models'][model]
    else:
        check(sky['status']=='no_common_stellar_streaming' and sky['stage']==profile['stage']
              and not all(streaming_radii_by_model(profile).values()), 'unexpected paired projection')
        source = 'individual_projection'
        fields = project(model,row,r)
    output['projection'] = dict(source=source,views=fields['views'])
    for segment,lo,hi in intervals(row['rings'],r,usable,fields['views']):
        output['intervals'].append(compare(segment,lo,hi,samples))
    accepted = [p for p in output['intervals'] if p['views']]
    if not accepted:
        return dict(output,status='no_resolved_projection')
    covered = any(p['sparc']['strict']['galaxies'] for p in accepted)
    return dict(output,status='local_reference_available' if covered else 'no_continuous_sparc_branch')


def project_one(path, group, radii):
    # Same geometric annulus boundaries and aperture as g451_sky_rotation.paired_views.
    mid = np.sqrt(radii[1:]*radii[:-1])
    edges = np.r_[radii[0]**2/mid[0],mid,radii[-1]**2/mid[-1]]
    return measure(path, group, edges, 2*radii[-1], radii=radii)


def follow(audit, link):
    successor = audit['next']
    if successor is None:
        check(link==['end'],'invalid terminal watcher')
        return None
    phase, pair, child = link
    check(phase==successor['stage']==LATE_SUCCESSORS[audit['stage']] and
          job_id(pair)==successor['pair'], 'watcher points to a different epoch')
    return dict(stage=phase, watch=job_id(child), pair=pair)


def observe(base, watch, stage, samples, *, revision=WATCH):
    evidence={}
    a=base/'analysis'
    _,get=receipt(a/f'g451_stellar_watch_{job_id(watch)}',evidence,'G451_STELLAR_WATCH_VERIFIED '+stage)
    check(get('revision.txt').strip()==revision,'unexpected observer revision')
    audit=json.loads(get('audit.json'))
    summary=json.loads(get('summary.json'))
    check(stage==audit['stage']==summary['stage'] and audit['triggered']==summary['triggered']
          and audit['triggered']==any(summary['active_stars'].values()),'inconsistent stellar census')
    rev,phase,pair,l,q,_=get('request.txt').split()
    check((rev,phase,pair,l,q)==(revision,stage,audit['pair'],audit['writers']['l'],audit['writers']['q']),
          'wrong writer IDs')
    result=dict(watch=watch,stage=stage,pair=pair,writers=audit['writers'],models={},evidence=evidence,
                next=follow(audit,get('next.txt').split()), paired_status=summary['status'])
    for m in 'lq':
        n=summary['active_stars'][m]
        check(n==audit['census'][m]['active_stars'] and n>=0,'wrong particle count')
        result['models'][m]=dict(status='no_active_stars',active_stars=n,intervals=[])
    if not audit['triggered']:
        return result
    manifests=parse_manifest(get('products.sha256'))
    def verified(kind, marker):
        directory=a/f'g451_{kind}_{watch}'
        _,read=receipt(directory,evidence,marker+' '+stage)
        check(evidence[str(directory/'artifacts.sha256')]==manifests[str(directory/'artifacts.sha256')]
              and read('revision.txt').strip()==revision, 'different watcher products')
        return read
    native=verified('rar_epoch','G451_RAR_EPOCH_VERIFIED')
    resolved=verified('resolution','G451_RESOLUTION_VERIFIED')
    profile=json.loads(native('pair.json'))
    projection=json.loads(native('projected_rotation.json'))
    resolution=json.loads(resolved('resolution.json'))
    check(stage==profile['stage']==resolution['stage'] and profile['proper_radii_kpc']==RADII
          and profile==json.loads(resolved('stellar_rar.json')) and resolution['verified_rar_report']
          and math.isclose(resolution['z'],1/profile['aexp']-1,abs_tol=1e-11,rel_tol=1e-11),
          'unmatched stellar analysis')
    result.update(aexp=profile['aexp'],paired_projection=projection['status'])
    def project(model,row,radii):
        path=Path(row['snapshot'])
        root=base/'runs'/f'g451_{stage}_{model}_{job_id(audit["writers"][model])}'
        check(path.resolve(strict=True)==path and path.parents[1]==root,'wrong AMR writer')
        _,writer=receipt(root,evidence,'G451_'+stage.upper()+'_VERIFIED '+model)
        files=parse_manifest(writer('checkpoint.sha256'))
        for f in [path,path.with_name('info_'+path.stem[-5:]+'.txt')]:
            with f.open('rb') as stream:
                digest=hashlib.file_digest(stream,'sha256').hexdigest()
            check(digest==files[str(f.relative_to(root))],'changed AMR input')
            evidence[str(f)]=digest
        return project_one(path,row['group'],radii)
    for m,path in zip('lq',audit['snapshots'],strict=True):
        row=profile['models'][m]
        count=summary['active_stars'][m]
        check(path==row['snapshot'] and row['stars']<=count, 'snapshot and stellar census differ')
        if count:
            result['models'][m]=dict(individual(profile,projection,resolution,m,samples,project),
                                     active_stars=count)
        else:
            check(not row['rings'], 'rings without stars')
    return result


def register(base, previous, watch, stage, *, revision=WATCH):
    """Bind a new analysis to the successful stellar observer and its predecessor."""
    evidence = {}
    root = base/'analysis'
    _, prior = receipt(root/f'g451_stellar_watch_{job_id(previous)}', evidence)
    audit = json.loads(prior('audit.json'))
    link = follow(audit, prior('next.txt').split())
    expected = audit['next']
    if stage=='z24' and previous=='1924299' and link and link['watch']!=watch:
        _, read = receipt(root/f'g451_stellar_watch_{job_id(watch)}', evidence, 'G451_STELLAR_WATCH_VERIFIED z24')
        pair = json.loads(read('audit.json'))['pair']
        expected = bridge_pair(base, evidence, previous, watch, revision, pair)
        link = dict(stage=stage,watch=watch,pair=pair)
    elif stage=='z29' and previous=='1923742' and revision!=WATCH:
        replacement=check_transfer(base, evidence, previous, watch, revision)
        link=dict(stage=stage,watch=watch,pair=replacement)
    else:
        check(prior('revision.txt').strip()==revision, 'different predecessor revision')
    check(link and link['stage']==stage and link['watch']==job_id(watch), 'observer is not the registered successor')
    _, current = receipt(root/f'g451_stellar_watch_{watch}', evidence, 'G451_STELLAR_WATCH_VERIFIED '+stage)
    check(current('request.txt').split()==[revision,stage,link['pair'],expected['l'],expected['q'],previous],
          'unrelated stellar observer')
    return evidence


if __name__ == '__main__':
    root,previous,watch,stage=sys.argv[1:]
    base=Path(root)
    # The job stages both observers at the same Git revision.
    revision=Path('revision.txt').read_text().strip()
    parent=register(base,previous,watch,stage,revision=revision)
    points,_=read_points(Path.cwd())
    data=observe(base,watch,stage,samples_for(points),revision=revision)
    data.update(sparc_sha256=INPUTS, prior=parent, scope='Separate local context per model. No paired detection, '
                'cosmological calibration or resolution convergence follows from these offsets.')
    print(json.dumps(data,indent=2,allow_nan=False))
