"""Compare the two native gravity states at the exact same leaf addresses."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from g451_force_points import frame_directions
from ramses_snapshot_units import M_PER_KPC, proper_radial_moments


def collect(root, meta, nranks, *, potential=False):
    spec = (root/'clock_cells.txt').read_text().splitlines()
    epoch,n = map(int,spec[0].split())
    keys = [tuple(map(int,s.split())) for s in spec[1:]]
    assert keys == sorted(set(keys)) and len(keys)==n and epoch==meta['step']
    index = {key:i for i,key in enumerate(keys)}
    values = np.full((2, n, 11), np.nan)
    refreshed_phi = np.full(n, np.nan) if potential else None
    owners = np.full((2,n),-1)
    for rank in range(1,nranks+1):
        for raw in (root/f'clock_{rank:05d}.txt').read_text().splitlines():
            words = raw.split()
            step,phase,level,key = map(int,words[:4])
            assert len(words) in (15, 16) and step == epoch and phase in (1, 2)
            k = index[level,key]
            assert owners[phase-1,k]==-1
            owners[phase-1,k] = rank
            values[phase-1, k] = np.asarray(words[4:15], dtype=float)
            if potential and phase == 2:
                if len(words) != 16 or not np.isfinite(float(words[15])):
                    raise ValueError("The clock record lacks a synchronized potential")
                refreshed_phi[k] = float(words[15])
    assert (owners>0).all() and np.isfinite(values).all()
    np.testing.assert_array_equal(owners[0],owners[1])
    np.testing.assert_array_equal(values[0,:,:3],values[1,:,:3])
    for col,key in enumerate(('a','time')):
        np.testing.assert_allclose(values[:,:,col],meta[key],rtol=2.e-14,atol=0)
    assert np.all(values[:,:,2]>0)
    records = (values[0, :, 3:], values[1, :, 3:], values[0, :, 2], np.asarray(keys))
    if potential:
        return (*records, refreshed_phi)
    return records


def internal(x):
    return x[:,7]-.5*(x[:,4:7]**2).sum(axis=1)/x[:,3]


def verify(reference, before, after, dt, *, measure_pre_refresh_changes=False):
    assert before.shape==after.shape==reference.shape==(len(dt),8)
    assert np.isfinite(reference).all() and (reference[:,3]>1.e-10).all()
    # The checkpoint precedes AGN and sink processing. Measure the change
    # before the old half kick in representable float64 values, field by field.
    changes = {}
    for i,name in enumerate(('fx','fy','fz','rho','px','py','pz','energy')):
        x,y = reference[:,i],before[:,i]
        same_sign = np.sign(x) == np.sign(y)
        if not measure_pre_refresh_changes:
            np.testing.assert_array_equal(np.sign(x),np.sign(y))
        steps = np.abs(np.abs(x).view(np.int64)-np.abs(y).view(np.int64))
        changes[name] = dict(different=int((x!=y).sum()),
                             max_ulp=int(steps[same_sign].max()) if same_sign.any() else None,
                             max_abs=float(np.abs(x-y).max()))
        if measure_pre_refresh_changes:
            changes[name]["sign_changes"] = int((~same_sign).sum())
    print('Checkpoint differences:',changes,file=sys.stderr,flush=True)
    np.testing.assert_array_equal(reference[:,:3],before[:,:3])
    if not measure_pre_refresh_changes:
        np.testing.assert_array_equal(reference[:,3],before[:,3])
        np.testing.assert_array_max_ulp(reference[:,4:],before[:,4:],maxulp=2)
    np.testing.assert_array_equal(before[:,3],after[:,3])
    assert (before[:,3] > 0.).all()
    # Subtract and add the two gravity half kicks. The energy update
    # preserves internal energy, even if the bulk kinetic energy is large.
    delta_p = (.5*dt*before[:,3])[:,None]*(after[:,:3]-before[:,:3])
    dp = after[:,4:7]-before[:,4:7]
    scales = np.maximum(np.abs(before[:,4:7]),np.abs(after[:,4:7]))
    scales += (.5*dt*before[:,3])[:,None]*np.maximum(np.abs(before[:,:3]),np.abs(after[:,:3]))
    err = np.max(np.abs(dp-delta_p)/np.maximum(scales,1.e-50))
    thermal = np.max(np.abs(internal(after)-internal(before))/np.maximum(before[:,7],after[:,7]))
    assert min(internal(after).min(),internal(before).min())>0
    assert err<5.e-14 and thermal<5.e-14
    return dict(sampled_leaves=len(dt),before_sync_minus_checkpoint=changes,
                momentum_error_over_local_scale=err,internal_energy_error_over_total=thermal,
                dt_code_range=[dt.min(),dt.max()])


def measure(data, frame, meta):
    count = meta['azimuths']
    radial,tangent = frame_directions(frame,count)
    v = data[frame['index']]
    cell = v[1:].reshape(-1,count,8)
    local = (cell[:,:,:3]-v[0,:3])*meta['force_si']
    g = -(local*radial).sum(axis=-1)
    vel = cell[:,:,4:7]/cell[:,:,3,None]*meta['vel_kms']-frame['bulk_kms']
    vphi = (vel*tangent).sum(axis=-1)
    vr = (vel*radial).sum(axis=-1)
    w = cell[:,:,3]
    w = w/w.sum(axis=1,keepdims=True)
    mean = (w*vphi).sum(axis=1)
    return dict(inward_m_s2=np.median(g,axis=1),vphi_kms=mean,
                sigma_phi_kms=np.sqrt((w*(vphi-mean[:,None])**2).sum(axis=1)),
                vr_kms=(w*vr).sum(axis=1),vr_rms_kms=np.sqrt((w*vr**2).sum(axis=1)),
                nonpositive_inward_samples=(g<=0).sum(axis=1))


def rings(meta, before, after, *, checkpoint=None):
    for name,frame in meta['frames'].items():
        old,new = [measure(x,frame,meta) for x in (before,after)]
        saved = old if checkpoint is None else measure(checkpoint, frame, meta)
        for key,values in saved.items():
            np.testing.assert_allclose(values,[r[key] for r in frame['rings']],rtol=1.e-10,
                                       atol=1.e-12 if key.endswith('_kms') else 1.e-26)
        for i,record in enumerate(frame['rings']):
            r = record['r_kpc']
            a,b = saved['inward_m_s2'][i],new['inward_m_s2'][i]
            row = dict(frame=name,proper_kpc=r,distinct_cells=record['distinct_cells'],
                       central_hits=record['centre_hits'],cell_kpc=record['max_cell_kpc'])
            for key in saved:
                row['saved_'+key] = saved[key][i]
                row['refreshed_'+key] = new[key][i]
                if checkpoint is not None:
                    row['before_refresh_'+key] = old[key][i]
            def speed(x):
                return np.sqrt(r*M_PER_KPC*x)*1.e-3 if x>0 else None
            row.update(delta_g_m_s2=b-a,delta_g_dex=np.log10(b/a) if a>0 and b>0 else None,
                       saved_vc_kms=speed(a),refreshed_vc_kms=speed(b),
                       delta_vphi_kms=new['vphi_kms'][i]-saved['vphi_kms'][i])
            states = [('saved',saved),('refreshed',new)]
            if checkpoint is not None:
                states.append(('before_refresh',old))
                row['delta_vphi_from_refresh_kms'] = new['vphi_kms'][i] - old['vphi_kms'][i]
            for label,fields in states:
                radial = fields['vr_rms_kms'][i]
                if 'hubble_kms_per_kpc' in frame:
                    mean, radial = proper_radial_moments(fields['vr_kms'][i], radial, frame['hubble_kms_per_kpc'] * r)
                    row[label+'_vr_mean_proper_kms'] = mean
                    row[label+'_vr_rms_proper_kms'] = radial
                row[label+'_streaming_dominates'] = bool(abs(fields['vphi_kms'][i]) >
                       max(radial,fields['sigma_phi_kms'][i]))
            yield row


def inventory(root,nranks):
    from check_qumond_cosmo_step import records
    import re
    reference = json.loads(Path(f'history{nranks}.json').read_text())
    assert reference['ranks']==nranks
    log = (root/'rank_0.log').read_text()
    if nranks!=8:
        np.testing.assert_array_equal(records(log,'RAR_LCDM_REPARTITION_V1',2),[[8,nranks]])
    np.testing.assert_array_equal(records(log, 'RAR_LCDM_RESTORED_DM_V1', 1), [[51043042]])
    text = re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*', 'RAR_GLOBAL_INVENTORY_V1',log)
    table = records(text,'RAR_GLOBAL_INVENTORY_V1after_cooling',33)
    assert table.shape==(1,33)
    old = np.asarray(reference['gas'][0])
    np.testing.assert_allclose(table[0],old,rtol=1.e-11,atol=1.e-20)
    mg = [[int(l),int(k),float(v)] for l,k,v in
          re.findall(r'==> Level=\s*(\d+) Step=\s*(\d+) Error=\s*(\S+)',log)]
    assert [l for l,_,_ in mg[:4]]==[9,10,11,12]
    assert all(0 < k <= 100 and 0 <= v < 1.e-4 for _,k,v in mg)
    return dict(same_33_printed_values=bool(np.array_equal(table[0],old)),
                changed_columns=np.flatnonzero(table[0]!=old).tolist(),
                max_abs_difference=float(np.max(np.abs(table[0]-old))),
                max_relative_difference=float(np.max(np.abs(table[0]-old)/np.maximum(np.abs(old),1.e-30))),
                post_step=table[0].tolist(),multigrid=mg)


def report(root,nranks=8,output='rings.csv'):
    meta = json.loads((root/'geometry.json').read_text())
    reference = np.load(root/'checkpoint_sample.npy',allow_pickle=False)
    before,after,dt,keys = collect(root,meta,nranks)
    check = verify(reference,before,after,dt)
    samples = {}
    for level,ix in meta['samples'].items():
        assert len(ix)==len(set(ix)) and np.all(keys[ix,0]==int(level))
        delta = after[ix,:3]-before[ix,:3]
        dv = (after[ix,4:7]-before[ix,4:7])/before[ix,3,None]
        samples[level] = dict(n=len(ix),cell_kpc=meta['box_kpc']/2**int(level),
            relative_force_l2=np.linalg.norm(delta)/np.linalg.norm(after[ix,:3]),
            rms_delta_g_m_s2=np.sqrt((delta**2).sum(axis=1).mean())*meta['force_si'],
            max_delta_velocity_kms=np.linalg.norm(dv,axis=1).max()*meta['vel_kms'])
    rows = list(rings(meta,before,after))
    with open(output,'x',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    result = dict(step=meta['step'],aexp=meta['a'],z=1/meta['a']-1,checks=check,
                  inventory=inventory(root,nranks),samples=samples,
                  frames={},scope='Pre-stellar gas in two fixed frames. No circular orbit assumed.')
    for name in meta['frames']:
        group = [row for row in rows if row['frame']==name]
        positive = [row for row in group if row['delta_g_dex'] is not None]
        resolved = [row for row in positive if row['proper_kpc']>=2*row['cell_kpc'] and row['central_hits']==0]
        result['frames'][name] = dict(
            positive_rings=len(positive), positive_above_two_cells=len(resolved),
            largest_abs_shift_dex=max((abs(row['delta_g_dex']) for row in resolved),default=None),
            max_abs_delta_vphi_kms=max(abs(row['delta_vphi_kms']) for row in group),
            max_abs_delta_vc_kms=max((abs(row['refreshed_vc_kms']-row['saved_vc_kms'])
                                          for row in resolved),default=None),
            dominant_streaming={p:sum(row[p+'_streaming_dominates'] for row in group)
                                for p in ('saved','refreshed')})
    return result


if __name__=='__main__':
    assert not sys.flags.optimize
    print(json.dumps(report(Path(sys.argv[1])),indent=2,allow_nan=False))
