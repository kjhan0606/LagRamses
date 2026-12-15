"""One phase-space trace per distinct group, with an index for every photometric rank."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

from lcdm_z0_candidate_lagrangian_trace import tag_catalog, periodic_extent, shared_anchor_reference
from lcdm_z0_center_sensitivity import periodic_delta, m200c_at_center, CENTROID_NEIGHBORS, K_DENSITY
from rar_dwarf_ids import decode
from rar_dwarf_rank import read, write


def unique_groups(entries):
    result = {}
    for entry in entries:
        g = int(entry['group_id'])
        ranks = result.setdefault(g, {})
        if entry['galaxy'] in ranks:
            raise ValueError('Repeated group within one photometric list')
        ranks[entry['galaxy']] = int(entry['rank'])
    return result


def decode512(ids):
    coords = np.column_stack(decode(ids,512))
    x,y,z = coords.T
    np.testing.assert_array_equal(1+x+512*(y+512*z),ids)
    return coords.astype(np.uint16)


def centers(xyz, center):
    tree = cKDTree(xyz,boxsize=1.)
    distance = tree.query(xyz,k=K_DENSITY)[0][:,-1]
    peak = xyz[distance.argmin()]
    yield center
    yield peak
    for k in CENTROID_NEIGHBORS:
        near = xyz[tree.query(peak,k=k)[1]]
        yield (peak + periodic_delta(near,peak).mean(axis=0))%1


def profiles(tree, members, center, box, mass, critical, radius):
    for i,c in enumerate(centers(members,center)):
        rows = tree.query_ball_point(c,1./box+1.e-12)
        try:
            profile = m200c_at_center(tree.data[rows],c,box,mass,critical)
        except ValueError as exc:
            if i==0 or str(exc) not in ('no 200c crossing within query radius',
                                        'too few particles inside M200c query radius'):
                raise
            profile = dict(m200c_msun=None,r200c_mpc=None,n200c_equiv=None,crossing_bracketed=False)
        yield dict(method=('hop','peak','centroid64','centroid128','centroid256')[i],
                   center_box=c.tolist(),offset_r200=np.linalg.norm(periodic_delta(c,center))*box/radius,
                   **profile)


def sphere(tree,ids,center,radius):
    rows = np.asarray(tree.query_ball_point(center,radius+1.e-12),dtype=int)
    d = periodic_delta(tree.data[rows],center)
    return ids[rows[np.einsum('ij,ij->i',d,d)<=radius**2]]


def footprint(cells,n):
    # Minimum axis span includes the entire end cells, not just centres.
    widths = [round(n*periodic_extent((a+.5)/n)[1])+1 for a in cells.T]
    longest = max(widths)
    # A single doubled binary64 convolution cube, before MUSIC padding.
    return dict(zip(('nx','ny','nz'),widths),**{
        f'noise_floor_L{level}_GiB':8*(2*longest*(2**level//n))**3/2**30
        for level in (12,13)})


def screen(n,snapshot,cat,meta,so,unique):
    """Use identical centres and neighbours for ranked and unranked groups."""
    if not unique:
        return
    assert meta['particle_count']==n**3 and Path(meta['snapshot'])==snapshot
    ids = np.load(cat/'converted/id_by_row.npy',mmap_mode='r')
    assert ids.shape==(n**3,) and ids.min()==1 and ids.max()==n**3
    assert np.all(np.bincount(ids)[1:]==1)
    with h5py.File(snapshot) as f:
        h = f['header'].attrs
        assert abs(float(np.asarray(h['aexp']).item())-1.)<1.e-8
        p = f['particles']
        assert np.array_equal(p['identity'][:],ids) and np.all(p['mass'][:]==1./n**3)
        xyz = np.empty((n**3,3),dtype=np.float64)
        for i in range(3):
            xyz[:,i] = p[f'x_{i+1}'][:]
    tree = cKDTree(xyz,boxsize=1.)
    tags,counts,ng = tag_catalog(cat/'groups.tag',n**3)
    take = np.zeros(ng+1,dtype=bool)
    take[list(unique)] = True
    # Unassigned particles have tag -1, which indexes the final False slot.
    selected = np.flatnonzero(take[tags])
    labels = tags[selected]
    del tags
    hops = read(cat/'catalog.csv')
    gid = np.array([int(r['group_id']) for r in hops])
    hm = np.array([float(r['hop_mass_msun']) for r in hops])
    size = np.array([int(r['particle_count']) for r in hops])
    pos = np.array([[float(r[k+'_box']) for k in 'xyz'] for r in hops])
    box = meta['box_mpc_h']/meta['h']
    for g,rank in unique.items():
        j, = np.flatnonzero(gid==g)
        center = pos[j]
        ref = so[g]
        r0 = float(ref['r200c_mpc'])
        m0 = float(ref['m200c_msun'])
        members = selected[labels==g]
        assert len(members)==counts[g]==size[j] and size[j]>=500
        alt = list(profiles(tree,xyz[members],center,box,meta['particle_mass_msun'],
                            meta['rho_crit_msun_mpc3'],r0))
        assert len(alt)==5 and alt[0]['crossing_bracketed']
        assert abs(alt[0]['m200c_msun']/m0-1.)<1.e-6
        ok = all(a['crossing_bracketed'] for a in alt)
        offset = max(a['offset_r200'] for a in alt)
        change = max(abs(a['m200c_msun']/m0-1.) for a in alt if a['m200c_msun'] is not None)
        nearby = np.flatnonzero((gid!=g)&(hm>=.5*hm[j])&(size>=500))
        sep = None
        if len(nearby):
            sep = np.linalg.norm(periodic_delta(pos[nearby],center),axis=1).min()*box/r0
        passed = bool(ok and offset<=.1 and change<=.05 and sep is not None and sep>3)
        record = dict(group_id=g,lists=len(rank),m200c=m0,bracketed=ok,
                      max_offset=offset,max_change=change,neighbor_r200=sep,passes=passed,
                      all_above_500=ok and min(a['n200c_equiv'] for a in alt)>=500,
                      n12=m0/meta['particle_mass_msun']*(4096//n)**3,
                      n13=m0/meta['particle_mass_msun']*(8192//n)**3)
        yield record,alt,tree,ids,members


def run(n,snapshot,cat,mapping,out):
    meta = json.loads((cat/'products/summary.json').read_text())
    assert meta['particle_count']==n**3 and n in (256,512)
    ranked = cat/'products/shortlist.csv'
    rows = read(ranked)
    unique = unique_groups(rows)
    if not rows:
        raise ValueError('No ranked candidates. Inspect individual mass intervals.')
    for scenario in sorted(set(e['galaxy'] for e in rows)):
        _,order = shared_anchor_reference(ranked,scenario,meta['parent_h0_km_s_mpc'])
        assert [unique[g][scenario] for g in order]==list(range(1,len(order)+1))
    so = {int(r['group_id']):r for r in read(cat/'products/candidate_m200c.csv')}
    for e in rows:
        rec = so[int(e['group_id'])]
        assert rec['n200c_500_particle_flag']=='True' and e['parent_m200c_msun']==rec['m200c_msun']
    if n==512:
        assert meta['id_source_sha256']=='d20c57735d36ddffd592c9de73692327046e21dfb9588b44d5773b84c5d8cba2'
        assert 'init_part: idp set from genetIC ic_particle_ids' in (snapshot.parents[1]/'run.log').read_text()
        lattice = None
    else:
        lattice = np.load(mapping,mmap_mode='r')
        assert lattice.shape==(n**3,3) and lattice.dtype==np.uint8
    summary, archive, detail = {}, {}, []
    for record,alt,tree,ids,members in screen(n,snapshot,cat,meta,so,unique):
        g = record['group_id']
        detail.append(dict(group_id=g,ranks=unique[g],centers=alt))
        ok = record['bracketed']
        box = meta['box_mpc_h']/meta['h']
        selected_ids = ids[members]
        for multiple in (2,3,4):
            if multiple==4 and not ok:
                break
            subset = alt if multiple==4 else alt[:1]
            trace = np.unique(np.concatenate([ids[members]]+[
                sphere(tree,ids,a['center_box'],multiple*a['r200c_mpc']/box) for a in subset]))
            assert np.isin(selected_ids,trace).all()
            selected_ids = trace
            cells = decode512(trace) if n==512 else lattice[trace-1]
            assert len(np.unique(cells,axis=0))==len(trace)
            prefix = f'g{g}_r{multiple}'
            archive[prefix+'_ids'] = trace
            archive[prefix+'_cell_xyz'] = cells
            record[f'count_r{multiple}'] = len(trace)
            if multiple==4:
                record.update(footprint(cells,n))
        summary[g] = record
    if n==256:
        replay(summary,detail,archive)
    fields = list(dict.fromkeys(k for item in summary.values() for k in item))
    write(out/'groups.csv',list(summary.values()),fields)
    write(out/'ranks.csv',[dict(e,passes=summary[int(e['group_id'])]['passes']) for e in rows])
    (out/'centers.json').write_text(json.dumps(detail,indent=2,allow_nan=False)+'\n')
    np.savez_compressed(out/'traces.npz',**archive)
    print('list rows, distinct groups, passed',len(rows),len(unique),sum(r['passes'] for r in summary.values()))


def replay(summary,detail,archive):
    root = Path(__file__).resolve().parents[1]/'results'
    old = root/'ddo47_trace_1756700/products'
    with np.load(old/'candidate_traces.npz') as original:
        assert len(original.files)==48
        for key in original.files:
            np.testing.assert_array_equal(archive[key],original[key])
    for item in json.loads((old/'center_sensitivity.json').read_text())['candidates']:
        current, = [d for d in detail if d['group_id']==item['group_id']]
        for new,ref in zip(current['centers'],item['centers'],strict=True):
            for k in ('center_box','m200c_msun','r200c_mpc','n200c_equiv','crossing_bracketed'):
                np.testing.assert_array_equal(new[k],ref[k])
    for ref in read(old/'shortlist.csv'):
        now = summary[int(ref['group_id'])]
        assert str(now['passes'])==ref['passes_screen']
        np.testing.assert_allclose(now['neighbor_r200'],float(ref['neighbor_distance_r200c']),rtol=1e-12)
    pts = np.loadtxt(root/'ddo47_buffer_1756732/products/points_4.txt')
    np.testing.assert_array_equal(archive['g1059_r4_cell_xyz'],np.floor(pts*256))
    # Synthetic full octets exercise the explicit ID branch and periodic extremes.
    coarse = np.vstack([archive['g1059_r4_cell_xyz'],[0,0,0],[255,255,255]])
    fine = (coarse[:,None]*2+np.indices((2,2,2)).reshape(3,-1).T).reshape(-1,3)
    x,y,z = fine.T
    np.testing.assert_array_equal(decode512(1+x+512*(y+512*z)),fine)
    fake = [dict(group_id=g,galaxy=t,rank=i) for t in ['one','two'] for i,g in enumerate(summary,1)]
    assert len(unique_groups(fake))==12 and all(len(v)==2 for v in unique_groups(fake).values())
    print('Reproduced 48 particle and cell arrays, 60 centres and Group 1059 four-radius union')
    print('Synthetic checks passed for duplicate scenarios and 512-grid decoding')


if __name__=='__main__':
    run(int(sys.argv[1]),*map(Path,sys.argv[2:]))
