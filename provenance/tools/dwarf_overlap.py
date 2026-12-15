"""Cross-resolution HOP membership from nested Lagrangian cells, independent of mass ranking."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from lcdm_z0_candidate_lagrangian_trace import tag_catalog
from rar_dwarf_ids import decode
from rar_dwarf_rank import read, write


def load(root,n):
    ids = np.load(root/'converted/id_by_row.npy',mmap_mode='r')
    assert ids.shape==(n**3,) and ids.dtype.kind in 'iu'
    assert ids.min()==1 and ids.max()==n**3 and np.all(np.bincount(ids)[1:]==1)
    tags,counts,ng = tag_catalog(root/'groups.tag',n**3)
    assert ng==len(counts)
    meta = json.loads((root/'products/summary.json').read_text())
    assert meta['particle_count']==n**3 and abs(meta['aexp']-1)<1.e-8
    if n==512:
        assert meta['id_source_sha256']=='d20c57735d36ddffd592c9de73692327046e21dfb9588b44d5773b84c5d8cba2'
    targets = sorted({int(r['group_id']) for r in read(root/'products/shortlist.csv')})
    profiles = {int(r['group_id']):r for r in read(root/'products/candidate_m200c.csv')}
    assert all(counts[g]>=500 and profiles[g]['n200c_500_particle_flag']=='True' for g in targets)
    return ids,tags,counts,targets,profiles


def coarse_labels(ids,tags,mapping):
    cells = np.load(mapping,mmap_mode='r')
    assert cells.shape==(256**3,3) and cells.dtype==np.uint8
    x,y,z = cells.astype(np.int32).T
    key = x+256*(y+256*z)
    assert np.all(np.bincount(key,minlength=256**3)==1)
    result = np.empty(len(ids),np.int32)
    result[key[ids-1]] = tags
    return result


def parent_keys(ids):
    x,y,z = decode(ids,512)
    return x//2+256*(y//2+256*(z//2))


def overlap(labels,ids,tags,left,right):
    # The last row and last column keep unassigned matter for closure.
    count = np.zeros(len(labels),np.int32)
    shape = (len(left)+1,len(right)+1)
    joint = None
    for lo in range(0,len(ids),2**21):
        sl = slice(lo,lo+2**21)
        key = parent_keys(ids[sl])
        np.add.at(count,key,1)
        a,b = labels[key],tags[sl]
        block = coo_matrix((np.ones(len(a),np.int64),
                            (np.where(a<0,len(left),a),np.where(b<0,len(right),b))),
                           shape=shape).tocsr()
        joint = block if joint is None else joint+block
    assert np.all(count==8) and joint.sum()==512**3
    np.testing.assert_array_equal(np.asarray(joint.sum(1)).ravel()[:-1],left*8)
    np.testing.assert_array_equal(np.asarray(joint.sum(0)).ravel()[:-1],right)
    return joint


def order(matrix,g):
    row = matrix.getrow(g)
    pairs = [(int(n),int(j)) for j,n in zip(row.indices,row.data) if j<matrix.shape[1]-1]
    return sorted(pairs,key=lambda t:(-t[0],t[1]))


def matches(matrix,source,target,source_profiles,target_profiles,coarse_floor=0.):
    reverse = matrix.T.tocsr()
    for g in source:
        total = int(matrix.getrow(g).sum())
        ranked = order(matrix,g)
        n,h = ranked[0] if ranked else (0,None)
        second = ranked[1][0] if len(ranked)>1 else 0
        back = order(reverse,h) if h is not None else []
        other = int(reverse.getrow(h).sum()) if back else 0
        tie = bool(ranked and second==n)
        mutual = bool(back and back[0][1]==g and not tie and
                      (len(back)==1 or back[0][0]>back[1][0]))
        m = float(source_profiles[g]['m200c_msun'])
        partner = target_profiles.get(h,{})
        measured = partner.get('status')=='measured_but_provisional'
        both = bool(n*2>total and n*2>other)
        eligible = partner.get('n200c_500_particle_flag')=='True'
        if m<coarse_floor:
            status = 'below_coarse_mass_floor'
        elif h is None:
            status = 'unassigned'
        elif not measured:
            status = 'unmeasured_partner'
        elif not eligible:
            status = 'underresolved_partner'
        elif not mutual or not both:
            status = 'ambiguous_membership'
        else:
            status = 'check_both_centers'
        yield dict(group_id=g,match=h,shared=n,total=total,other_total=other,
                   status=status,material_link=mutual and both,
                   other_unassigned=int(reverse[h,-1])/other if other else None,
                   other_runner_up=(back[1][0] if len(back)>1 else 0)/other if other else None,
                   other_distinct=len(back),
                   recovered=n/total,purity=n/other if other else None,
                   runner_up=second/total,unassigned=int(matrix[g,-1])/total,
                   distinct=len(ranked),tied=tie,mutual=mutual,
                   both_majorities=both,
                   also_ranked=h in target,partner_measured=measured,
                   partner_eligible=eligible,
                   m200c=m,partner_over_source=float(partner['m200c_msun'])/m if measured else None)


def regression(labels,counts,targets,profiles,out):
    # Build a null reference independently using xyz slicing on a z,y,x array.
    # Permute all child rows, relabel groups in reverse order and keep field tags.
    cube = labels.reshape(256,256,256)
    fine = np.empty((512,512,512),np.int32)
    for i,j,k in np.ndindex(2,2,2):
        fine[i::2,j::2,k::2] = np.where(cube<0,-1,len(counts)-1-cube)
    ids = np.arange(512**3,0,-1,dtype=np.int32)
    joint = overlap(labels,ids,fine.ravel()[::-1],counts,8*counts[::-1])
    assert joint.nnz==int(np.count_nonzero(counts))+1
    lookup = {len(counts)-1-g:p for g,p in profiles.items()}
    recovered = list(matches(joint,targets,set(lookup),profiles,lookup))
    assert len(recovered)==12
    for row in recovered:
        assert row['mutual'] and row['both_majorities'] and row['recovered']==row['purity']==1.
        assert row['match']==len(counts)-1-row['group_id'] and row['partner_over_source']==1.
    assert all(r['status']=='check_both_centers' for r in recovered)
    write(out/'synthetic_identity.csv',recovered)
    # Fixed split, merger, unassigned and tie cases.
    test = coo_matrix(np.array([[6,2,0,0],[7,0,0,1],[0,4,4,0],[0,0,0,8]])).tocsr()
    refs = {i:dict(m200c_msun='1') for i in range(3)}
    a,b,c = matches(test,range(3),set(),refs,{})
    assert not a['mutual'] and a['runner_up']==.25 and a['purity']==6/13
    assert b['mutual'] and b['both_majorities'] and b['unassigned']==.125
    assert c['tied'] and not c['mutual'] and not c['both_majorities']
    assert b['other_runner_up']==6/13 and b['status']=='unmeasured_partner'
    hidden = list(matches(test,range(3),set(),refs,{},2.))
    assert all(r['status']=='below_coarse_mass_floor' for r in hidden)
    # Registration sensitivity of real L8 HOP patches, without inferring evolution.
    shift_rows = []
    for axis,name in enumerate(('z','y','x')):
        moved = np.roll(cube,1,axis=axis).ravel()
        for g in targets:
            cells = labels==g
            shift_rows.append(dict(group_id=g,axis=name,retained=float(np.mean(moved[cells]==g))))
    write(out/'registration.csv',shift_rows)
    for name in 'xyz':
        values = [r['retained'] for r in shift_rows if r['axis']==name]
        print(name,'retained after one L8 cell shift (min, median, max)',min(values),np.median(values),max(values))
    print('Verified all synthetic octets, group totals, split, merge, tie and unassigned cases')


def main(old,new,mapping,out):
    ids,tags,counts,targets,profiles = load(old,256)
    labels = coarse_labels(ids,tags,mapping)
    if old==new:
        regression(labels,counts,targets,profiles,out)
        return
    ids2,tags2,counts2,targets2,profiles2 = load(new,512)
    coarse_mass = json.loads((old/'products/summary.json').read_text())['particle_mass_msun']
    fine_mass = json.loads((new/'products/summary.json').read_text())['particle_mass_msun']
    np.testing.assert_allclose(coarse_mass,8*fine_mass,rtol=1e-8)
    print('500-particle coarse mass floor',500*coarse_mass)
    joint = overlap(labels,ids2,tags2,counts,counts2)
    for direction,mat,src,dst,p1,p2 in (
            ('coarse',joint,targets,targets2,profiles,profiles2),
            ('fine',joint.T.tocsr(),targets2,targets,profiles2,profiles)):
        result = list(matches(mat,src,set(dst),p1,p2,500*coarse_mass))
        if result:
            write(out/(direction+'.csv'),result)
        print(direction,'unique ranked, mutual largest, both majorities, also ranked',
              len(result),*(sum(r[k] for r in result) for k in ('mutual','both_majorities','also_ranked')))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
