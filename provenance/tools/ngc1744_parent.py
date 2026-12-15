"""Photometric parent selection and actual radial particle counts for NGC 1744."""
import csv
import json
import sys
from pathlib import Path
import h5py
import numpy as np
from scipy.spatial import cKDTree
from lcdm_z0_candidate_lagrangian_trace import convert_200c_profile
from ngc2403_external_halo import halo_parameters
from ngc1744_histories import read,save


def rank(budget,so):
    meta = json.loads((so/'summary.json').read_text())
    h0 = meta['parent_h0_km_s_mpc']
    m = meta['particle_mass_msun']
    pool = {int(v['group_id']):float(v['m200c_msun']) for v in read(so/'candidate_m200c.csv')
            if v['status']=='measured_but_provisional' and v['n200c_500_particle_flag'].lower()=='true'}
    assert len(pool)==830
    rows,anchors = [],[]
    ids = set(pool)
    for row in read(budget):
        masses = []
        for ds in (-.15,0.,.15):
            for dc in (-.11,0.,.11):
                pars = halo_parameters(float(row['stars']),ds,dc)
                M,r = convert_200c_profile(*pars,h0)
                if ds==dc==0:
                    np.testing.assert_allclose(pars,[float(row[k]) for k in ('m200','r200','c200')],rtol=1e-8)
                    anchors.append(M)
                masses.append(M)
                rows.append(dict(case=row['case'],ds=ds,dc=dc,m200=M,r200_kpc=r,
                                 n256=M/m,n512=M/m*8,n12=M/m*4096,n13=M/m*32768))
        ids &= {i for i in pool if min(masses)<=pool[i]<=max(masses)}
    assert len(anchors)==4 and len(ids)>=12
    target = (min(anchors)*max(anchors))**.5
    top = sorted(ids,key=lambda i:(abs(np.log10(pool[i]/target)),i))[:12]
    save(Path('mass.csv'),rows)
    save(Path('rank.csv'),[dict(galaxy='NGC1744',rank=j+1,group_id=i,parent_mass=pool[i],
         min_nominal_target_msun=min(anchors),max_nominal_target_msun=max(anchors)) for j,i in enumerate(top)])
    print('nominal',anchors,'common',len(ids),'target',target,'n12',target/m*4096)


def count(snap):
    groups = json.loads(Path('center_sensitivity.json').read_text())['candidates']
    selected = {int(v['group_id']):v for v in read(Path('shortlist.csv'))}
    assert len(groups)==len(selected)==12
    with h5py.File(snap) as h:
        attrs = h['header'].attrs
        length = np.asarray(attrs['boxlen_ini']).item()*1e5/np.asarray(attrs['h0']).item()
        assert abs(length-25000/.6736)<.01 and abs(np.asarray(attrs['aexp']).item()-1)<1e-8
        xyz = np.column_stack([h['particles'][f'x_{j}'][:] for j in (1,2,3)]).astype(float)
    tree = cKDTree(xyz,boxsize=1.)
    scale = 9300*np.deg2rad(1/3600)
    edges = np.arange(112,209,16)*scale
    rows = []
    for g in groups:
        gid = g['group_id']
        row = selected[gid]
        assert len(g['centers'])==5
        for c in g['centers']:
            x = np.array(c['center_box'])
            dx = xyz[tree.query_ball_point(x,edges[-1]/length)]-x
            rad = np.linalg.norm(dx-np.rint(dx),axis=1)*length
            bins = np.histogram(rad,edges)[0]
            rows.append(dict(group=gid,center=c['center_method'],passed=row['passes_screen'],
                             offset_kpc=c['offset_from_HOP_center_box']*length,
                             n_inner=int((rad<edges[0]).sum()),n_shell=int(bins.sum()),
                             **{f'n{120+16*i}':v for i,v in enumerate(bins)}))
        group = rows[-5:]
        print(gid,row['passes_screen'],row['point_file'],round(float(row['n200c_equivalent'])),
              round(max(v['offset_kpc'] for v in group),2),min(v['n_shell'] for v in group),
              max(v['n_shell'] for v in group))
    save(Path('counts.csv'),rows)


if __name__=='__main__':
    if sys.argv[1]=='rank':
        rank(*map(Path,sys.argv[2:]))
    else:
        count(Path(sys.argv[2]))
