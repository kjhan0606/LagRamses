"""Retain the single retrospective 0.05 dex pair without reselection."""
from itertools import product

import numpy as np

from ngc2403_external_halo import dm_v2
from ngc2403_cpu512_radial_holdout import M_PER_KPC
from ngc2403_gap_scan import intervals
from rar_zoom_equal_gbar import design

PAIR = dict(inner_kpc=[1.06,1.47,1.87],outer_kpc=[1.97,2.37,2.78])


def evaluate(r,b,q,dark):
    """All arrays are accelerations in SI, one coherent row per setting."""
    r,b,q,dark = [np.asarray(v,float) for v in (r,b,q,dark)]
    if (r.ndim!=1 or len(r)<18 or np.any(np.diff(r)<=0) or b.ndim!=2
            or not len(b) or b.shape[1]!=len(r) or b.shape!=q.shape
            or dark.shape!=(9,len(r)) or any(not np.all(np.isfinite(v)&(v>0))
                                              for v in (r,b,q,dark))):
        raise ValueError("Invalid force grid")
    idx = [0,4,8,9,13,17]
    np.testing.assert_array_equal(r[idx],PAIR["inner_kpc"]+PAIR["outer_kpc"])
    w = design(r,[PAIR],balance=True)[0]
    offset = np.log10(b[:,13]/b[:,4])
    speed = np.sqrt(b[:,idx]*r[idx]*M_PER_KPC)/1000
    eligible = (speed>=10).all(axis=1)
    qb = np.log10(q)@w
    nb = np.log10(b[:,None,:]+dark[None,:,:])@w
    return dict(**PAIR,weights=w[idx].tolist(),offset_dex=offset.tolist(),
                minimum_speed_km_s=speed.min(axis=1).tolist(),
                passes_all={str(t):bool(np.all(eligible & (abs(offset)<=t+1.e-14)))
                            for t in (.03,.05)},
                baryon_dex=(np.log10(b)@w).tolist(),qumond_dex=qb.tolist(),
                nfw_dex=nb.tolist(),gap=intervals(qb,nb))


def mesh_response(grids,b,q,dark,w):
    """Hold each physical halo fixed across the two box and mesh steps."""
    keys = [(row["box_kpc"],row["cell_kpc"]) for row in grids]
    expected = {(64,.125),(128,.125),(256,.125),(64,.0625),(128,.0625)}
    if len(keys)!=5 or set(keys)!=expected:
        raise ValueError("Incomplete frozen-pair mesh design")
    idx = np.flatnonzero(w)
    # Subtract logarithms ring by ring before combining the grids.
    lq = np.log10(q[:,idx])
    ln = np.log10(b[:,None,idx]+dark[None,:,idx])
    def contrast(terms):
        weights = np.zeros(len(keys))
        for key,c in terms:
            weights[keys.index(key)] = c
        dq = weights@lq
        dn = np.einsum("g,ghi->hi",weights,ln)
        contributions = (dq-dn)*w[idx]
        return dict(qumond_dex=float(dq@w[idx]),nfw_dex=(dn@w[idx]).tolist(),
                    gap_dex=contributions.sum(axis=1).tolist(),
                    gap_ring_terms_dex=contributions.tolist())
    a,c,e,d,f = (64,.125),(128,.125),(256,.125),(64,.0625),(128,.0625)
    return dict(mesh_64=contrast([(d,1),(a,-1)]),mesh_128=contrast([(f,1),(c,-1)]),
                box_coarse=contrast([(c,1),(a,-1)]),box_fine=contrast([(f,1),(d,-1)]),
                box_coarse_outer=contrast([(e,1),(c,-1)]),
                interaction=contrast([(f,1),(c,-1),(d,-1),(a,1)]))


def frozen_bends(root,r,grids,*,compare_mesh=False):
    table = np.genfromtxt(root/'ngc2403_external_halo_1324385/halo.csv',delimiter=',',names=True)
    table = table[table['distance_mpc']==3.16]
    table.sort(order=['stellar_offset_dex','c_offset_dex'])
    offsets = list(product((-.15,0,.15),(-.11,0,.11)))
    if list(zip(table['stellar_offset_dex'],table['c_offset_dex']))!=offsets:
        raise ValueError("Incomplete photometric halo scenarios")
    dark = np.stack([dm_v2(r,t['dmo_m200c_msun'],t['r200c_kpc'],t['concentration'])
                     for t in table])*1.e6/(r*M_PER_KPC)
    for row in grids:
        np.testing.assert_array_equal(row['spherical_radii_kpc'],r)
    b,q = [np.array([row[k+'_midplane_m_s2'] for row in grids]) for k in ('newtonian','qumond')]
    result = evaluate(r,b,q,dark)
    if not compare_mesh:
        return dict(halo_offsets_dex=offsets,**result)
    w = design(r,[PAIR],balance=True)[0]
    return dict(halo_offsets_dex=offsets,mesh_response=mesh_response(grids,b,q,dark,w),**result)
