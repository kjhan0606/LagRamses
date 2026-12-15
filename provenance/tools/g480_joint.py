"""Separate matched and independent baryonic choices in the two-bend plane."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from icpair import distance
from g480_shot import W, R, read, write
from ngc2403_cpu512_radial_holdout import empirical_rar

def hull(label,mode,a,b):
    d = distance(a,b)
    # Save an explicit convex mixture on both sides when the sets intersect.
    if d==0:
        mat = np.zeros((4,len(a)+len(b)))
        mat[:2] = np.column_stack([a.T,-b.T])
        mat[2,:len(a)] = 1
        mat[3,len(a):] = 1
        fit = linprog(np.zeros(mat.shape[1]),A_eq=mat,b_eq=[0,0,1,1],method='highs')
        assert fit.success
        np.testing.assert_allclose(mat@fit.x,[0,0,1,1],atol=1e-8)
        for k in np.flatnonzero(fit.x>0):
            j = k if k<len(a) else k-len(a)
            point = a[j] if k<len(a) else b[j]
            witness.append(dict(control=label,mode=mode,side='left' if k<len(a) else 'right',
                                index=j,weight=fit.x[k],x=point[0],y=point[1]))
    return d

def main(root,pm):
    gaps = read('provenance/results/g480_shot_1760415/noise.csv')
    fields = []
    options = ['harmonic_zero','harmonic_minus','harmonic_plus','mean_minus','mean_zero','mean_plus','fine','wide']
    for case in 'ABCD':
        for opt in options:
            name = 'ngc1744_centre_grids_1751504' if opt in ('fine','wide') else 'ngc1744_sky_1751511'
            with np.load(root/name/'products'/opt/case/'fields/fields.npz') as f:
                np.testing.assert_allclose(f['radius_kpc'][-6:],R)
                np.testing.assert_allclose(f['phi_rad'],np.arange(64)*np.pi/32)
                idx = (np.arange(-5,6)[None,:]+np.array([[0],[32]]))%64
                samples = {m:f['resolved_'+m][0,-6:,idx] for m in ('newton','nfw','qumond','local')}
                # Advanced indexing places the direction axes before the slice.
                assert samples['newton'].shape==(2,11,6)
                assert samples['newton'].min()>0
                samples['empirical'] = empirical_rar(samples['newton'])
                b = {m:1e13*W@(v[0]-v[1]).mean(0) for m,v in samples.items()}
            np.testing.assert_allclose(b['newton'],b['nfw'],atol=1e-9)
            expected = [1e13*float(v['gap_si']) for v in gaps if v['case']==case and
                        v['variant']==('base' if opt=='harmonic_zero' else opt) and float(v['epsilon_kpc'])==.125]
            np.testing.assert_allclose(b['qumond']-b['nfw'],expected,atol=1e-8)
            fields.append(dict(case=case,option=opt,**{m+str(r):v[j] for m,v in b.items() for j,r in enumerate((152,168))}))
    write(Path('signals.csv'),fields)
    bends = read(pm/'bends.csv')
    report = []
    for control in ('empirical','local','nfw','pm16','pm17','pm18'):
        add = np.zeros((1,2))
        subset = fields
        model = control
        if control.startswith('pm'):
            subset = fields[:24]
            model = 'nfw'
            add = 1e13*np.array([[float(v['b152']),float(v['b168'])] for v in bends
                                if v['level']==control[-2:] and v['box']=='base'])
            assert add.shape==(12,2)
        def points(m):
            return np.array([[v[m+'152'],v[m+'168']] for v in subset])
        q = points('qumond')
        y = points(model)[:,None,:]+add[None,:,:]
        gap = (q[:,None,:]-y).reshape(-1,2)
        paired = hull(control,'paired',gap,np.zeros((1,2)))
        independent = hull(control,'free',q,y.reshape(-1,2))
        assert independent<=paired+1e-7
        row = dict(control=control,matched_distance=paired,free_distance=independent,
                   min_pair_norm=np.linalg.norm(gap,axis=1).min(),min152=gap[:,0].min(),
                   max152=gap[:,0].max(),min168=gap[:,1].min(),max168=gap[:,1].max())
        report.append(row)
        print(control,*(round(float(x),5) for x in list(row.values())[1:]))
    write(Path('distances.csv'),report)
    if witness:
        write(Path('mixtures.csv'),witness)

if __name__=='__main__':
    witness = []
    main(*map(Path,sys.argv[1:]))
