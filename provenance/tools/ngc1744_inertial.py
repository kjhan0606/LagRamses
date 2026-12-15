"""NGC 1744 with preassigned halo contrasts, endpoint angles and rotation rates."""
from multiprocessing import get_context
from pathlib import Path
import json
import sys
import numpy as np
from ngc1744_pattern import observation, check_grid, GRIDS, gas_pair, forces, dm_v2, K, S, R
from ngc1744_histories import save
from ngc1744_oval import matrix, CAP
from rar_annulus import evolve, MYR

W = 10.
T = 60.
CASES = 'ABCD'
ANGLES = np.arange(8)*22.5
CONTRASTS = (.1,.2,.3)


def angular(kernel,n,angle,omega):
    # phi is measured in the disc frame. Match orientations at T.
    phase = 2*(2*np.pi*np.arange(n)/n-np.deg2rad(angle))
    base = kernel[...,None]*np.exp(1j*phase)
    def field(time):
        arg = 2*(W-omega)*(time-T*MYR)
        return base.real*np.cos(arg)-base.imag*np.sin(arg)
    for t in (0.,T/2,T):
        inertial = phase+2*W*(t-T)*MYR
        target = (kernel[...,None]*np.exp(1j*(inertial-2*omega*(t-T)*MYR))).real
        np.testing.assert_allclose(field(t*MYR),target,rtol=1.e-11,atol=1.e-10)
    return field


def worker(job,only=None,*,samples=None):
    base,beam,c,angle,steps = job
    root = base/'ngc1744_centre_grids_1751504/products/fine'/c
    tracer = base/'ngc1744_disc_1751472/measured/r00_t00.npz'
    report = json.loads((root/'fields/report.json').read_text())
    gas_pair(root/'source/sources.json',tracer,report)
    a,n = np.arange(64.,257.,2),128
    with np.load(root/'fields/planes.npz') as z:
        mono,force = forces(z['resolved_newton'],report,a)
    v2 = dm_v2(a*K,report['m200_msun'],report['r200_kpc'],report['c200'])
    kernel = matrix(report,4).sum(-1)
    assert np.linalg.norm(kernel-matrix(report,2).sum(-1)) < .001*np.linalg.norm(kernel)
    assert max(CONTRASTS)<=CAP and CAP*(64.5/64.)**3<1
    f,view,observed = observation(tracer,beam,a,n)
    results,checks = [],[]
    params = [(contrast,omega) for contrast in CONTRASTS for omega in (0.,W)]
    if angle==0:
        params.append((0.,W))
    if only is not None:
        assert only in params
        params = [only]
    if samples is not None:
        assert only is None and len(samples)==len(set(samples))>0
        assert all(0<amplitude<=CAP and 0<=rate<=W for amplitude,rate in samples)
        params = samples
    for contrast,omega in params:
        extra = angular(contrast*kernel,n,angle,omega)
        meta = dict(case=c,angle=angle,contrast=contrast,omega=omega,resolution=steps)
        densities = []
        def project(u,v):
            return view(u,v,densities.pop())
        for value,check in evolve(a,n,mono,force,v2,f,1.,6,True,min_steps=steps,
                                  projector=project,KPC=K,SINE=S,RINGS=R,density_observer=densities.append,
                                  pattern=W,damping=.5,extra_force=extra):
            checks.append(dict(**meta,**check))
        assert not densities and check['myr']==T
        fixed,live,m = value
        assert live[:,0].min()>0 and np.isfinite(live).all()
        for i,r in enumerate(R):
            results.append(dict(**meta,r=r,live1=live[i,0],live3c=live[i,1],live3s=live[i,2],
                                model_c=m[i].real,model_s=m[i].imag,
                                error2=abs(m[i]-observed[i])**2))
    return results,checks


def main(base,beam,out):
    out.mkdir()
    check_grid(base/'ngc1744_centre_grids_1751504/products/fine',GRIDS[1],
               check_grid(base/'ngc1744_centres_1751479/products',GRIDS[0]))
    tasks = [(base,beam,c,angle,s) for c in CASES for s in (48,96) for angle in ANGLES]
    with get_context('spawn').Pool(8) as pool:
        batches = pool.map(worker,tasks,chunksize=1)
    for index,name in enumerate(('rings','checks')):
        rows = [row for batch in batches for row in batch[index]]
        assert len(rows)==4*2*49*6
        save(out/(name+'.csv'),rows)
    print('Completed independent halo integrations',len(tasks)*6+8)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
