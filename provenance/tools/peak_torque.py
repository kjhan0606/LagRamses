"""Specific gas torque in periodic discrete heat kernels on a uniform mesh."""
from pathlib import Path
import runpy
import json
import numpy as np
from g434_matched_density import snapshot_density
from peak_torque_kernel import torque,validate

validate()
state=runpy.run_path(str(Path(__file__).with_name('peak_fixed_source.py')))
sites=state['sites']
coords=np.vstack(list(sites.values()))
units=state['unit']*float(next(line.split('=')[1] for line in Path('l.info').read_text().splitlines()
                              if line.strip().startswith('unit_l ')))/100/256/1e6
out={}
fine=Path('mode.txt').read_text().strip()=='qfine'
if fine:
    # In the crossed solve the LCDM gas stays fixed. The Q snapshot clock
    # nevertheless changes the floating point value of a0 in code units.
    base=json.loads(Path("original_q.json").read_text())
    cur=state['ref']
    np.testing.assert_allclose(cur['aexp'],base['aexp'],rtol=1e-10,atol=0)
    np.testing.assert_allclose(cur['a0_code'],base['a0_code'],rtol=1e-10,atol=0)
    gas,meta=snapshot_density(Path('data.h5'))
    rhs=(gas-gas.mean())*(1.5*meta['omega_m']*meta['aexp']*meta['gas_mass_code'])
    check,ql_base,_,_=state['forces'](rhs,base['a0_code'])
    np.testing.assert_allclose(check,state['lb'],atol=1.e-18,rtol=1.e-10)
    del gas,rhs,check
    out['a0_code']=[base['a0_code'],cur['a0_code']]
for s in (1,2):
    fields={}
    for model,file in [('q','q.h5'),('l','data.h5')]:
        rho,_=snapshot_density(Path(file))
        rho+=1.  # snapshot_density returns the contrast.
        assert rho.min()>0 and abs(rho.mean()-1)<1e-12
        for key in (model,model+'b','ql' if model=='l' else 'lq'):
            fields[key]=torque(rho,state[key],s,coords)*units
        if fine and model=='l':
            matched=torque(rho,ql_base,s,coords)*units
        del rho
    assert all(np.isfinite(v).all() for v in fields.values())
    np.savez(f'torque_{s}.npz',coords=coords,**fields)
    if fine:
        old=np.load(f'original/torque_{s}.npz',allow_pickle=False)
        np.testing.assert_array_equal(coords,old['coords'])
        np.testing.assert_allclose(matched,old['ql'],rtol=1e-10,atol=1e-12)
        change=fields['ql']-matched
        out[f'a0_control_{s}']=dict(
            max_abs=float(np.max(abs(change))),
            relative_norm=np.linalg.norm(change)/np.linalg.norm(matched),
            original_mismatches=int(np.count_nonzero(~np.isclose(fields['ql'],old['ql'],rtol=1e-10,atol=1e-12))))
        assert out[f'a0_control_{s}']['relative_norm']<1.e-10
        for key in ('l','lb'):
            np.testing.assert_allclose(fields[key],old[key],rtol=1e-10,atol=1e-12)
    start=0
    for sample,xyz in sites.items():
        sl=slice(start,start+len(xyz))
        start+=len(xyz)
        l,ql,lq,q=(fields[k][sl] for k in ('l','ql','lq','q'))
        if fine:
            for key in ('q','qb','lq'):
                u,v=fields[key][sl],old[key][sl]
                norm=lambda x: np.linalg.norm(x,axis=1)
                direction=np.rad2deg(np.arctan2(norm(np.cross(u,v)),np.sum(u*v,axis=1)))
                delta=norm(u-v)/norm(u)
                out[f'{sample}_{s}_dt_{key}']=dict(
                    angle_deg_p50_95=np.percentile(direction,[50,95]).tolist(),
                    relative_p50_95=np.percentile(delta,[50,95]).tolist(),
                    relative_norm=np.linalg.norm(u-v)/np.linalg.norm(u))
        gap=q-l
        gravity=((ql-l)+(q-lq))*.5
        gas=((lq-l)+(q-ql))*.5
        np.testing.assert_allclose(gravity+gas,gap,atol=1e-12,rtol=1e-10)
        norm=np.linalg.norm(gap)
        out[f'{sample}_{s}_split']=dict(
            gravity_share=np.vdot(gravity,gap)/norm**2,
            gas_share=np.vdot(gas,gap)/norm**2,
            gravity_at_l_gas=np.vdot(ql-l,gap)/norm**2,
            gravity_at_q_gas=np.vdot(q-lq,gap)/norm**2,
            interaction_over_gap=np.linalg.norm((ql-l)-(q-lq))/norm)
        for first,second in [('q','qb'),('l','lb'),('q','l'),('ql','l'),('q','lq')]:
            a,b=fields[first][sl],fields[second][sl]
            u,v=[np.linalg.norm(x,axis=1) for x in (a,b)]
            assert min(u.min(),v.min())>0
            cos=np.sum(a*b,axis=1)/(u*v)
            assert np.max(abs(cos))<1+1e-12
            angle=np.rad2deg(np.arccos(np.clip(cos,-1,1)))
            out[f'{sample}_{s}_{first}_{second}']=dict(n=len(u),median_kms2=[np.median(u),np.median(v)],
                median_ratio=np.median(u/v),angle_deg_p16_50_84=np.percentile(angle,[16,50,84]).tolist(),
                obtuse=int((cos<0).sum()),weighted_cosine=np.vdot(a,b)/np.linalg.norm(a)/np.linalg.norm(b))
Path('torque.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
