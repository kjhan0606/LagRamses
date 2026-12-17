"""Gas-height and mesh sensitivity of fixed antipodal direction constraints."""
from itertools import product
from pathlib import Path
import csv
import json
import os

import numpy as np
from scipy.ndimage import map_coordinates

from ngc2403_fr02_periodic_boxes import KPC_CM, solve_disc
from rar_halo_cone import angle_bound

HEIGHTS=(.10,.20,.40,.80)
GRIDS=((64,.125),(128,.125),(64,.0625))
ML=(.50,.70)
S=np.array([3.49,8.45])
Z=.5
R=np.sqrt(S*S-Z*Z)
PHI=2*np.pi*np.arange(64)/64
CASES=((.6,.25),(.7,.5),(.8,1.))


def components(potential,width,length,time):
    cos=np.abs(np.cos(PHI)); sin=np.abs(np.sin(PHI))
    pos=np.array([R[:,None]*cos,R[:,None]*sin,np.full((2,64),Z)])/width-.5
    assert np.max(pos)<len(potential)-2
    def derivative(axis):
        def evaluate(step):
            p=pos.copy(); p[axis]+=step
            return map_coordinates(potential,p,order=1,mode='reflect',prefilter=False)
        return (8*(evaluate(1)-evaluate(-1))-(evaluate(2)-evaluate(-2)))/(12*width/64.)
    scale=length/(100*time**2)*1.e11
    return scale*np.array([derivative(0)*cos+derivative(1)*sin,derivative(2)])


def main():
    root=Path(__file__).resolve().parents[1]/'results'
    inputs=root/'rar_ngc2403_fr02_recovery_20261108/gate512'
    archived=root/'rar_direction_1760527/rays'
    meta=json.loads((archived/'snapshots.json').read_text())
    contract=json.loads((inputs/'source_contract.json').read_text())
    stars,gas=(np.loadtxt(inputs/name,skiprows=1) for name in ('star_profile_code.dat','hi_profile_code.dat'))
    length=contract['unit_length_cm']; time=meta['newtonian05']['unit_time_s']
    assert all(v['unit_time_s']==time for v in meta.values())
    assert abs(length/KPC_CM-64)<1.e-12 and contract['gas_scaleheight_kpc']==.2
    with np.load(archived/'sampled.npz',allow_pickle=False) as data:
        indices=np.array([np.flatnonzero(data['s']==r).item() for r in S])
        levels=data['z'].ravel()
        pos=np.flatnonzero(levels==Z).item(); neg=np.flatnonzero(levels==-Z).item()
        np.testing.assert_allclose(PHI,data['phi'],rtol=0,atol=1.e-14)
        # Projection bases reverse at the antipode. Remove a uniform field.
        ref={key:.5*(data[key][:,pos,indices,:]+np.roll(data[key][:,neg,indices,:],32,axis=-1)) for key in meta}
        assert all(value.shape==(2,2,64) for value in ref.values())
    rows=[]; profiles=[]; discrepancies=[]; masses_by_resolution={}
    for box,width in GRIDS:
        fields={}
        for height,ml in product(HEIGHTS,ML):
            source=dict(contract,gas_scaleheight_kpc=height,gas_exp_scaleheight_code=height/64)
            sampled=[]
            def capture(potential,_):
                sampled.append(components(potential,width,length,time))
            masses,_,_=solve_disc(stars,gas,source,ml,round(box/(2*width)),S,time,
                                  int(os.environ.get('SLURM_CPUS_PER_TASK','4')),dx=width/64,sample_field=capture)
            np.testing.assert_allclose(masses,masses_by_resolution.setdefault((width,ml),masses),rtol=3.e-12,atol=0)
            a=np.array(sampled)
            assert a.shape==(2,2,2,64) and np.isfinite(a).all()
            # The reconstructed disc is reflection-even in all coordinates.
            # Its positive-z components already equal the antipodal average.
            if box==64 and width==.125 and height==.20:
                for v,law in zip(a,('newtonian','qumond'),strict=True):
                    difference=float(np.max(abs(v-ref[law+f'{round(ml*10):02d}'])))
                    if difference>=1.e-7:
                        raise ValueError(f'Compiled common-position reference failed: {law} {difference}')
                    discrepancies.append(difference)
            fields[height,ml]=a
            profiles.append(dict(box=box,cell_kpc=width,h=height,ml=ml,masses=masses,
                                 newtonian=a[0].tolist(),qumond=a[1].tolist()))
            print('Solved',box,width,height,ml,flush=True)
        for (hq,mq),(hb,mb) in product(fields,repeat=2):
            total=fields[hq,mq][1]
            x,y=total-fields[hb,mb][0]
            parallel=(R[:,None]*x+Z*y)/S[:,None]
            transverse=(R[:,None]*y-Z*x)/S[:,None]
            for q,d in CASES:
                gamma=angle_bound(q)+np.arcsin(d/S)
                cg,sg=np.cos(gamma),np.sin(gamma)
                gap=transverse*cg[:,None]-parallel*sg[:,None]
                cx=(-Z*cg-R*sg)/S; cy=(R*cg-Z*sg)/S
                denom=abs(cx[:,None])*abs(total[0])+abs(cy[:,None])*abs(total[1])
                for j in range(2):
                    rows.append(dict(box=box,cell_kpc=width,hq=hq,hb=hb,mq=mq,mb=mb,
                                     s_kpc=S[j],q0=q,offset_kpc=d,min_gap=float(gap[j].min()),
                                     min_tolerance=float(np.min(gap[j]/denom[j]))))
    assert len(discrepancies)==4 and len(profiles)==24 and len(rows)==1152
    with Path('height_bounds.csv').open('x') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)
    Path('profiles.json').write_text(json.dumps(profiles,allow_nan=False)+'\n')
    results=[]
    for q,d in CASES:
        for radius in S:
            group=[r for r in rows if r['q0']==q and r['offset_kpc']==d and r['s_kpc']==radius]
            for label,subset in [('fixed_height_0.2',[r for r in group if r['hq']==r['hb']==.20]),
                                 ('matched_heights',[r for r in group if r['hq']==r['hb']]),('independent_heights',group)]:
                results.append(dict(q0=q,offset_kpc=d,s_kpc=radius,case=label,count=len(subset),
                                    worst_gap=min(subset,key=lambda r:r['min_gap']),
                                    min_tolerance=min(r['min_tolerance'] for r in subset)))
    summary={'compiled_reference_max_abs_error':max(discrepancies),'cases':results}
    Path('summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(json.dumps(summary,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
