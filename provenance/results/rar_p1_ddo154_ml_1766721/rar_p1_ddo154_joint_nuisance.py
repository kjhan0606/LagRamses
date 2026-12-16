"""DDO 154 stellar and halo sensitivities on the existing pilot rings.

The fixed-source periodic calculation is a local Gaussian sensitivity.
The test does not fit the observed rotation curves or establish model odds.
"""
from pathlib import Path
import json
import numpy as np
from ngc2403_fr02_periodic_boxes import solve_disc
from rar_ring_projection import maps, nfw
from rar_p1_halo_nuisance import project


def read(path):
    return json.loads(Path(path).read_text())


def main():
    groups = [g for g in read('rings.json') if g['galaxy']=='DDO154']
    radii = np.asarray(groups[0]['r_kpc'])
    weights = np.asarray(groups[0]['rows'])
    if len(radii)!=7 or weights.shape!=(2,7):
        raise ValueError('Unexpected DDO 154 selection')
    for group in groups:
        np.testing.assert_array_equal(group['r_kpc'],radii)
        np.testing.assert_array_equal(group['rows'],weights)
    source=read('source_contract.json')
    stars,gas=(np.loadtxt(name+'_profile_code.dat',skiprows=1) for name in ('star','hi'))
    offsets=(-.1,-.01,-.005,0.,.005,.01,.1)
    fields=[]
    out=[]
    for height in (.2,.65):
        for mesh in (256,512):
            contract=dict(source,gas_exp_scaleheight_code=height/64)
            expected=[g for g in groups if g['setting']==dict(height_kpc=height,box_kpc=64,mesh=mesh)]
            if len(expected)!=2 or {x['tracer'] for x in expected}!={'cb1989','circular'}:
                raise ValueError('Missing observational settings')
            curves={}
            for off in offsets:
                masses,vb,q=solve_disc(stars,gas,contract,.5*10**off,mesh//2,radii,
                                       3.8707679655184575e15,4,dx=1/mesh)
                curves[off]=(vb*vb,q)
                fields.append(dict(height_kpc=height,mesh=mesh,offset_dex=off,
                                   stellar_mass_msun=masses[0],gas_mass_msun=masses[1],
                                   baryon_kms2=(vb*vb).tolist(),qumond_kms=q.tolist()))
            for group in expected:
                np.testing.assert_allclose(curves[0.][0],group['baryon_kms2'],rtol=1e-8)
                np.testing.assert_allclose(curves[0.][1],group['qumond_kms'],rtol=1e-8)
                speed,err=(np.asarray(group[k]) for k in ('speed_kms','sigma_kms'))
                sigma=2*err/(speed*np.log(10))
                b,q=curves[0.]
                for anchor,cal in group['photometry'].items():
                    low,mid,high=cal['mass_msun']
                    halo_width=(np.log10(high)-np.log10(low))/2
                    values={}
                    for off,(bb,qq) in curves.items():
                        gap=nfw(radii,bb,qq,mid,0.)[0]
                        qlog=np.log10(qq*qq)
                        values[off]=np.stack((qlog-gap,qlog,gap))
                    def derivative(step):
                        return (values[step]-values[-step])/(2*step)
                    np.testing.assert_allclose(derivative(.01),derivative(.005),rtol=2e-3,atol=1e-5)
                    dn,dq,dgap=derivative(.005)
                    np.testing.assert_allclose(dq-dn,dgap,rtol=1e-8,atol=1e-10)
                    gap0=values[0.][2]
                    nonlinear=max(float(np.max(abs(values[off][2]-gap0-off*dgap))) for off in (-.1,.1))
                    step=1e-4
                    dm=(nfw(radii,b,q,mid*10**step,0.)[0]-nfw(radii,b,q,mid*10**-step,0.)[0])/(2*step)
                    dc=(nfw(radii,b,q,mid,step)[0]-nfw(radii,b,q,mid,-step)[0])/(2*step)
                    scenarios={
                        'fixed':(np.empty((len(radii),0)),np.array([])),
                        'halo_only':(np.column_stack([dm,dc]),np.array([halo_width,.11])),
                        'shared_ml_halo':(np.column_stack([dm,dc,dgap]),np.array([halo_width,.11,.1])),
                        'separate_ml_halo':(np.column_stack([dm,dc,dq,-dn]),np.array([halo_width,.11,.1,.1])),
                    }
                    for covname,corr in [('diagonal',np.eye(len(radii))),
                                         ('exponential_1kpc',np.exp(-abs(radii[:,None]-radii)))]:
                        cov=np.outer(sigma,sigma)*corr
                        hbase,_,_,bbase,rbase=maps(radii,weights,cov)
                        whiten=np.linalg.solve(np.linalg.cholesky(cov),np.eye(len(radii)))
                        ops={'shape':whiten@(np.eye(len(radii))-hbase[0]),'bend':bbase,'residual':rbase}
                        for name,(design,widths) in scenarios.items():
                            eff=cov+(design*widths)@(design*widths).T
                            hats,norm,_,bend,residual=maps(radii,weights,eff)
                            vals={'shape':float(norm(gap0-hats[0]@gap0)),
                                  'bend':float(np.linalg.norm(bend@gap0)),
                                  'residual':float(np.linalg.norm(residual@gap0))}
                            if not 0<=vals['bend']<=vals['residual']+1e-9<=vals['shape']+1e-9:
                                raise ValueError('Projection ordering failed')
                            for key,op in ops.items():
                                alt=(project(op@gap0,op@design,widths)[0] if len(widths)
                                     else np.linalg.norm(op@gap0))
                                np.testing.assert_allclose(alt,vals[key],rtol=1e-8,atol=1e-10)
                            out.append(dict(height_kpc=height,mesh=mesh,tracer=group['tracer'],anchor=anchor,
                                            covariance=covname,scenario=name,**vals,
                                            bend_fraction=(vals['bend']/vals['shape'])**2,
                                            nonlinear_max_dex=nonlinear))
    if len(fields)!=28 or len(out)!=128:
        raise ValueError('Incomplete test coverage')
    for path,data in [('fields.json',fields),('results.json',out)]:
        with Path(path).open('x') as fp:
            json.dump(data,fp,indent=2,allow_nan=False)
            fp.write('\n')


if __name__=='__main__':
    main()
