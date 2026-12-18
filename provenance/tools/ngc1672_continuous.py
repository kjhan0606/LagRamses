"""Enclose the three-radius NFW contrast on a continuous rectangular halo domain."""
import csv
import json
from itertools import product
from pathlib import Path
import numpy as np
from ngc2403_external_halo import halo_parameters, halo_structure, dm_v2, M_PER_KPC

photo,=json.loads(Path('light.json').read_text())
assert photo['galaxy']=='NGC1672'
stars=photo['stellar']['star_mass_msun']
angles=[120,152,184]
np.testing.assert_array_equal(photo['radii_arcsec'],angles)
distance,=[float(r['distance_mpc']) for r in csv.DictReader(open('targets.csv')) if r['id']==photo['id']]
R=distance*1000*np.deg2rad(np.array(angles)/3600)
factor=R*M_PER_KPC/1e6
t=np.log(R[1]/R[0])/np.log(R[2]/R[0])
w=np.array([t-1,1.,-t])
np.testing.assert_allclose(w@np.log(R),0,atol=1e-14)
lo,hi=[halo_parameters(stars,ds,0.)[0] for ds in (.15,-.15)]
assert 1e9<lo<hi<1e14
N=512
m=np.geomspace(lo,hi,N+1)[:,None,None]
dc=np.linspace(-.11,.11,N+1)[None,:,None]
rh,c=halo_structure(m,dc)
assert rh.min()>R.max()
dark=dm_v2(R,m,rh,c)
assert dark.shape==(N+1,N+1,3) and dark.min()>0
# Bound linear interpolation along each log coordinate separately.
dm=np.log(hi/lo)/N
dc_step=.22*np.log(10)/N
eps=2*(2*dm**2+9*dc_step**2)/(8*np.log(10))+1e-12
def refine(b,vq,vh):
    # Both enclosed dark mass and speed increase along each coordinate.
    # Corner values enclose every speed in each parameter rectangle.
    def evaluate(x,y):
        mass=lo*np.exp(x*dm)
        radius,con=halo_structure(mass,-.11+.22*y/N)
        dark=dm_v2(R,mass[:,None],radius[:,None],con[:,None])
        return np.sqrt(b*factor+dark),mass,con
    def distance(low,high):
        return np.maximum(0,np.maximum(low-vq,vq-high)).max(axis=-1)
    assert (np.diff(vh,axis=0)>0).all() and (np.diff(vh,axis=1)>0).all()
    bounds=distance(vh[:-1,:-1],vh[1:,1:])
    best=abs(vh-vq).max(axis=2)
    i,j=np.unravel_index(best.argmin(),best.shape)
    upper=float(best[i,j])
    solution=vh[i,j],float(m[i,0,0]),float(c[i,j,0])
    x,y=np.nonzero(bounds<=upper+1e-9)
    width=1.
    for _ in range(20):
        assert 0<len(x)<1000000
        v,ms,cs=evaluate(x+width/2,y+width/2)
        e=np.max(abs(v-vq),axis=1)
        k=e.argmin()
        if e[k]<upper:
            upper=float(e[k])
            solution=v[k],float(ms[k]),float(cs[k])
        l=evaluate(x,y)[0]
        h=evaluate(x+width,y+width)[0]
        d=distance(l,h)
        lower=max(0.,float(d.min())-1e-9)
        assert lower<=upper
        if upper-lower<.001:
            return lower,upper,solution
        width/=2
        keep=d<=upper+1e-9
        x=np.concatenate([x[keep]+width*i for i in (0,0,1,1)])
        y=np.concatenate([y[keep]+width*j for j in (0,1,0,1)])
    raise RuntimeError('Speed interval unresolved')

geometry=['phangs_geometry','hi_geometry','infrared_geometry']
cases=['measured','all','120','152','184']
report=dict(mass_range_msun=[lo,hi],contrast_interpolation_bound_dex=eps,groups={})
rows=[]
for g in geometry:
    for path in sorted(Path(g).glob('forces_*.csv')):
        grid=path.stem[7:]
        data={}
        for row in csv.DictReader(open(path)):
            if int(row['mesh'])!=int(grid.split('_')[0]):continue
            assert row['geometry']==g
            ds,off=[float(row[k]) for k in ('stellar_offset','concentration_offset')]
            b,q,h=np.array([[float(row[f'{p}_{r}_ms2']) for r in angles] for p in 'bqh'])
            np.testing.assert_allclose(h*factor,b*factor+dm_v2(R,*halo_parameters(stars,ds,off)),rtol=1e-10,atol=0)
            k=row['case'],ds,off
            assert k not in data
            data[k]=b,q
        assert len(data)==45
        group=[]
        for case in cases:
            b,q=data[case,0.,0.]
            for ds,off in product((-.15,0.,.15),(-.11,0.,.11)):
                np.testing.assert_array_equal(data[case,ds,off],[b,q])
            vq=np.sqrt(q*factor)
            vh=np.sqrt(b*factor+dark)
            gap=(np.log10(q)@w)-(np.log10(b+dark/factor)@w)
            np.testing.assert_allclose(2*(np.log10(vq/vh)@w),gap,atol=1e-13)
            vmin,vmax,(selected,mass,con)=refine(b,vq,vh)
            np.testing.assert_allclose(np.max(abs(vq-selected)),vmax,atol=1e-10)
            row=dict(geometry=g,grid=grid,case=case,q_contrast=float(np.log10(q)@w),
                nfw_min=float(np.log10(q)@w-gap.max()),nfw_max=float(np.log10(q)@w-gap.min()),
                min_gap=float(gap.min()),max_gap=float(gap.max()),
                min_gap_lower=float(gap.min()-eps),max_gap_upper=float(gap.max()+eps),
                speed_lower_kms=vmin,speed_upper_kms=vmax,
                m200_msun=mass,c200=con,
                **{f'{name}_{r}_kms':float(value) for name,array in [('q',vq),('halo',selected)]
                   for r,value in zip(angles,array)})
            rows.append(row)
            group.append(row)
        def span(key):return [min(r[key] for r in group),max(r[key] for r in group)]
        lower=span('min_gap_lower')[0]
        report['groups'][g+'_'+grid]=dict(paired_lower=lower,paired_witness=span('min_gap')[0],
            independent_gas_lower=span('q_contrast')[0]-span('nfw_max')[1]-eps,
            independent_gas_witness=span('q_contrast')[0]-span('nfw_max')[1],
            min_speed_bounds_kms=[span('speed_lower_kms')[0],span('speed_upper_kms')[0]],
            min_shape_dex=max(0.,lower)/4)
assert len(rows) in (15,75)
with open('bounds.csv','x') as f:
    out=csv.DictWriter(f,fieldnames=rows[0].keys())
    out.writeheader()
    out.writerows(rows)
print(json.dumps(report,indent=2,allow_nan=False))
