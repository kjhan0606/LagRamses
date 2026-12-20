"""Can a spherical core reproduce QUMOND on the fixed dwarf rings?"""
import csv
import json
from itertools import product
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

def read(path):
    with open(path+'.csv') as f:
        return list(csv.DictReader(f))

def write(name, rows):
    with open(name+'.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def pick(rows,**kw):
    return [x for x in rows if all(str(x[k])==str(v) for k,v in kw.items())]

def span(seq):
    return [float(min(seq)),float(max(seq))] if seq else None

def shape(r,rc):
    # Burkert density rho0/[(1+r/rc)(1+(r/rc)^2)].
    x=r/rc
    y=(np.log1p(x)/2+np.log1p(x*x)/4-np.arctan(x)/2)/x**2
    # Expansion through x^6 for numerical stability near the origin.
    return np.where(x<.001,x/3-x**2/4+x**5/7-x**6/8,y)

def bound(r,b,v):
    # The class of arbitrary decreasing nonnegative extra accelerations
    # contains all spherical NFW accelerations, including their limiting shapes.
    def witness(tol):
        lo=np.maximum(0,np.maximum(0,v-tol)**2/(r*factor)-b)
        hi=(v+tol)**2/(r*factor)-b
        x=np.maximum.accumulate(lo[::-1])[::-1]
        if np.all(x<=hi):
            return x
    low,high=0.,max(v)
    for _ in range(60):
        m=(low+high)/2
        if witness(m) is None:
            low=m
        else:
            high=m
    g=witness(high)
    assert g is not None and np.all(np.diff(g)<=0)
    assert np.max(abs(np.sqrt((b+g)*r*factor)-v))<=high+1e-10
    return float(high)

def compare(name,mode,image,iso,t,ml,r,b,q):
    assert np.all(np.diff(r)>0) and np.all(q>b) and min(b)>0
    h=q-b
    # Spherical shell densities without common positive normalization.
    shell=np.diff(np.r_[0,r*r*h])/np.diff(np.r_[0,r**3])
    v=np.sqrt(q*r*factor)
    result=dict(name=name,mode=mode,image=image,iso=iso,t=t,ml=ml,
                decreasing_extra_kms=bound(r,b,v),
                decreasing_density=int(min(shell)>=0 and max(np.diff(shell))<=0),
                hratio=h[-1]/h[0],endpoint_dex=np.log10(b[-1]/b[0]),
                core_kpc=None,rho0_msun_pc3=None,interior_max_kms=None,interior_signed_kms=None)
    # Normalize at the first ring and solve for the outer-to-inner halo force ratio.
    def fn(logrc):
        y=shape(r,np.exp(logrc))
        return y[-1]/y[0]-result['hratio']
    if fn(-12)*fn(12)>0:
        return result
    rc=np.exp(brentq(fn,-12,12))
    y=shape(r,rc)
    g=h[0]*y/y[0]
    # Independent quadrature of the density, scaling radius to (0,1).
    integ=np.array([x*quad(lambda u:u*u/((1+u*x)*(1+(u*x)**2)),0,1,
                   epsabs=1e-16,epsrel=1e-10)[0] for x in r/rc])
    np.testing.assert_allclose(y,integ,rtol=1e-7,atol=1e-13)
    rho0=h[0]*factor/(4*np.pi*4.30091727003628e-6*rc*y[0])
    reconstructed=4*np.pi*4.30091727003628e-6*rc*rho0*integ
    np.testing.assert_allclose(reconstructed,g*factor,rtol=1.e-7,atol=0)
    delta=np.sqrt((b+g)*r*factor)-v
    assert max(abs(delta[[0,-1]]))<1e-7
    return dict(result,core_kpc=rc,rho0_msun_pc3=rho0/1e9,
                interior_max_kms=max(abs(delta[1:-1])),interior_signed_kms=delta[1])

factor=3.0856775814913673e19*1e-16
names=['DDO99','DDO190']
geos=list(product(('1_25p5','1_26p5','2_25p5','2_26p5'),('0.2','0.0')))
natural=[read('angst_orient_'+job+'/fields') for job in ('1764027','1764028')]
robust=read('angst_phase_geometry_1798365/results')
kin=read('angst_radial_1798926/pairs')
beams=read('vla_angst_light_1763831/beams')
data=[]
for name,(iso,t),ml in product(names,geos,(.5,.7)):
    for k,(mode,image) in enumerate([('base','natural'),('fine','natural'),('base','robust')]):
        kw=dict(name=name,iso=iso,ml=ml)
        rows=pick(natural[k%2],**kw,thickness=t)
        assert [int(s['arcsec']) for s in rows]==[40,72,104]
        r=np.array([float(x['kpc']) for x in rows])
        if k==2:
            rows=pick(robust,**kw,thickness=t,weighting=image)
            assert [int(s['arcsec']) for s in rows]==[40,72,104]
        b,q=np.array([[float(x[s]) for x in rows] for s in ('bar','qumond')])/(100 if k==2 else 1)
        for item in pick(kin,**kw,t=t,mode=mode,image=image):
            i,j=[(int(item[key])-40)//32 for key in ('inner','outer')]
            np.testing.assert_allclose([b[i],b[j],np.sqrt(factor*r[j])*(np.sqrt(q[j])-np.sqrt(q[i]))],
                                       [float(item[c]) for c in ('bi','bo','q')],atol=1e-10,rtol=0)
        data.append(compare(name,mode,image,iso,t,ml,r,b,q))

# Use the original H I profile at the four measured radii of DDO 154.
old=read("ddo154_order_ml_1798691/fields")
for h,ml in product((.2,.65),(.3,.5,.7)):
    sel=pick(old,mesh=1024,height=h,ml=ml)
    rows=[pick(sel,arcsec=a)[0] for a in (150,180,240,270)]
    r=np.array([150,180,240,270])*4040*np.pi/648000
    b,q=np.array([[float(x[f]) for x in rows] for f in ('b','q')])/100
    data.append(compare('DDO154','fine','profile','axisymmetric',h,ml,r,b,q))
assert len(data)==102
write("fits",data)
report={}
for name in names+['DDO154']:
    d=pick(data,name=name)
    cores=[r for r in d if r['core_kpc'] is not None]
    report[name]=dict(count=len(d),monotone_density=sum(r['decreasing_density'] for r in d),
        decreasing_extra=span([r['decreasing_extra_kms'] for r in d]),
        core_solutions=len(cores),core_radius=span([r['core_kpc'] for r in cores]),
        interior=span([r['interior_max_kms'] for r in cores]))
# Intersect over both gas weightings and both force grids at each fixed deprojection.
intervals=read("angst_radial_1798926/intervals")
result=[]
for name,(iso,t),(a,b) in product(names,geos,[(40,72),(40,104),(72,104)]):
    sub=pick(intervals,name=name,iso=iso,t=t,inner=a,outer=b)
    assert len(sub)==4
    low=max(float(s['low'] or 1) for s in sub)
    high=min(float(s['high'] or 0) for s in sub)
    beam,=pick(beams,name=name.replace('DDO','DDO '),isophote=iso,thickness=t,weighting='natural')
    res=dict(name=name,iso=iso,t=t,inner=a,outer=b,pa=float(beam['pa_deg']),
             inc=np.degrees(np.arccos(float(beam['axis']))),beams=min(float(s['beams']) for s in sub),
             conservative=min(float(s['conservative']) for s in sub),match=int(low<=high),
             low=low if low<=high else None,high=high if low<=high else None)
    result.append(res)
write("geometry",result)
fig,axes=plt.subplots(1,2,figsize=(8,4.2),sharey=True,gridspec_kw={'wspace':0})
fig.subplots_adjust(left=.24,right=.985,top=.985,bottom=.16)
for ax,b in zip(axes,(72,104)):
    ax.axvspan(-.03,.03,color='#d5ede3')
    ax.axvline(0,lw=.7,color='#6b8276')
    labels=[]
    for j,(iso,t) in enumerate(geos):
        row,=pick(result,name='DDO99',iso=iso,t=t,inner=40,outer=b)
        labels.append(f"{row['inc']:.1f}°, {row['pa']:.1f}°, {t}")
        for ml,off,color in [(.5,.14,'#006279'),(.7,-.14,'#ba4a28')]:
            runs=pick(kin,name='DDO99',iso=iso,t=t,inner=40,outer=b,ml=ml)
            assert len(runs)==4
            lo,hi=span([float(s['offset']) for s in runs])
            ax.plot([lo,hi],[7-j+off]*2,color=color,lw=2.2,marker='|',markersize=6,label=f'M/L {ml}' if not j else None)
    assert min(float(s['offset']) for s in pick(kin,name='DDO99',inner=40,outer=b))>-.16
    assert max(float(s['offset']) for s in pick(kin,name='DDO99',inner=40,outer=b))<.057
    ax.set_yticks(range(8),labels[::-1])
    ax.set(xlim=(-.16,.057),ylim=(-.55,9.1),xticks=[-.12,-.08,-.04,0,.04])
    ax.tick_params(axis='both',direction='in',top=True,right=True)
    ax.text(.5,.955,f'DDO 99    40″ and {b}″',ha='center',va='top',transform=ax.transAxes)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,.89),frameon=False,ncol=2,fontsize=10,
              borderaxespad=0,columnspacing=1,handlelength=1.6)
axes[0].text(-.052,.937,'Inclination, PA, '+r'$q_0$',ha='right',transform=axes[0].transAxes)
fig.text(.61,.04,r'$\log_{10}[g_{\rm bar}(R_{\rm out})/g_{\rm bar}(R_{\rm in})]$',ha='center',fontsize=11)
for suffix in ('png','pdf'):
    fig.savefig('geometry.'+suffix,dpi=180)
print(json.dumps(report,indent=2,allow_nan=False))
