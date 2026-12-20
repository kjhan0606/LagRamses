"""DDO 154. Uniform speed accuracy from spherical mass profiles over 12 rings."""
from pathlib import Path
import csv
from itertools import product
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import linprog,minimize_scalar
from scipy.integrate import quad

ang=np.arange(60,391,30)
r=ang*4040*np.pi/648000
x=np.r_[0.,(r/r[-1])**3]
G=4.30091727003628e-6
def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))
def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def limits(t,v,b):
    return r*np.maximum(np.maximum(v-t,0)**2-b**2,0), r*((v+t)**2-b**2)

def monotone(b,v):
    # G M must be a nondecreasing concave function of r^3. Compute the
    # least majorant of lower mass limits from chords and left maxima.
    def envelope(t):
        lo,hi=limits(t,v,b)
        low=np.r_[0.,lo]
        mass=np.maximum.accumulate(low)
        for j in range(len(x)-1):
            for k in range(j+1,len(x)):
                w=(x[j:k+1]-x[j])/(x[k]-x[j])
                mass[j:k+1]=np.maximum(mass[j:k+1],low[j]*(1-w)+w*low[k])
        return mass,np.max(mass[1:]-hi)
    a,c=0.,max(v)
    for _ in range(48):
        t=(a+c)/2
        if envelope(t)[1]<=0:
            c=t
        else:
            a=t
    mass,excess=envelope(c)
    assert excess<1e-8
    density=np.diff(mass)/np.diff(x)
    assert density.min()>=-1e-7 and np.diff(density).max()<1e-6
    model=np.sqrt(b*b+mass[1:]/r)
    np.testing.assert_allclose(max(abs(model-v)),c,atol=1e-9,rtol=0)
    # Independent feasibility test. A decreasing-density halo is a
    # nonnegative combination of uniform balls ending at ring boundaries.
    A=np.minimum(x[1:,None]/x[None,1:],1.)
    for t,expected in ((c+1.e-5,True),(c-1.e-5,False)):
        if t<0:
            continue
        lo,hi=limits(t,v,b)
        test=linprog(np.ones(len(r)),A_ub=np.vstack([A,-A]),b_ub=np.r_[hi,-lo],bounds=(0,None),method='highs')
        assert test.status==(0 if expected else 2),(c,t,test.message)
    return c,model,density*3/(4*np.pi*G*r[-1]**3*1.e9)

def burkert(rc):
    z=r/rc
    y=.5*np.log1p(z)+.25*np.log1p(z*z)-.5*np.arctan(z)
    return 4*np.pi*G*rc**3*y/r*1e9

def fit(b,v):
    def at(logrc):
        shape=burkert(np.exp(logrc))
        assert min(shape)>0
        a,c=0.,1.
        for _ in range(46):
            t=(a+c)/2*max(v)
            lo,hi=limits(t,v,b)
            if max(lo/(r*shape))<=min(hi/(r*shape)):
                c=(a+c)/2
            else:
                a=(a+c)/2
        rho=max(limits(c*max(v),v,b)[0]/(r*shape))
        pred=np.sqrt(b*b+rho*shape)
        return max(abs(v-pred)),rho,pred
    grid=np.linspace(np.log(.01),np.log(100.),161)
    errors=np.array([at(s)[0] for s in grid])
    k=errors.argmin()
    assert 0<k<len(grid)-1
    opt=minimize_scalar(lambda y:at(y)[0],bounds=(grid[k-1],grid[k+1]),method='bounded',
                         options=dict(xatol=1e-11))
    assert opt.success and opt.fun<=errors[k]+1e-7
    rc=np.exp(opt.x)
    err,rho,pred=at(opt.x)
    direct=np.array([quad(lambda u:u*u/((1+u/rc)*(1+(u/rc)**2)),0,s)[0] for s in r])
    np.testing.assert_allclose(pred**2-b**2,4*np.pi*G*rho*1e9*direct/r,rtol=1e-8,atol=0)
    return rc,rho,err,pred

inputs=read("ddo154_order_ml_1798691/fields")
prior=read("angst_core_1798949/fits")
trials,radial=[],[]
fig,axes=plt.subplots(1,2,figsize=(7.3,3.4),sharey=True,gridspec_kw={'wspace':0})
fig.subplots_adjust(left=.105,right=.985,bottom=.17,top=.98)
for mesh,h,ml in product((512,1024),(.2,.65),(.3,.5,.7)):
    arr=[p for p in inputs if (int(p['mesh']),float(p['height']),float(p['ml']))==(mesh,h,ml)]
    np.testing.assert_array_equal(ang,[int(row['arcsec']) for row in arr])
    b,v=np.array([[float(p[z]) for p in arr] for z in ('vb','vq')])
    prev,=[p for p in prior if p['name']=='DDO154' and (float(p['t']),float(p['ml']))==(h,ml)]
    fixed=np.sqrt(b*b+float(prev['rho0_msun_pc3'])*burkert(float(prev['core_kpc'])))
    if mesh==1024:
        np.testing.assert_allclose(fixed[[3,7]],v[[3,7]],atol=1e-7,rtol=0)
        np.testing.assert_allclose(max(abs(fixed[[4,6]]-v[[4,6]])),float(prev['interior_max_kms']),rtol=1e-8,atol=0)
    lower,shell,density=monotone(b,v)
    rc,rho,err,core=fit(b,v)
    assert lower<=err+1e-7 and err<=max(abs(fixed-v))+1.e-7
    tags=dict(mesh=mesh,h=h,ml=ml)
    trials.append(dict(**tags,anchor_max=max(abs(fixed-v)),anchor_peak=int(ang[abs(fixed-v).argmax()]),
                       core_kpc=rc,rho0=rho,core_max=err,monotone_min=lower))
    for i in range(len(r)):
        radial.append(dict(**tags,angle=int(ang[i]),kpc=r[i],vb=b[i],vq=v[i],fixed=fixed[i],
                           fitted=core[i],shell=shell[i],density_msun_pc3=density[i]))
    if ml==.5 and mesh==1024:
        ax=axes[int(h>.3)]
        ax.axhline(0,color='.6',lw=.8)
        for a,style,col,key in [(fixed,'o-','#9c542c','Fit at 150″ and 270″'),(core,'s-','#17637e','Fit all 12 rings')]:
            ax.plot(ang,a-v,style,color=col,ms=4,lw=1.25,label=key)
        ax.text(.5,.955,rf'$h_{{\rm gas}}={h:.2f}$ kpc',transform=ax.transAxes,ha='center',va='top',fontsize=10)
        ax.legend(loc='upper center',bbox_to_anchor=(.5,.89),frameon=False,fontsize=10,borderaxespad=0)
        ax.set(xticks=[90,180,270,360],xlim=(42,408))
        ax.tick_params(direction='in',top=True,right=True)
write('trials',trials)
write('radial',radial)
lo,hi=axes[0].get_ylim()
axes[0].set_ylim(lo,hi+.62*(hi-lo))
axes[0].set_ylabel(r'$V_{\rm Burkert+bar}-V_{\rm QUMOND}$ (km s$^{-1}$)')
fig.text(.54,.04,'Radius (arcsec)',ha='center',fontsize=10)
for ext in ('pdf','png'):
    fig.savefig('residuals.'+ext,dpi=180)
summary={}
for key in ('anchor_max','core_max','monotone_min'):
    a,b=[np.array([z[key] for z in trials if z['mesh']==n]) for n in (512,1024)]
    summary[key]=dict(fine=[min(b),max(b)],mesh=max(abs(a-b)))
print(json.dumps(summary,indent=2,allow_nan=False))
