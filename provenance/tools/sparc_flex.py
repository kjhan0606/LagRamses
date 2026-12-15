"""Fit a steady m=2 velocity field to six finite ring samples, checking intervening rings."""
import numpy as np
import csv
from sparc_steady import table


def response(r,beam,scale,n,nt,h):
    # Interleave the measured and midpoint radii. Build a linear radial interpolation operator.
    sample=np.sort(np.r_[r,(r[1:]+r[:-1])/2])
    grid=np.arange(0,14+h,h)
    phi=np.arange(nt)*2*np.pi/nt
    c=np.cos(phi[:,None])
    delta=np.arange(-5*n,5*n+1)/n
    x,y=(v.ravel() for v in np.meshgrid(delta,delta))
    b=beam*4.74/206.264806/np.sqrt(8*np.log(2))
    op=np.zeros((11,3,2,len(grid)))
    for i,radius in enumerate(sample):
        X=radius*c+b*x
        Y=radius*np.sin(phi[:,None])+b*y/np.cos(np.deg2rad(46.))
        R=np.hypot(X,Y)
        assert 0<R.min() and R.max()<grid[-1]
        u=X/R
        w=np.exp(-.5*(x*x+y*y)-R*scale)
        w/=w.sum(1)[:,None]
        index=np.floor(R/h).astype(int)
        fraction=R/h-index
        for j,m in enumerate((1,3,5)):
            p=2/nt*np.cos(m*phi[:,None])*w
            for k,g in enumerate((u,4*u**3-3*u)):
                for off,a in enumerate((1-fraction,fraction)):
                    op[i,j,k]+=np.bincount((index+off).ravel(),(p*g*a).ravel(),minlength=len(grid))
    return grid,op.reshape(33,-1)


def design(grid,op,r,scale,width,spread,knots=24):
    spacing=np.median(np.diff(r.reshape(2,3),axis=1))
    x=np.log10(r).reshape(2,3)
    left,right=np.diff(x,axis=1).T
    p=left*right
    w=(np.stack([-right/(left+right),np.ones(2),-left/(left+right)],axis=1)
       *np.array([-p[1],p[0]])[:,None]*2/p.sum()).ravel()
    basis=lambda t: np.exp(-.5*((t[:,None]-r)/(spacing*width))**2)
    target=basis(grid)@np.linalg.solve(basis(r),w/max(abs(w)))
    target*=np.minimum(grid/.2,1)
    signal=(op[:,:len(grid)]@target).reshape(11,3)
    # Regular near the origin, with no singular homogeneous term.
    nodes=np.linspace(r[0]-spacing,r[-1]+spacing,knots)
    R=grid[:,None]
    s=spacing*spread
    U=R/nodes*np.exp(-.5*((R-nodes)/s)**2)
    V=.5*U*(2-R*scale-R*(R-nodes)/s**2)
    A=(op@np.vstack(((V+U)/2,(V-U)/2))).reshape(11,3,-1)
    return signal,A,U,V,target


def run():
    with open('pairs.csv') as f:
        pairs=[x for x in csv.DictReader(f) if x['galaxy']=='UGC07524']
    assert len(pairs)==10
    with open('prior.csv') as f:
        prior={(int(x['pair']),float(x['width']),int(x['beam']),x['tracer'],float(x['radius'])):
               [float(x['c1']),float(x['c3'])] for x in csv.DictReader(f)}
    cases=[]
    profiles=[]
    for i in (9,10):
        pair=pairs[i-1]
        assert int(pair['stride'])==2 and float(pair['distance'])==4.74 and float(pair['inc'])==46
        r=np.array([float(pair[f'r{j}']) for j in range(1,7)])
        for beam in (10,30):
            for tracer,scale in [('flat',0.),('exp',.25)]:
                grid,op=response(r,beam,scale,6,64,.001)
                check,op2=response(r,beam,scale,8,96,.0005)
                for width in (.35,.7):
                    for spread in (.25,.5):
                        y,A,U,V,B=design(grid,op,r,scale,width,spread)
                        z,D,UU,VV,_=design(check,op2,r,scale,width,spread)
                        expected=[prior[i,width,beam,tracer,R] for R in r]
                        np.testing.assert_allclose(y[::2,:2],expected,rtol=0,atol=3e-6)
                        weight=np.sqrt(grid*np.exp(-scale*grid))
                        def rms(a):
                            return np.sqrt(np.mean(a*a))
                        # Orthonormalize in tracer-weighted kinetic energy before minimum norm fit.
                        T=np.linalg.qr(np.vstack([weight[:,None]*v for v in (U,V)]),mode='r')
                        Ti=np.linalg.inv(T)
                        for modes in (2,3):
                            H=A[::2,:modes].reshape(-1,24)
                            rhs=y[::2,:modes].ravel()
                            beta,_,rank,sv=np.linalg.lstsq(H@Ti,rhs,rcond=1e-11)
                            coeff=Ti@beta
                            fitted=A@coeff
                            val=D@coeff
                            e=val-z
                            peak=max(max(abs(UU@coeff)),max(abs(VV@coeff)))
                            ratio=np.linalg.norm(T@coeff)/np.linalg.norm(weight*B)
                            key=dict(pair=i,beam=beam,tracer=tracer,width=width,spread=spread,modes=modes)
                            cases.append(dict(**key,rank=rank,condition=sv[0]/sv[-1],peak=peak,
                                  energy_ratio=ratio**2,fit_error=max(abs(H@coeff-rhs)),
                                  refined_error=np.max(abs(e[::2,:modes])),
                                  fifth=rms(e[::2,2]),midpoint=rms(e[1::2,:2]),
                                  validation_change=np.max(abs(fitted-val))))
                            for j,R in enumerate(np.sort(np.r_[r,(r[1:]+r[:-1])/2])):
                                profiles.append(dict(**key,R=R,mid=j%2,delta1=e[j,0],delta3=e[j,1],delta5=e[j,2]))
    assert len(cases)==64 and all(np.isfinite(list(row.values())[6:]).all() for row in cases)
    table('cases.csv',cases)
    table('profiles.csv',profiles)
    for beam in (10,30):
        for modes in (2,3):
            for spread in (.25,.5):
                rows=[x for x in cases if (x['beam'],x['modes'],x['spread'])==(beam,modes,spread)]
                print(beam,modes,spread,' '.join(f"{k}={min(x[k] for x in rows):.4g},{max(x[k] for x in rows):.4g}"
                    for k in ('rank','peak','energy_ratio','fit_error','refined_error','fifth','midpoint')))


if __name__=='__main__':
    run()
