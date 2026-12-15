"""Mass-conserving aligned m=2 response on the ten archived UGC 07524 geometries."""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline


def table(file,rows):
    with open(file,'x') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def solve(r,width,inc,arc,distance,n,sectors,h):
    x=np.log10(r).reshape(2,3)
    left,right=np.diff(x,axis=1).T
    p=left*right
    w=(np.stack([-right/(left+right),np.ones(2),-left/(left+right)],axis=1)
       *np.array([-p[1],p[0]])[:,None]*2/p.sum()).ravel()
    for power in range(3):
        assert abs(w@x.ravel()**power)<1e-12
    target=w/max(abs(w))
    sigma=width*np.median(np.diff(r.reshape(2,3),axis=1))
    def basis(x):
        return np.exp(-.5*((x[...,None]-r)/sigma)**2)
    amp=np.linalg.solve(basis(r),target)
    grid=np.arange(0,16+h,h)
    b=basis(grid)@amp
    # Remove the tiny off-centre RBF tail at the origin for a regular flow.
    b*=np.minimum(grid/.2,1)
    fits=[]
    for scale in (0.,.25):
        gas=np.exp(-scale*grid)
        integral=cumulative_trapezoid(4*grid**2*gas*b,grid,initial=0)
        u=np.zeros_like(grid)
        u[1:]=integral[1:]/(grid[1:]**3*gas[1:])
        v=2*b-u
        flux=grid*gas*u
        # Independent differential continuity residual away from the centre taper.
        check=(grid>.25)&(grid<15)
        err=max(abs(np.gradient(flux,h)[check]-2*gas[check]*v[check]))
        assert err<.001,err
        fits.append(CubicSpline(grid,b-u,extrapolate=False))
    angle=np.arange(sectors)*2*np.pi/sectors
    beam=arc*distance/206.264806/np.sqrt(8*np.log(2))
    dots=np.arange(-5*n,5*n+1)/n if arc else np.zeros(1)
    dx,dy=(a.ravel() for a in np.meshgrid(dots,dots))
    kernel=np.exp(-.5*(dx**2+dy**2))
    projector=2*np.cos(np.outer([1,3],angle))/sectors
    rows=[]
    for radius in r:
        xx=radius*np.cos(angle[:,None])+beam*dx
        yy=radius*np.sin(angle[:,None])+beam*dy/np.cos(inc)
        rad=np.hypot(xx,yy)
        assert rad.min()>0 and rad.max()<grid[-1]
        c=xx/rad
        c3=4*c**3-3*c
        raw=basis(rad)@amp
        circ=raw*np.minimum(rad/.2,1)*c
        one=[]
        for f,scale in zip(fits,(0.,.25)):
            weight=kernel*np.exp(-scale*rad)
            def observe(signal):
                return projector@((signal*weight).sum(1)/weight.sum(1))
            one.append(np.stack([observe(raw*c),observe(circ),observe(circ+f(rad)*c3)]))
        rows.append(one)
    out=np.asarray(rows)
    assert np.isfinite(out).all()
    if not arc:
        for j,f in enumerate(fits):
            np.testing.assert_allclose(out[:,j,2,0],target,atol=1e-11)
            np.testing.assert_allclose(out[:,j,2,1],f(r),atol=1e-11)
    return out,w/(w@target)


def main():
    with open('pairs.csv') as f:
        pairs=[x for x in csv.DictReader(f) if x['galaxy']=='UGC07524']
    assert len(pairs)==10
    with open('transfer.csv') as f:
        prior={(int(x['pair']),float(x['width']),int(x['fwhm']),x['tracer']):float(x['circular'])
               for x in csv.DictReader(f) if x['tracer']!='asym'}
    assert len(prior)==120
    cases=[]
    values=[]
    for i,p in enumerate(pairs,1):
        r=np.array([float(p[f'r{j}']) for j in range(1,7)])
        for width in (.35,.7):
            for arc in (0,10,30):
                args=r,width,np.deg2rad(float(p['inc'])),arc,float(p['distance'])
                ref,_=solve(*args,3,32,.001)
                out,w=solve(*args,6,64,.0005)
                for j,tracer in enumerate(('flat','exp')):
                    delta=max(abs((ref[:,j]-out[:,j]).ravel()))
                    assert delta<.001,delta
                    a=out[:,j]
                    raw,circ,flow=np.einsum('i,ijk->jk',w,a)
                    assert abs(raw[0]-prior.pop((i,width,arc,tracer)))<1e-10
                    assert circ[0]>0 and flow[0]>0
                    factor=circ[0]/flow[0]
                    res=a[:,2]*factor-a[:,1]
                    assert abs(w@res[:,0])<1e-10
                    key=dict(pair=i,stride=int(p['stride']),width=width,beam=arc,tracer=tracer)
                    cases.append(dict(**key,gain=circ[0],flow_gain=flow[0],factor=factor,
                                      leakage=circ[1],third=w@res[:,1],ratio=(w@res[:,1])/circ[0],
                                      rms1=np.mean(res[:,0]**2)**.5,rms3=np.mean(res[:,1]**2)**.5,
                                      resolution=delta,taper=abs(raw[0]-circ[0])))
                    for radius,row,d in zip(r,a,res):
                        values.append(dict(**key,radius=radius,c1=row[1,0],c3=row[1,1],
                                           matched1=row[2,0]*factor,matched3=row[2,1]*factor,
                                           residual1=d[0],residual3=d[1]))
    assert not prior and len(cases)==120 and len(values)==720
    table('cases.csv',cases)
    table('rings.csv',values)
    print('max quadrature and taper',max(x['resolution'] for x in cases),max(x['taper'] for x in cases))
    for arc in (0,10,30):
        for stride in (1,2):
            rows=[x for x in cases if x['beam']==arc and x['stride']==stride]
            print(arc,stride,' '.join(f"{k}={min(x[k] for x in rows):.6g},{max(x[k] for x in rows):.6g}"
                                       for k in ('gain','factor','leakage','third','ratio','rms3')))


if __name__=='__main__':
    main()
