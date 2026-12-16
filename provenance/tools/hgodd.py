"""NGC 4414 omitted residuals, sensitivity to odd angular modes and grid errors."""
from pathlib import Path
import numpy as np
from lvhis_na import read,save
src = Path('provenance/results')
q = np.load(src/'hgq_1762368/forces.npz')
n = np.load(src/'hgpml_1762402/components.npz')
held = read(src/'hgpml_1762402/held.csv')
for key in ('r','rays'):
    np.testing.assert_array_equal(q[key],n[key])
theta = np.arange(-5,6)*np.pi/32
np.testing.assert_allclose(q['rays'][0],np.column_stack([np.cos(theta),np.sin(theta)]))

def rms(v):
    return np.sqrt(np.mean(v*v))

def bend(a):
    d = (a[:,0]-a[:,1])/2
    return d[2:5]-.5*(d[:3]+d[4:])

def remove(v,m):
    if m==0:
        return v.copy()
    x = np.column_stack([func(k*theta) for k in range(1,m+1,2) for func in (np.cos,np.sin)])
    b,r = np.linalg.qr(x)
    assert np.linalg.cond(r)<1e4
    out = v-(v@b)@b.T
    np.testing.assert_allclose(out@b,0,atol=1e-11)
    return out

np.testing.assert_allclose(remove(np.cos(theta)+np.sin(3*theta),3),0,atol=1e-12)
rows,summary,vectors = [],[],{}
for h in (4,8):
    for mesh in ('base','wide','fine'):
        a,target = q[f'{mesh}_{h}']
        gas,star = n[f'{mesh}_{h}']
        x,y = bend(star),bend(target-gas)
        for i,mid in enumerate((72,88,104)):
            keep = np.arange(3)!=i
            ml = np.clip((x[keep]*y[keep]).sum()/np.square(x[keep]).sum(),.5,.7)
            v = y[i]-ml*x[i]
            parent, = [r for r in held if r['mesh']==mesh and r['h']==r['comp']==str(h) and r['mid']==str(mid)]
            np.testing.assert_allclose([ml,rms(v)],[float(parent['ml']),float(parent['omitted'])],rtol=1e-10)
            for m in (0,1,3):
                z = remove(v,m)
                vectors[h,mesh,mid,m] = z
                for k,value in enumerate(z):
                    rows.append(dict(h=h,mesh=mesh,mid=mid,m=m,k=k-5,ml=ml,residual=value))
for m in (0,1,3):
    for mid in (72,88,104):
        for h in (4,8):
            b,w,f = [vectors[h,key,mid,m] for key in ('base','wide','fine')]
            other = vectors[12-h,'fine',mid,m]
            summary.append(dict(h=h,mid=mid,m=m,rms=rms(f),box=rms(w-b),spacing=rms(f-b),
                                height=rms(f-other),stable=np.sum((b*f>0)&(w*f>0)&(other*f>0)),
                                retained=rms(f)/rms(vectors[h,'fine',mid,0]),
                                peak_share=np.max(f*f)/(f@f)))
assert len(rows)==594
save('summary.csv',summary)
save('cases.csv',rows)
