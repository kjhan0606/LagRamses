"""Compare the same disc across a deliberately displaced last refinement boundary."""
import csv
import numpy as np

box = 100000/.6736
edge = 2*box/2**17
r = np.array([.6,1.,1.4,1.77,2.18,2.57])
x = np.log10(r[-3:])
f = (x[1]-x[0])/(x[2]-x[0])
w = np.array([f-1,1,-f])
def columns(path,lev,narrow):
    a = np.loadtxt(path)
    assert np.isfinite(a).all() and len(np.unique(a[:,:3],axis=0))==len(a)
    dx = box/2**lev
    a[:,:3] *= box
    a = a[np.abs(a[:,0]) < 3.5]
    out = []
    for xx in np.unique(a[:,0]):
        col = a[a[:,0]==xx]
        h = 2*dx if narrow and abs(xx)>edge else dx
        col = col[np.isclose(abs(col[:,2]),h/2)]
        if not len(col):
            continue
        col = col[np.lexsort((col[:,2],col[:,1]))].reshape(-1,2,7)
        np.testing.assert_allclose(col[:,0,1],col[:,1,1])
        np.testing.assert_allclose(col[:,:,2]/h,np.tile([-.5,.5],(len(col),1)))
        yy = col[:,0,1]
        core = abs(yy)<3.4
        np.testing.assert_allclose(np.diff(yy[core]),h)
        assert yy[0]<-r[-1] and yy[-1]>r[-1]
        out.append((xx,h,yy,col[:,:,3:].mean(axis=1)))
    xx,hh = np.array([(a,b) for a,b,_,_ in out]).T
    np.testing.assert_allclose(np.diff(xx),(hh[1:]+hh[:-1])/2)
    if narrow:
        assert set(hh)=={dx,2*dx}
        np.testing.assert_allclose(np.max(xx[hh==dx])+dx/2,edge)
    return xx,out


def radial(cols,count,r=r):
    xx,values = cols
    angle = 2*np.pi*np.arange(count)/count
    u = np.column_stack((np.cos(angle),np.sin(angle)))
    pts = (r[:,None,None]*u).reshape(-1,2)
    j = np.searchsorted(xx,pts[:,0])
    assert j.min()>0 and j.max()<len(xx)
    alpha = (pts[:,0]-xx[j-1])/(xx[j]-xx[j-1])
    g = np.zeros((len(pts),4))
    for k,(_,_,yy,v) in enumerate(values):
        for ix,weight in ((j-1,1-alpha),(j,alpha)):
            sel = ix==k
            if not sel.any():
                continue
            y = pts[sel,1]
            assert y.min()>=yy[0] and y.max()<=yy[-1]
            g[sel] += weight[sel,None]*np.stack([np.interp(y,yy,b) for b in v.T],axis=1)
    acc = np.einsum('raij,aj->rai',g.reshape(len(r),count,2,2),u)*1e8/box
    assert np.all(acc>0)
    return acc


if __name__ == '__main__':
    with open('curves.tsv') as stream:
        base = list(csv.DictReader(stream,delimiter='\t'))
    assert len(base)==18 and r[-2]<edge<r[-1]
    with open('edge.tsv','x') as table,open('contrast.tsv','x') as stats:
        tw = csv.writer(table,delimiter='\t',lineterminator='\n')
        sw = csv.writer(stats,delimiter='\t',lineterminator='\n')
        tw.writerow('level field kpc wide_kms edge_kms shift_fraction max_ray_speed_shift_fraction newton_ref_kms'.split())
        sw.writerow('level field wide_dex edge_dex shift_dex sampling_shift_dex'.split())
        for lev in (19,20,21):
            ref = [a for a in base if int(a['level'])==lev]
            np.testing.assert_allclose([float(a['radius_kpc']) for a in ref],r)
            results = []
            for name in ('wide','plane'):
                cols = columns(f'{name}{lev}.txt',lev,name=='plane')
                acc = radial(cols,2048)
                if name=='wide':
                    check = np.sqrt(acc[:,::16].mean(axis=1)*r[:,None])
                    np.testing.assert_allclose(check,[[float(a[k+'_kms']) for k in ('Newton','QUMOND')] for a in ref],rtol=1e-11)
                results.append(acc)
            a,b = results
            for k,field in enumerate(('Newton','QUMOND')):
                for i,R in enumerate(r):
                    v = np.sqrt([z[i,:,k].mean()*R for z in results])
                    tw.writerow([lev,field,R,*v,v[1]/v[0]-1,np.max(abs(np.sqrt(b[i,:,k]/a[i,:,k])-1)),
                                 ref[i]['Newton_ref_kms'] if k==0 else ''])
                def contrast(z,step):
                    return w@np.log10(z[-3:,::step,k].mean(axis=1))
                ca,cb = [contrast(z,1) for z in results]
                sw.writerow([lev,field,ca,cb,cb-ca,(cb-ca)-(contrast(b,2)-contrast(a,2))])
