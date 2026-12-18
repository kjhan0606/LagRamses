"""Compare the same disc across a deliberately displaced last refinement boundary."""
import csv
import numpy as np

box = 100000/.6736
edge = 2*box/2**17
r = np.array([.6,1.,1.4,1.77,2.18,2.57])
x = np.log10(r[-3:])
f = (x[1]-x[0])/(x[2]-x[0])
w = np.array([f-1,1,-f])
with open('curves.tsv') as stream:
    base = list(csv.DictReader(stream,delimiter='\t'))
assert len(base)==18 and r[-2]<edge<r[-1]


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


def radial(cols,count):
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


with open("contrast.tsv") as stream:
    shifts = {(int(z["level"]),z["field"]):float(z["shift_dex"]) for z in csv.DictReader(stream,delimiter="\t")}
# Compare each leaf with the same cell on an independently solved disc
# at the corresponding resolution. Never treat the splice as a Poisson solution.
with open('decomposition.tsv','x') as out:
    sw = csv.writer(out,delimiter='\t',lineterminator='\n')
    sw.writerow('level field total_dex resolution_dex interface_dex peak_interface_speed_fraction fine_face_fraction coarse_face_fraction'.split())
    for lev in (20,21):
        wide = columns(f'wide{lev}.txt',lev,False)
        coarse = columns(f'wide{lev-1}.txt',lev-1,False)
        actual = columns(f'plane{lev}.txt',lev,True)
        reference = {c[0]:c for c in wide[1]+coarse[1]}
        splice = []
        face = {True:[],False:[]}
        for xx,h,y,grad in actual[1]:
            x0,h0,yy,v = reference[xx]
            assert x0==xx and h0==h
            splice.append((x0,h0,yy,v))
            if not np.isclose(abs(abs(xx)-edge),h/2):
                continue
            use = abs(y)<1.6
            ii = np.searchsorted(yy,y[use])
            np.testing.assert_allclose(yy[ii],y[use])
            vec = np.column_stack((np.full(use.sum(),xx),y[use]))
            a,b = [np.einsum('nij,nj->ni',z.reshape(-1,2,2),vec) for z in (grad[use],v[ii])]
            assert np.all(a>0) and np.all(b>0)
            face[abs(xx)<edge].append(abs(np.sqrt(a/b)-1))
        peak = [np.vstack(face[key]).max(axis=0) for key in (True,False)]
        base,joined,mixed = [radial(z,2048) for z in (wide,(actual[0],splice),actual)]
        for k,name in enumerate(('Newton','QUMOND')):
            a,b,c = [w@np.log10(z[-3:,:,k].mean(axis=1)) for z in (base,joined,mixed)]
            np.testing.assert_allclose(c-a,shifts[lev,name],atol=1e-13,rtol=0)
            np.testing.assert_allclose(c-a,(b-a)+(c-b),atol=1e-14)
            sw.writerow([lev,name,c-a,b-a,c-b,np.max(abs(np.sqrt(mixed[-3:,:,k]/joined[-3:,:,k])-1)),
                         peak[0][k],peak[1][k]])
