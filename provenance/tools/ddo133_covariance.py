"""Conditional beam noise and harmonic leakage in the six outer DDO 133 rings."""
from itertools import product
from pathlib import Path
import json
import sys
import numpy as np
from scipy.special import ndtri

from ddo133_weights import (radio, LIGHT, SkyCoord, CENTER, axes, INCLINATION_DEG,
                             positions, covariances, beam_weights, rays, harmonic, ANGLES, SINE)
from ddo133_response import data, R, CASES, SOURCES, COLUMNS, ALL, MESHES, write_csv, read_rows
from ddo133_velocity import KPC


def fit(y, response, covariance, bounds):
    """Project out constant and slope, then solve each box problem on all faces."""
    w = np.linalg.inv(np.linalg.cholesky(covariance))
    basis = np.column_stack([np.ones_like(R),np.log(R)])
    p = np.linalg.qr(w@basis,mode="complete")[0][:,2:].T@w
    np.testing.assert_allclose(p@basis,0.,atol=1.e-11)
    np.testing.assert_allclose(p@covariance@p.T,np.eye(4),atol=1.e-11)
    z,b = y@p.T, response@p.T
    best = np.full(len(z),np.inf)
    coeff = np.zeros((len(z),len(b)))
    for face in product(*[(-1,0,1) if a else (1,) for a in bounds]):
        fixed = np.array(face)*bounds
        free = np.array(face)==0
        a = np.tile(fixed.astype(float),(len(z),1))
        if free.any():
            a[:,free] = np.linalg.lstsq(b[free].T,-(z+fixed@b).T,rcond=None)[0].T
        d = np.linalg.norm(z+a@b,axis=1)
        ok = (d<best)&(abs(a)<=bounds+1.e-10).all(axis=1)
        best[ok],coeff[ok] = d[ok],a[ok]
    if not np.isfinite(best).all():
        raise ValueError("Missing optimum")
    return best,coeff


def kernels(xy,flux,cov):
    weight,ok = beam_weights(xy.T,flux,rays(),cov,cutoff=5.)
    if not ok.all():
        raise ValueError("Missing tracer")
    t = (harmonic(ANGLES)@weight).toarray()
    np.testing.assert_allclose(t.sum(axis=1),0.,atol=1.e-12)
    c = t@t.T
    scale = np.sqrt(np.diag(c))
    corr = c/np.outer(scale,scale)
    r = np.hypot(*xy)*KPC
    phi = np.arctan2(xy[1],xy[0])
    modes = np.stack([np.cos(phi)*(r<1.78),np.cos(phi)*((r>=1.78)&(r<1.85)),
                      np.cos(3*phi),np.sin(3*phi)])
    return corr,scale,SINE*modes@t.T


def run(root,job,images,out):
    fields,witness = data(root,job)
    old = read_rows(Path("provenance/results/ddo133_contrast_1753646/products/summary.csv"))
    sky,flux,_,_ = radio(images,"robust")
    mask = flux>0
    p3 = SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    rows,matrices = [],[]
    for beam in ("robust","natural","extra"):
        records = {}
        for origin,pa in CASES:
            rot = axes(INCLINATION_DEG,pa)
            xy = positions(sky[mask],p3 if origin=="p3" else CENTER,rot)
            corr,scale,op = kernels(xy,flux[mask],covariances(rot)[beam])
            for k,r in enumerate(R):
                item = dict(beam=beam,origin=origin,pa=pa,ring=r,scale=scale[k],
                            core=op[0,k],shell=op[1,k],cos3=op[2,k],sin3=op[3,k])
                matrices.append(dict(**item,**{f"rho{int(x)}":v for x,v in zip(R,corr[k])}))
                for j,cut in enumerate((1.78,1.85)):
                    ref, = [float(a["inner_response"]) for a in witness if a["beam"]==beam and
                            a["origin"]==origin and int(a["pa"])==pa and float(a["ring"])==r
                            and float(a["cut_kpc"])==cut]
                    np.testing.assert_allclose(op[:j+1,k].sum(),ref,atol=1.e-12)
            ids = np.array([i for i,s in enumerate(SOURCES) if s[1:3]==(origin,pa)])
            for family,cols in COLUMNS.items():
                v = np.stack([fields[m,"assigned"][ids,ALL.index(beam),0] for m in MESHES])
                y = (v[:,:,:1]-v[:,:,cols]).reshape(-1,6)
                for name,c in (("iid",np.eye(6)),("beam",corr)):
                    prev = np.inf
                    for bound in (0.,1.,5.,10.):
                        d,a = fit(y,op,c,np.array([5.,5.,bound,bound]))
                        if (d>prev+1.e-10).any():
                            raise ValueError("Non-nested solutions")
                        prev = d
                        for k,mesh in enumerate(MESHES):
                            key = (mesh,family,name,bound)
                            for i,src in enumerate(ids):
                                for h in range(9):
                                    idx = (k*len(ids)+i)*9+h
                                    records.setdefault(key,[]).append((d[idx],src,h,*a[idx]))
        for (mesh,family,name,bound),cases in records.items():
            if len(cases)!=432:
                raise ValueError("Missing pairs")
            dist,src,h,*amp = min(cases)
            if name=="iid" and bound==0:
                ref, = [float(r["distance"]) for r in old if r["beam"]==beam and
                        r["halo"]==family and r["mesh"]==mesh and float(r["limit"])==5.]
                np.testing.assert_allclose(dist,ref,atol=1.e-11,rtol=0.)
            v = np.array([x[0] for x in cases])
            rows.append(dict(beam=beam,mesh=mesh,halo=family,noise=name,bound=bound,
                             distance=dist,s90=dist/(2*ndtri(.9)),median=np.median(v),
                             zero=int((v<1.e-10).sum()),source=src,offset=h,
                             core=amp[0],shell=amp[1],cos3=amp[2],sin3=amp[3]))
    out.mkdir()
    write_csv(out/"summary.csv",rows)
    write_csv(out/"kernels.csv",matrices)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]),Path(sys.argv[4]))
