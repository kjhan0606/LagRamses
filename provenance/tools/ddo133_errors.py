"""Compare unblurred six-ring predictions with the released circular speed error scale."""
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np
from scipy.special import ndtr, ndtri
from ddo133_baryon_inputs import TABLE_SHA256, sha256
from ddo133_response import data, R, SOURCES, COLUMNS, ALL, MESHES, write_csv


def errors(path):
    if sha256(path)!=TABLE_SHA256:
        raise ValueError("Archive mismatch")
    with ZipFile(path) as z, z.open("finalrot/ddo133_onlinetab.txt") as f:
        header = [next(f).decode().split() for _ in range(5)]
        if header[-1][1:9]!=['R["]','R[kpc]','Vr[km/s]','err_Vr','Va[km/s]','err_Va','Vc[km/s]','err_Vc']:
            raise ValueError("Unexpected columns")
        r,s = np.loadtxt(f,usecols=(0,7),unpack=True)
    np.testing.assert_array_equal(r,np.arange(11,166,11))
    np.testing.assert_array_equal(r[-6:],R)
    if not np.all(np.isfinite(s[-6:])&(s[-6:]>0)):
        raise ValueError("Missing uncertainty")
    return s[-6:]


def measures(y,c):
    w = np.linalg.inv(np.linalg.cholesky(c))
    x = np.column_stack([np.ones(6),np.log(R/R[0])])
    q = np.linalg.qr(w@x,mode="complete")[0]
    z = y@w.T@q
    for k,label in enumerate(("full","offset","shape")):
        d = np.linalg.norm(z[:,k:],axis=1)
        beta = np.linalg.lstsq(w@x[:,:k],w@y.T,rcond=None)[0]
        residual = y-beta.T@x[:,:k].T
        alt = np.sqrt(np.sum(residual*np.linalg.solve(c,residual.T).T,axis=1))
        np.testing.assert_allclose(d,alt,atol=1.e-11,rtol=1.e-10)
        yield label,d


def run(root,job,archive,out):
    s = errors(archive)
    fields,_ = data(root,job)
    rows = []
    for mesh in MESHES:
        v = fields[mesh,"assigned"][:,ALL.index("point"),0]
        for halo,cols in COLUMNS.items():
            for mode in ("iorio0","matched","free"):
                ids = np.arange(48)
                if mode=="iorio0":
                    ids = np.array([i for i,p in enumerate(SOURCES) if p[1:3]==("iorio",0)])
                qi,hi,h = np.indices((len(ids),len(ids),9)).reshape(3,-1)
                if mode!="free":
                    use = qi==hi
                    qi,hi,h = qi[use],hi[use],h[use]
                qi,hi = ids[qi],ids[hi]
                y = v[qi,0]-v[hi,cols.start+h]
                if len(y)!={"iorio0":108,"matched":432,"free":20736}[mode]:
                    raise ValueError("Missing pairs")
                for rho in (0.,.5,.9):
                    c = np.outer(s,s)*rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
                    for label,d in measures(y,c):
                        i = d.argmin()
                        rows.append(dict(mesh=mesh,halo=halo,mode=mode,rho=rho,metric=label,
                                         pairs=len(y),q=qi[i],h=hi[i],offset=h[i],minimum=d[i],
                                         p_min=ndtr(d[i]/2),p_median=ndtr(np.median(d)/2),
                                         p_max=ndtr(d.max()/2),n90=int((d>=2*ndtri(.9)).sum()),
                                         error_factor90=d[i]/(2*ndtri(.9))))
    out.mkdir()
    write_csv(out/"errors.csv",[dict(radius_arcsec=r,err_Vc_kms=a) for r,a in zip(R,s)])
    write_csv(out/"power.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]),Path(sys.argv[4]))
