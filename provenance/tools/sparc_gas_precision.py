"""Independent stellar and gas mass scale errors on fixed, preselected triplets."""
import sys,csv
from itertools import product
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from sparc_cross_pairs import write_csv,BULGE_ML,KPC_M


def extract(z,name,radii):
    file,=[f for f in z.namelist() if Path(f).name==name+"_rotmod.dat"]
    with z.open(file) as f:
        data=np.loadtxt(f,usecols=(0,3,4,5))
    r=np.array(list(map(float,radii.split("_"))))
    rows=data[np.searchsorted(data[:,0],r)]
    np.testing.assert_array_equal(rows[:,0],r)
    return rows[:,1:].T*abs(rows[:,1:].T)*1.e6/(r*KPC_M)


def bounds(a,b,h,u):
    def extrema(x):
        v=np.array([[1+s*u,.5+t*h,BULGE_ML] for s,t in product((-1,1),repeat=2)])
        acc=v@x
        assert acc.min()>0
        f=v[:,0]*x[0,1]/acc[:,1]
        return acc.min(0),acc.max(0),min(f),max(f)
    l,m,p,q=extrema(a)
    x,y,r,s=extrema(b)
    gap=np.log10(np.maximum(y/l,m/x)).max()
    df=max(0.,r-q,p-s)
    return gap,df,gap<=.1 and df>=.5


def main(path,out):
    with open("prior.csv") as f:
        selected=[s for s in csv.DictReader(f) if float(s["tol"])==.1 and int(s["spacing"])==15
                  and float(s["halfwidth"])>=.05 and "UGCA442" not in (s["a"],s["b"])]
    assert len(selected)==2
    rows=[]
    with ZipFile(path/"Rotmod_LTG_official.zip") as z:
        for s in selected:
            a,b=[extract(z,s[k],s["r"+k]) for k in ("a","b")]
            gap,df,ok=bounds(a,b,float(s["halfwidth"]),0.)
            np.testing.assert_allclose([gap,df],[float(s["worst_dex"]),float(s["gas_floor"])],atol=1e-11,rtol=0)
            for h in (0.,.025,.05):
                lo,hi=0.,.5
                assert bounds(a,b,h,lo)[2] and not bounds(a,b,h,hi)[2]
                for _ in range(40):
                    mid=(lo+hi)/2
                    if bounds(a,b,h,mid)[2]:
                        lo=mid
                    else:
                        hi=mid
                for u in (0.,lo,.05,.1):
                    gap,df,ok=bounds(a,b,h,u)
                    rows.append(dict(a=s["a"],b=s["b"],ml_halfwidth=h,gas_halfwidth=u,
                                     gas_limit=lo,worst_gap=gap,gas_floor=df,passes=ok))
    out.mkdir()
    write_csv(out/"sensitivity.csv",rows)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
