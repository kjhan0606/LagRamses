"""Exact broad-bend cost under changes in the DDO 133 baryon map."""
from pathlib import Path
import sys
import numpy as np
from ddo133_bendmesh import exact_shape, R, M_PER_KPC, write_csv
from ddo133_shellbound import inputs, solve


def main(base,out):
    rows=[]
    use=R>1
    r=R[use]
    for key,g,q in inputs(base):
        b,y=(x[use]*M_PER_KPC/1e6 for x in (g,q))
        assert np.all(y>0)
        floor=solve(r,b*r,np.sqrt(y*r),True)[0]
        if floor==0:
            lo=hi=0.
        else:
            lo,hi,w=exact_shape(r,b,y)
        rows.append(dict(**key,speed_floor=floor,lower=lo,upper=hi))
    assert len(rows)==153
    out.mkdir()
    write_csv(out/"limits.csv",rows)
    for name,subset in (("views",[x for x in rows if x["view"]>=0]),
                        ("fine",[x for x in rows if x["view"]<0 and x["mesh"]=="fine"])):
        print(name,len(subset))
        for cutoff in (0,.02,.05,.10,.20,.50,1.):
            yes=sum(x["upper"] is not None and x["upper"]<=cutoff for x in subset)
            no=sum(x["lower"]>cutoff for x in subset)
            print(cutoff,yes,no,len(subset)-yes-no)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
