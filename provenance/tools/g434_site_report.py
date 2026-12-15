"""Classify stellar grids by sensitivity to a rotation of the velocity tensor."""
import sys
import numpy as np
from collections import Counter
import json


def sites(lines):
    for line in lines:
        row=line.split()
        if not row or row[0]!="RAR_SINK_SITE_V1":
            continue
        if len(row)!=18:
            raise ValueError("Incomplete site row")
        step,rank,level,grid,count,accepted=map(int,row[1:7])
        a,d,sx,sy,sz,x,y,z,xy,xz,yz=map(float,row[7:])
        if not np.all(np.isfinite([a,d,sx,sy,sz,x,y,z,xy,xz,yz])) or count<1 or d<=.1:
            raise ValueError("Invalid stellar site")
        C=np.array([[x,xy,xz],[xy,y,yz],[xz,yz,z]])
        eig=np.linalg.eigvalsh(C)
        if eig[0]<-1e-9*max(1,eig[-1]):
            raise ValueError("Invalid covariance")
        if accepted not in (0,1):
            raise ValueError("Invalid decision")
        # Only the stellar criterion at fixed grid membership is considered.
        lo,hi=eig.mean(),eig[-1]
        eps=1e-8
        label=("always" if lo>400+eps else "never" if hi<400-eps else
               "sensitive" if lo<400-eps and hi>400+eps else "boundary")
        mismatch=bool(abs(max(x,y,z)-400)>eps and (max(x,y,z)>400)!=bool(accepted))
        yield label,accepted,mismatch,C


if __name__=="__main__":
    counts=Counter()
    for label,accepted,mismatch,C in sites(sys.stdin):
        counts[label+("_pass" if accepted else "_fail")]+=1
        if mismatch:
            counts["centred_mismatch"]+=1
    print(json.dumps(counts,sort_keys=True))
