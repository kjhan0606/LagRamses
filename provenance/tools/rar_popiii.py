"""Offline, restricted-IMF Pop III sensitivity. No runtime table export."""
from collections import defaultdict
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

TRACKED="H He C N O Ne Mg Si S Ca Fe".split()
ROOT=Path(__file__).resolve().parents[2]
CONFIG=ROOT/"simulation/snrt/config/g2_heger_woosley2010_popiii_candidate_contract_v1.json"
# Schaerer (2002), Table 4, non-mass-losing tracks, Myr.
M=[9,15,25,40,60,80,120]
T=[20.22,10.40,6.459,3.864,3.464,3.012,2.521]


def inverse(age):
    if not math.isfinite(age) or age<0:
        raise ValueError("Invalid age")
    if age==0:
        return 100.
    return float(np.clip(np.exp(np.interp(np.log(age),np.log(T[::-1]),np.log(M[::-1]))),10,100))


def load(path):
    contract=json.loads(CONFIG.read_text())
    grid=contract["source_grid"]
    sha=hashlib.sha256(path.read_bytes()).hexdigest()
    if sha!=contract["source"]["files"]["table8.dat.gz"]["sha256"]:
        raise ValueError("Unexpected Table 8 digest")
    data=defaultdict(lambda:defaultdict(lambda:defaultdict(float)))
    with gzip.open(path,"rt",encoding="ascii") as f:
        for n,line in enumerate(f,1):
            m,e,cut,mix,iso,value=line.split()
            element=re.fullmatch(r"([A-Z][a-z]?)\d+",iso)[1]
            data[cut,float(e),float(mix)][float(m)][element]+=float(value)
    expected={(c,e,mix) for c in ["S4","Ye"] for e,mix in itertools.product(
        grid[c.lower()+"_kinetic_energy_bethe"],grid["mixing_normalized_to_he_core"])}
    if set(data)!=expected or n!=grid["record_count"]:
        raise ValueError("Source coordinate mismatch")
    masses=np.array(grid["zams_masses_msun"])
    arrays={}
    for key,rows in data.items():
        if sorted(rows)!=list(masses):
            raise ValueError("Incomplete mass grid")
        values=[]
        for m in masses:
            row=rows[m]
            if not set(TRACKED)<=row.keys() or min(row.values())<0 or math.fsum(row.values())>m:
                raise ValueError("Invalid elemental budget")
            values.append([row[k] for k in TRACKED]+[math.fsum(v for k,v in row.items() if k not in TRACKED)])
        arrays[key]=np.array(values)
    return sha,masses,arrays


def power(a,b,q):
    return (b**(q+1)-a**(q+1))/(q+1)


def cumulative(m,y,age,energy,start=0.):
    # Exact integral of each piecewise-linear gross yield times dN/dM.
    q=-2.35
    norm=power(10.,100.,q+1)
    if start>age:
        raise ValueError("Reversed interval")
    b=np.minimum(m[1:],inverse(start))
    a=np.minimum(b,np.maximum(m[:-1],inverse(age)))
    count=power(a,b,q)/norm
    mass=power(a,b,q+1)/norm
    right=(mass-m[:-1]*count)/np.diff(m)
    left=count-right
    if min(left.min(),right.min()) < -1.e-14:
        raise ValueError("Negative interpolation weight")
    result=left@y[:-1]+right@y[1:]
    gas=math.fsum(result)
    if gas>mass.sum()+1.e-14 or min(result)<-1.e-14:
        raise ValueError("Nonphysical cumulative ejecta")
    return dict(age_Myr=age,turnoff_Msun=inverse(age),events=count.sum(),kinetic_erg=energy*1.e51*count.sum(),
                listed_gas=gas,listed_Z=math.fsum(result[2:]),outside_interval=1.-mass.sum(),
                inferred_unreturned=mass.sum()-gas,**dict(zip(TRACKED+["other_metals"],result)))


def evaluate(path,log):
    sha,m,arrays=load(path)
    with gzip.open(log,"rt") as f:
        clock=[float(r[1]) for line in f if (r:=re.search(r"RAR_FRW_CLOCK\] level=4 .*? seconds=\s*(\S+)",line))]
    if len(clock)!=2 or not 0<clock[1]<1.e15:
        raise ValueError("Unexpected thermal intervals")
    interval=clock[1]/31557600.e6
    ages=sorted([0.,2.,3.,5.,interval,10.,15.,20.,40.])
    summary=[]
    for key,y in sorted(arrays.items()):
        cut,e,mix=key
        rows=[cumulative(m,y,t,e) for t in ages]
        pieces=[cumulative(m,y,end,e,start) for start,end in zip(ages,ages[1:])]
        for col in [*TRACKED,"other_metals","events","listed_gas","listed_Z","kinetic_erg","inferred_unreturned"]:
            if not math.isclose(math.fsum(r[col] for r in pieces),rows[-1][col],rel_tol=1.e-11,abs_tol=1.e-18):
                raise ValueError("Interval mismatch "+col)
            if min(np.diff([r[col] for r in rows])) < -1.e-13:
                raise ValueError("Nonmonotone "+col)
        for r in rows:
            if abs(r["listed_gas"]+r["outside_interval"]+r["inferred_unreturned"]-1.)>1.e-13:
                raise ValueError("Mass budget")
        if rows[1]["events"] or rows[-1]!=dict(rows[-2],age_Myr=40.):
            raise ValueError("Delay limits")
        summary.append(dict(cut=cut,B=e,mix=mix,final=rows[-1],at_fixture_interval=rows[ages.index(interval)]))
        if key==("S4",1.2,0.):
            benchmark=rows
    print(json.dumps(dict(scope="offline only, per initial solar mass over 10-100 Msun, Salpeter",
        table_sha256=sha,clock_seconds=clock[1],benchmark_S4_1p2B_unmixed=benchmark,
        variants=summary),indent=2,allow_nan=False))


if __name__=="__main__":
    evaluate(Path(sys.argv[1]),Path(sys.argv[2]))
