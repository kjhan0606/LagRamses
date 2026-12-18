"""Predict the forced L3/L4 hierarchy from particle positions alone."""
from itertools import product
from pathlib import Path
import csv
import numpy as np
import peak_cloud_move as audit

prior=None
total_in=total_out=0
with Path("coverage.tsv").open("x") as f:
    out=csv.writer(f,delimiter="\t",lineterminator="\n")
    out.writerow("step required added released buffered expected_leaves measured_leaves".split())
    for step in range(5,audit.steps):
        motion=audit.state("particle_step",step,26)
        required=np.zeros((8,8,8),dtype=bool)
        for _,x in motion.values():
            # Cloud side 1/16, periodic parent side 1/8.
            left=np.floor(8*x[17:20]-.25).astype(int)
            right=np.ceil(8*x[17:20]+.25).astype(int)
            for point in product(*(range(i,j) for i,j in zip(left,right))):
                required[tuple(k%8 for k in point)]=True
        assert required.sum()==audit.counts[step],(step,required.sum(),audit.counts[step])
        buffered=required.copy()
        for threshold in (1,2,2):
            neighbours=sum(np.roll(buffered.astype(int),i,axis) for axis in range(3) for i in (-1,1))
            buffered|=neighbours>=threshold
        predicted=512+7*buffered.sum()
        measured=int(audit.pub[audit.pub[:,0]==step,2][-1])
        assert measured==predicted,(step,measured,predicted)
        added=released=0
        if prior is not None:
            added=int((required&~prior).sum())
            released=int((prior&~required).sum())
            total_in+=added
            total_out+=released
        out.writerow([step,required.sum(),added,released,buffered.sum(),predicted,measured])
        prior=required
assert total_in and total_out
print("Verified additions and releases",total_in,total_out)
