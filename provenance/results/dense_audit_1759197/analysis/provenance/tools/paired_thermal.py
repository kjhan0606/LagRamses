"""Trace thermal loss on the coarse leaves in the deliberate LCDM failure replay."""
from pathlib import Path
import csv
import json
import numpy as np

from paired_first_step import log_check
from paired_step_inventory import verify

TAGS=("entry","pre_transport","post_transport","post_gravity","post_sync")


def read(folder,expected_rows):
    b=np.fromfile(folder/"run/thermal.bin",dtype="<f8").reshape(-1,4033,4)
    if len(b)!=expected_rows or not np.isfinite(b).all():
        raise ValueError("Incomplete diagnostic")
    np.testing.assert_array_equal(b[:,0,0],np.arange(len(b))//5)
    np.testing.assert_array_equal(b[:,0,1],np.arange(len(b))%5)
    i=np.arange(4096)
    xyz=(i[:,None]//np.array([1,16,256]))%16
    use=~np.all((xyz>=6)&(xyz<10),axis=1)
    sample=b[:,1:]
    v=np.take_along_axis(sample,sample[:,:,0].argsort(axis=1)[:,:,None],axis=1)
    np.testing.assert_array_equal(v[:,:,0],np.tile(i[use],(len(v),1)))
    if (v[:,:,1]<=0).any():
        raise ValueError("Negative gas density")
    np.testing.assert_array_equal(v[4:145:5],v[5:146:5])
    hdr=b[:145,0].reshape(29,5,4)
    return hdr,v[:145].reshape(29,5,4032,4),xyz[use]


def main():
    log=Path("flat/run/run.log").read_text()
    log_check(log,"lcdm",steps=29)
    verify(log,Path("flat"),"lcdm",steps=29)
    bad=Path("minmod/run/run.log").read_text()
    if "nonpositive thermal energy" not in bad or bad.count("*** DIAG")!=2:
        raise ValueError("Unexpected failure")
    h,mm,coord=read(Path("minmod"),146)
    other,flat,coords=read(Path("flat"),147)
    np.testing.assert_array_equal(coords,coord)
    np.testing.assert_allclose(h,other,atol=1.e-12,rtol=0)
    np.testing.assert_array_equal(mm[0,0],flat[0,0])
    failures=np.argwhere(mm[:,:,:,2]-mm[:,:,:,3]<=0.)
    if len(failures)==0:
        raise ValueError("No negative thermal cell")
    j=int(failures[0,2])
    np.testing.assert_array_equal(failures,[[28,k,j] for k in (2,3,4)])
    report=dict(xyz=coord[j].tolist(),update=29,first_negative=TAGS[2],
                scale_factor=float(h[-1,2,2]),redshift=float(1/h[-1,2,2]-1))
    rows=[]
    for name,v in (("minmod",mm),("flat",flat)):
        thermal=v[:,:,:,2]-v[:,:,:,3]
        if name=="flat" and np.any(thermal<=0):
            raise ValueError("Nonpositive thermal energy in flat reconstruction")
        dk=np.diff(thermal,axis=1)
        global_kick=float(np.max(abs(dk[:,[0,2,3],:])))
        if global_kick>1.e-19:
            raise ValueError("Thermal energy change during a gravity-only operation")
        report[name]=dict(thermal_first=float(thermal[0,0,j]),
                          last_update=thermal[-1,:,j].tolist(),
                          net_by_stage=dk[:,:,j].sum(axis=0).tolist(),
                          max_abs_kick_change=global_kick,
                          transport_drop_count=int(np.sum(dk[:,1,j]<0)),
                          minimum=float(thermal.min()))
        for step in range(29):
            for k,label in enumerate(TAGS):
                row=v[step,k,j]
                rows.append(dict(method=name,update=step+1,stage=label,a=h[step,k,2],
                                 density=row[1],total=row[2],kinetic=row[3],thermal=thermal[step,k,j]))
    with open("cell.csv","x") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with open("budget.json","x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__=="__main__":
    main()
