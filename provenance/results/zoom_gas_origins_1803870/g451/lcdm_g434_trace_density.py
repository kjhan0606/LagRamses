"""Compare raw L12 gas deficits at matched GRAFIC locations in the Group 434 trace."""
import json
from pathlib import Path
import struct
import sys

import numpy as np


def grid(path,redshift,level=12, *, box_mpc_h=25., omega_m=.315):
    with path.open("rb") as stream:
        start,nx,ny,nz,dx,x,y,z,a,om,ol,h0,ob,end = struct.unpack("<i3i9fi",stream.read(56))
    if start!=48 or end!=48 or min(nx,ny,nz)<=0 or not dx>0:
        raise ValueError("Invalid GRAFIC header")
    np.testing.assert_allclose([a,om,ol,h0,ob,dx],
                               [1/(redshift+1),omega_m,1-omega_m,67.36,.0493017,box_mpc_h/.6736/(2**level)],rtol=2e-6,atol=0)
    origin = np.array([x,y,z])/dx
    offset = np.rint(origin).astype(int)
    np.testing.assert_allclose(origin,offset,atol=.001,rtol=0)
    size = nx*ny*4
    if (np.any(offset<0) or np.any(offset+[nx,ny,nz]>2**level)
            or path.stat().st_size!=56+nz*(size+8)):
        raise ValueError("Invalid GRAFIC footprint")
    data = np.memmap(path,dtype="u1",mode="r")
    markers = np.ndarray((nz,2),dtype="<i4",buffer=data,offset=56,strides=(size+8,size+4))
    if not np.all(markers==size):
        raise ValueError("Invalid GRAFIC record markers")
    array = np.ndarray((nz,ny,nx),dtype="<f4",buffer=data,offset=60,strides=(size+8,nx*4,4))
    return array,offset


def traced(mask,density,offset,cells,width=16):
    if mask.shape!=density.shape or len(np.unique(cells,axis=0))!=len(cells):
        raise ValueError("Mismatched arrays or duplicate trace cells")
    values = np.empty((len(cells),width**3),dtype=np.float64)
    for i,start in enumerate(cells*width-offset):
        if np.any(start<0) or np.any(start+width>mask.shape[::-1]):
            raise ValueError("Trace outside finest rectangle")
        selector = tuple(slice(v,v+width) for v in start[::-1])
        if not np.all(mask[selector]==1):
            raise ValueError("Incomplete refinement inside trace")
        values[i] = density[selector].ravel()
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite traced gas density")
    return values


def compare(old,new):
    if old.shape!=new.shape:
        raise ValueError("Unmatched samples")
    report = {"traced_children":old.size}
    for epoch,delta in (("z49",old),("z99",new)):
        low = delta < -.9
        deficit = np.maximum(-.9-delta,0.).sum()
        report[epoch] = dict(min_delta=float(delta.min()),nonpositive=int((delta<=-1).sum()),
                             below_floor=int(low.sum()),affected_parent_cells=int(low.any(axis=1).sum()),
                             deficit_background_cells=float(deficit),
                             deficit_over_trace_background=float(deficit/delta.size))
    for label,prior,later in (("floor",old<-.9,new<-.9),("nonpositive",old<=-1,new<=-1)):
        report[label+"_transitions"] = dict(resolved=int((prior & ~later).sum()),
                                            persistent=int((prior & later).sum()),
                                            new=int((~prior & later).sum()))
    return report


def main(source,root):
    cells = np.floor(np.loadtxt(root/"g434/points.txt")*256).astype(int)
    if cells.shape!=(2196,3) or np.any((cells<0)|(cells>=256)):
        raise ValueError("Invalid Group 434 parent trace")
    arrays = []
    registration = None
    for directory,z in ((source,49),(root,99)):
        info = json.loads((root/f"geometry_z{z}.json").read_text())
        shift = np.asarray(info["domain_shift_base_cells_xyz"],dtype=int)
        finest = directory/"ics/level_012"
        mask,origin = grid(finest/"ic_refmap",z)
        delta,offset = grid(finest/"ic_deltab",z)
        np.testing.assert_array_equal(origin,offset)
        key = (shift.tolist(),origin.tolist(),mask.shape)
        if registration is not None and registration!=key:
            raise ValueError("Registration changed between epochs")
        registration = key
        arrays.append(traced(mask,delta,origin,(cells+shift)%256))
    report = compare(*arrays)
    report.update(domain_shift_xyz=shift.tolist(),origin_xyz=origin.tolist(),
                  scope="Raw traced GRAFIC children only, before RAMSES initialization")
    with (root/"trace_density.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
