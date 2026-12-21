"""Create separate GRAFIC mass fractions for gas originating in the exact r3 trace."""
import csv
import gzip
import json
from pathlib import Path
import shutil
import struct
import sys

import numpy as np
from lcdm_g434_trace_density import grid


def write_field(path, template, shape, origin, cells, level):
    width = 2**(level-8)
    # origins and cells use x,y,z. The Fortran records are contiguous along x.
    nx,ny,nz = shape[::-1]
    start = cells*width-origin
    assert np.all(start>=0) and np.all(start+width<=np.array([nx,ny,nz]))
    marker = struct.pack("<i",4*nx*ny)
    planes = np.zeros((ny,nx),dtype="<f4")
    with path.open("xb") as out, template.open("rb") as handle:
        out.write(handle.read(56))
        for z in range(nz):
            active = start[(start[:,2]<=z)&(z<start[:,2]+width)]
            out.write(marker)
            if len(active):
                planes.fill(0)
                for x,y,_ in active:
                    planes[y:y+width,x:x+width] = 1.
                # Preserve standard record sizes while keeping empty rows sparse.
                lo, hi = active[:,1].min(),active[:,1].max()+width
                out.seek(4*nx*int(lo),1)
                out.write(planes[lo:hi].tobytes())
                out.seek(4*nx*int(ny-hi),1)
            else:
                out.seek(4*nx*ny,1)
            out.write(marker)


def verify(path, mask, origin, cells, level, omega, density_path, expected):
    field, offset = grid(path,99,level,omega_m=omega)
    np.testing.assert_array_equal(offset,origin)
    assert field.shape==mask.shape
    if level==12:
        density, density_origin=grid(density_path,99,level,omega_m=omega)
        assert density.shape==field.shape and np.array_equal(origin,density_origin)
    lookup=np.full((256,)*3,-1,dtype=np.int32)
    lookup[tuple(cells.T)] = np.arange(len(cells))
    counts=np.zeros(len(cells),dtype=np.int64)
    masses=np.zeros(len(cells))
    for z,plane in enumerate(field):
        assert np.all((plane==0)|(plane==1))
        y,x=np.nonzero(plane)
        if not x.size:
            continue
        assert np.all(mask[z,y,x]==1)
        indices=(np.column_stack((x,y,np.full_like(x,z)))+offset)>>(level-8)
        ids=lookup[tuple(indices.T)]
        assert np.all(ids>=0)
        counts+=np.bincount(ids,minlength=len(cells))
        if level==12:
            rho=1.+density[z,y,x].astype(float)
            assert np.all(rho>=.1)
            masses+=np.bincount(ids,weights=rho,minlength=len(cells))/8.**level
    np.testing.assert_array_equal(counts,np.full(len(cells),8**(level-8)))
    report=dict(level=level,marked_cells=int(counts.sum()),bytes=path.stat().st_size,
                allocated_bytes=path.stat().st_blocks*512)
    if level==12:
        np.testing.assert_allclose(masses,expected,rtol=1.e-12,atol=0)
        report.update(gas_mass_over_box_baryons=float(masses.sum()),
                      max_relative_parent_mass_error=float(np.max(abs(masses/expected-1))))
    return report


def main(group):
    info=json.loads(Path("summary.json").read_text())
    assert info["group"]==group and info["epoch_redshift"]==99
    seed=Path(info["seed"])
    with gzip.open("origins.csv.gz","rt") as stream:
        rows=list(csv.DictReader(stream))
    cells=np.array([[int(row["zoom_i"+axis]) for axis in "xyz"] for row in rows])
    assert len(np.unique(cells,axis=0))==len(rows)==info["r3_cells"]
    assert len({row["parent_dm_id"] for row in rows})==len(rows)
    plan=sum((seed/model/"ics"/f"level_{level:03}"/"ic_refmap").stat().st_size
             for model in "lq" for level in range(8,13))
    if shutil.disk_usage(".").free < plan+2*1024**3:
        raise OSError("Insufficient space for two complete GRAFIC hierarchies")
    report=dict(group=group,seed=str(seed),max_logical_bytes=plan)
    for model,name,omega in [("l","lcdm",.315),("q","qumond",.0493017)]:
        expected=np.array([float(r[name+"_mass_over_box_baryons"]) for r in rows])
        report[model]=[]
        for level in range(8,13):
            folder=seed/model/"ics"/f"level_{level:03}"
            template=folder/"ic_refmap"
            mask,origin=grid(template,99,level,omega_m=omega)
            out=Path(model,f"ic{level}","ic_origin")
            out.parent.mkdir(parents=True)
            write_field(out,template,mask.shape,origin,cells,level)
            report[model].append(verify(out,mask,origin,cells,level,omega,folder/"ic_deltab",expected))
    return report


if __name__=="__main__":
    print(json.dumps(main(sys.argv[1]),indent=2,allow_nan=False))
