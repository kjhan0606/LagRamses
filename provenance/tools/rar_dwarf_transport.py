"""Manufactured periodic lattice shear for an end-to-end GRAFIC ID test."""
import json
from pathlib import Path
import struct
import sys

import h5py
import numpy as np
from scipy.io import FortranFile
from rar_dwarf_ids import decode, write_ids

N = 32
ROOT = Path("ic")


def stage(source):
    ROOT.mkdir()
    with FortranFile(source, "r") as f:
        header = f.read_record("u1").tobytes()
    nx, ny, nz, dx, *rest = struct.unpack("<3i9f", header)
    assert (nx,ny,nz) == (512,)*3 and rest[:3] == [0.]*3
    h = struct.pack("<3i9f",N,N,N,dx*512/N,*rest)
    # A bijection: y and z translate, then each original y row has a fixed x shift.
    y = np.indices((N,N))[0]
    fields = dict(ic_deltab=0,ic_poscx=3+y%3,ic_poscy=-5,ic_poscz=7,
                  ic_velcx=0,ic_velcy=0,ic_velcz=0)
    for name, val in fields.items():
        plane = np.broadcast_to(val,(N,N)).astype("<f4")*(25./N)
        with FortranFile(ROOT/name,"w") as f:
            f.write_record(np.frombuffer(h,"u1"))
            for _ in range(N):
                f.write_record(plane)
    write_ids(ROOT/"ic_poscx",ROOT/"ic_particle_ids",N)


def audit(snapshot):
    with h5py.File(snapshot,"r") as f:
        a = float(np.asarray(f["header"].attrs["aexp"]).item())
        assert .02001 <= a < .03
        p = f["particles"]
        ids = p["identity"][:]
        np.testing.assert_array_equal(np.sort(ids),np.arange(1,N**3+1))
        assert np.all(p["mass"][:]==1./N**3) and np.all(p["ptypep"][:]==0)
        xyz = np.column_stack([p[f"x_{i}"][:] for i in (1,2,3)])
    x,y,z = decode(ids,N)
    expected = np.column_stack([x+3+y%3,y-5,z+7])%N
    np.testing.assert_array_equal(np.floor(xyz*N),expected)
    error = abs(xyz*N-(expected+.5)).max()
    assert error < 1e-5
    swaps = np.count_nonzero((x<N//2)!=(expected[:,0]<N//2))
    print(json.dumps(dict(aexp=a,checked=len(ids),max_cell_error=float(error),
        x_midplane_or_wrap=int(swaps),periodic_crossings_by_axis=[
        int((x+3+y%3>=N).sum()),int((y<5).sum()),int((z+7>=N).sum())]),indent=2))


if __name__ == "__main__":
    {"stage":stage,"audit":audit}[sys.argv[1]](Path(sys.argv[2]))
