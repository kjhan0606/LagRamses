"""Replay thermal integrals and Fourier changes using NumPy alone, with no IC files."""
from pathlib import Path
import csv
import json
import numpy as np


def check(actual, *expected):
    np.testing.assert_allclose(actual, list(map(float,expected)), rtol=2.e-10, atol=5.e-13)


def modes(data):
    density = data[9:].reshape(16,16,16)
    contrast = density / np.mean(density) - 1.
    values = np.fft.rfftn(contrast) / contrast.size
    values[:,:,1:-1] *= np.sqrt(2.)
    return values


def replay(path):
    stats = json.loads((path/"audit.json").read_text())
    with (path/"growth.csv").open() as f:
        rows = list(csv.DictReader(f))
    with (path/"vectors.csv").open() as f:
        shifts = list(csv.DictReader(f))
    k = np.arange(-8,8)
    k2 = np.fft.ifftshift(k*k)
    j2 = k2[:,None,None]+k2[None,:,None]+k2[None,None,:9]
    all_modes = (j2>0)&(j2<=49)
    if np.sum(all_modes) + np.sum(all_modes[:,:,1:]) != 1418:
        raise ValueError("Wrong band")
    fields = {}
    for row in rows:
        grid,case,z = row["grid"],row["case"],float(row["z"])
        label = grid+"_"+case
        ref = stats[label]
        with np.load(path/"compact"/(label+".npz"),allow_pickle=False) as data:
            h, g, end = (data[k] for k in ("phase","gas","endpoint"))
        if h.shape!=(ref["steps"],5,2,9) or np.any(h[:,[0,1,3,4],:,7]<=0):
            raise ValueError("Incomplete or nonpositive gas record")
        negative = np.flatnonzero(h[:,2,:,7].min(1)<=0)
        if (negative[0]+1 if negative.size else None)!=ref["first_precommit_nonpositive_update"]:
            raise ValueError("Precommit sign mismatch")
        u = np.r_[h[:,0,:,5].sum(1),end[:,5].sum()]
        initial_E = h[0,0,:,4].sum()
        # Difference within each AMR level before adding both levels.
        corr = np.r_[0.,np.cumsum((h[:,3,:,5]-h[:,2,:,5]).sum(1))]
        transport = np.r_[0.,np.cumsum((h[:,2,:,5]-h[:,1,:,5]).sum(1))]
        np.testing.assert_allclose(u/u[0],1.+(corr+transport)/u[0],rtol=1.e-9,atol=0.)
        j = np.searchsorted(g[:,1],1./(1.+z))
        left,right = g[j-1:j+1]
        i = int(left[0])
        if right[0]!=i+1 or i!=int(row["left"]) or i+1!=int(row["right"]):
            raise ValueError("Missing adjacent records")
        w = (1./(1.+z)-left[1])/(right[1]-left[1])
        def interp(a):
            return (1.-w)*a[i] + w*a[i+1]
        first = modes(g[0])
        final = (1.-w)*modes(left)+w*modes(right)
        key = (case,grid,z)
        if key in fields:
            raise ValueError("Repeated case")
        fields[key] = final-first
        growth = np.linalg.norm(final[all_modes])/np.linalg.norm(first[all_modes])
        check([w,growth,interp(u)/u[0],interp(corr)/u[0],interp(corr)/initial_E,interp(transport)/u[0]],
              *[row[k] for k in ("weight","growth","U_over_U0","commit_over_U0",
                                  "commit_over_Egas0","transport_over_U0")])
    for row in shifts:
        a,b,c = row["pair"].split("_")
        z = float(row["z"])
        lo,hi = map(int,row["band"].split("_"))
        mask = (j2>lo*lo)&(j2<=hi*hi)
        x = fields[a,b if b.isdigit() else c,z][mask]
        y = fields[a if b.isdigit() else b,c,z][mask]
        nx,ny = np.linalg.norm(x),np.linalg.norm(y)
        check([nx,ny,np.linalg.norm(x-y)/ny,np.vdot(x,y).real/(nx*ny)],
              *[row[k] for k in ("low_norm","high_norm","relative_shift","cosine")])
    if (len(stats),len(rows),len(shifts))!=(11,20,100):
        raise ValueError("Incomplete tables")
    print(f"Verified {len(stats)} histories, {len(rows)} epochs and {len(shifts)} relative changes.")


if __name__ == "__main__":
    replay(Path(__file__).resolve().parent)
