"""Compare full and long-only growth over the periodic volume, with and without smoothing."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn
from g434_matched_density import grafic_density, snapshot_density

n = 256
k = np.rint(np.fft.fftfreq(n)*n).astype(int)
z = np.arange(n//2+1)[None,None,:]
sq = k[:,None,None]**2 + k[None,:,None]**2 + z**2
keep = (sq>=16) & (sq<=112**2)
edges = [4,8,16,32,64,96,112]
band = np.searchsorted(np.square(edges[1:-1]),sq[keep],side="right")
weight = np.broadcast_to(np.where(z==0,1.,2.),sq.shape)[keep]
assert list(np.bincount(band,weights=weight)[:4]) == [1852,14968,119988,960852]
gaussian = np.exp(-.5*(2*np.pi/n)**2*sq[keep])
sites = np.load("sites.npz",allow_pickle=False)["random"]
assert sites.shape == (8192,3)
reference = np.load("samples.npz",allow_pickle=False)

def read(path, label):
    root = Path(path)
    initial, header = grafic_density(root/"ic8/ic_deltab")
    final, meta = snapshot_density(root/"output_00001/data_00001.h5")
    info = json.loads((root/"summary.json").read_text())
    assert info["steps"]==621 and info["saved"]==meta
    np.testing.assert_allclose(meta["aexp"],.020007157295234,rtol=1e-10,atol=0)
    np.testing.assert_allclose(header["omega_m"],meta["omega_m"],rtol=1e-6)
    assert final.min()>-1 and np.isfinite(final).all()
    ft = rfftn(final-initial,norm="forward")
    val = ft[keep]
    ft.fill(0)
    ft[keep] = val*gaussian
    field = irfftn(ft,norm="forward")
    np.testing.assert_allclose(field[tuple(sites.T)],reference[label+"_random"],rtol=1e-10,atol=1e-15)
    np.testing.assert_allclose(np.mean(field**2),weight@abs(ft[keep])**2,rtol=1e-12,atol=0)
    return val

def compare(writer, case, a, b):
    for name,w in [("raw",weight),("one_cell",weight*gaussian**2)]:
        def total(v):
            t = np.bincount(band,weights=w*v)
            return np.r_[t,t.sum()]
        f,l,e = [total(abs(x)**2) for x in (a,b,a-b)]
        cross = total((a.conj()*b).real)
        np.testing.assert_allclose(e,f+l-2*cross,rtol=1e-9,atol=1e-26)
        score = 1-e/f
        np.testing.assert_allclose(score[-1],score[:-1]@f[:-1]/f[-1],atol=1e-12)
        for i,lo in enumerate(edges[:-1]+["all"]):
            writer.writerow([case,name,lo,np.sqrt(f[i]),f[i]/f[-1],np.sqrt(l[i]/f[i]),
                             cross[i]/np.sqrt(f[i]*l[i]),score[i]])

mode = sys.argv[1]
labels = {"reversed_q":["flip","minus"],"reversed_n":["flip","minus"],
          "both_n":["base","plus","flip","minus"],"both":["base","plus","flip","minus"]}[mode]
fields = {key:read(d,key) for key,d in zip(labels,sys.argv[2:],strict=True)}
with open("bands.csv","x",newline="") as file:
    writer = csv.writer(file,lineterminator="\n")
    writer.writerow("case smoothing lower_mode rms_full power_fraction rms_ratio cosine score".split())
    compare(writer,"reversed",fields["flip"],fields["minus"])
    if "base" in fields:
        compare(writer,"original",fields["base"],fields["plus"])
        for sign,case in [(-1,"odd"),(1,"even")]:
            compare(writer,case,(fields["base"]+sign*fields["flip"])/2,(fields["plus"]+sign*fields["minus"])/2)
