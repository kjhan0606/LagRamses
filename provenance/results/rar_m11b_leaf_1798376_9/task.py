"""Apply the compiled lagRamses operator to m11b baryons and the total source."""
import subprocess
import sys
import numpy as np
from scipy import fft
from scipy.ndimage import fourier_gaussian

sys.path.insert(0,".")
from uniform import A0, G, assign, frame, unit

box,dx = 64.,.125
with np.load("cells.npz",allow_pickle=False) as src:
    gas,dm = src["gas"],src["dm"]
with open("original/leaves.bin","rb") as f:
    n,last = np.fromfile(f,np.int32,2)
    np.testing.assert_allclose(np.fromfile(f,float,2),[A0*box,1.])
    levels = np.fromfile(f,np.int32,n)
    centres = np.fromfile(f,float,n*3).reshape(n,3)
    baryons = np.fromfile(f,float).reshape(2,n)[1]
assert levels.max()==last==int(sys.argv[1])
vol = .125**levels
assert vol.sum()==1.
freq = fft.rfftn(assign([dm],512,dx),workers=1,overwrite_x=True)
fourier_gaussian(freq,.25/dx,n=512,axis=-1,output=freq)
rho = fft.irfftn(freq,workers=1,overwrite_x=True)
del freq
dark = np.zeros(n)
for level in range(9,4,-1):
    ids = levels==level
    idx = np.floor(centres[ids]*2**level).astype(int)
    dark[ids] = rho[tuple(idx.T)]*box**2
    if level>5:
        k = 2**(level-1)
        rho = rho.reshape(k,2,k,2,k,2).mean(axis=(1,3,5))
np.testing.assert_allclose(dark@vol,4*np.pi*G*dm[:,3].sum()/box,rtol=1.e-10)
with open("leaves.bin","xb") as f:
    np.array([n,last],np.int32).tofile(f)
    np.array([A0*box,1.]).tofile(f)
    levels.tofile(f)
    centres.tofile(f)
    (baryons+dark).tofile(f)
    baryons.tofile(f)
subprocess.run(["srun","--mpi=pmi2","-n1","./native"],check=True)
data = np.fromfile("forces.bin").reshape(2,2,n,3)
assert np.isfinite(data).all()
np.testing.assert_array_equal(data[1],np.fromfile("original/forces.bin").reshape(data.shape)[1])
# The stock test executable solves both laws twice. Ignore QUMOND on the total map.
normal = frame(gas,10.)
pos = gas[:,:3]
z = pos@normal
plane = pos-z[:,None]*normal
r = np.linalg.norm(plane,axis=1)
take = (r>5.)&(r<13.)&(abs(z)<6.)
pos = pos[take]
er = unit(plane[take])
leaf = np.full(len(pos),-1)
for lev in range(5,last+1):
    size = 2**lev
    def keys(coord):
        return np.ravel_multi_index(tuple(np.floor(coord*size).astype(int).T),(size,)*3)
    ii = np.flatnonzero(levels==lev)
    ids = keys(centres[ii])
    order = np.argsort(ids)
    labels = keys(.5+pos/box)
    k = order[np.minimum(np.searchsorted(ids[order],labels),len(ids)-1)]
    hit = ids[k]==labels
    assert np.all(leaf[hit]==-1)
    leaf[hit] = ii[k[hit]]
assert leaf.min()>=0
x = (centres[leaf]-.5)*box
width = box*2.**(-levels[leaf])
assert (np.abs(pos-x)<=.5*width[:,None]+1.e-12).all()
def force(field):
    return -np.sum(er*field[leaf],axis=1)*r[take]/box
np.savez("sample.npz",pos=pos,centre=x,width=width,leaf=leaf,
         bar=force(data[1,0]),Q=force(data[1,1]),total=force(data[0,0]))
print("verified second map, gas cells, occupied leaves",len(pos),len(np.unique(leaf)))
print("M11B_LEAF_VERIFIED")
