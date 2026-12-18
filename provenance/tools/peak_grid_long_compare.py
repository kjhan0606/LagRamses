"""Compare generated density modes after correcting for cell-centre offsets."""
import csv
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy.fft import rfftn
from scipy.io import FortranFile
from rar_zoom_source import leaf_grid

def density(folder,level):
    n=2**level
    with FortranFile(folder/f"ic{level}/ic_deltab") as stream:
        header=stream.read_record(np.uint8)
        assert header.size==48 and np.all(header[:12].view("<i4")==n)
        initial=np.stack([stream.read_reals("<f4").reshape(n,n) for _ in range(n)]).T.astype(float)
    report=json.loads((folder/"summary.json").read_text())
    assert report["steps"]==621 and report["stars"]==report["sinks"]==0 and report["leaves"]==n**3
    with h5py.File(folder/"output_00001/data_00001.h5") as h:
        attrs=h["header"].attrs
        assert np.asarray(attrs["levelmin"]).item()==level
        np.testing.assert_allclose(np.asarray(attrs["aexp"]).item(),.020007157295234,rtol=1e-11,atol=0)
        mass=leaf_grid(h,np.zeros(3,dtype=int),level,n)
        np.testing.assert_allclose(mass.sum(),report["gas_mass_code"],rtol=1e-10,atol=0)
    assert np.isfinite(mass).all() and mass.min()>0
    return mass/mass.mean()-1-initial

def spectrum(field):
    n=len(field)
    k=np.rint(np.fft.fftfreq(n)*n).astype(int)
    phase=lambda v:np.exp(-1j*np.pi*v/n)
    ft=rfftn(field,norm="forward")
    ft*=phase(k)[:,None,None]
    ft*=phase(k)[None,:,None]
    ft*=phase(np.arange(n//2+1))[None,None,:]
    return ft

def samples(ft,lo,hi):
    n=len(ft)
    assert hi<=n//2
    x=np.arange(1-hi,hi)
    z=np.arange(hi)
    sq=x[:,None,None]**2+x[None,:,None]**2+z**2
    use=(lo**2<=sq)&(sq<hi**2)
    return ft[np.ix_(x,x,z)][use]*np.sqrt(np.broadcast_to(np.where(z==0,1.,2.),sq.shape)[use])

norm=np.linalg.norm
def report(a,b):
    return [norm(a),norm(b),norm(a)/norm(b),np.vdot(a,b).real/norm(a)/norm(b),norm(a-b)/norm(b)]

for n in (64,128,256):
    x=(np.arange(n)+.5)/n
    wave=np.cos(2*np.pi*(3*x[:,None,None]-4*x[None,:,None]+2*x[None,None,:])+.3)
    np.testing.assert_allclose(spectrum(wave)[3,-4,2],.5*np.exp(.3j),rtol=1e-13,atol=0)

with open("reference.csv") as f:
    rms={int(r["lower_mode"]):float(r["rms_full"])*float(r["rms_ratio"]) for r in csv.DictReader(f)
         if r["case"]=="reversed" and r["smoothing"]=="raw" and r["lower_mode"]!="all"}
data={lev:density(Path(d),lev) for lev,d in zip([6,7][:len(sys.argv)-2]+[8],sys.argv[1:],strict=True)}
assert set(data) in ({8},{6,8},{6,7,8})
spectra={k:spectrum(v) for k,v in data.items()}
with open("comparison.csv","x") as f:
    w=csv.writer(f,lineterminator="\n")
    w.writerow("method coarse fine lower_mode rms_coarse rms_fine ratio cosine relative_change".split())
    for lo in (4,8,16,32):
        a=samples(spectra[8],lo,2*lo)
        np.testing.assert_allclose(norm(a),rms[lo],rtol=1.e-11,atol=0)
        w.writerow(["reference",8,8,lo,*report(a,a)])
    for low,high in ((6,7),(7,8),(6,8)):
        if low not in data or high not in data:
            continue
        n=2**low
        r=2**(high-low)
        averaged=data[high].reshape(n,r,n,r,n,r).mean(axis=(1,3,5))
        np.testing.assert_allclose(averaged.mean(),data[high].mean(),atol=1e-15,rtol=0)
        for method,ref in (("phase",spectra[high]),("volume",spectrum(averaged))):
            for lo in (4,8,16,32):
                if 2*lo<=n//2:
                    w.writerow([method,low,high,lo,*report(samples(spectra[low],lo,2*lo),samples(ref,lo,2*lo))])
