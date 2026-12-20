"""Excise the same 250 long modes from all calibrated GRAFIC perturbations."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import irfftn, rfftn
from scipy.io import FortranFile

sys.path.insert(0,str(Path.cwd()))
from lcdm_g434_trace_density import grid
from qumond_parent_spectra import spline

N = 256
DK = 2*np.pi/100
freq = np.rint(np.fft.fftfreq(N)*N).astype(int)
k2 = freq[:,None,None]**2 + freq[None,:,None]**2 + np.arange(N//2+1)**2
low = (k2 > 0) & (k2 < 16)
band = (k2 >= 16) & (k2 < 64**2)
wt = np.broadcast_to(np.where(np.arange(N//2+1) % (N//2) == 0, 1., 2.),k2.shape)
assert wt[low].sum() == 250 and k2[0,0,4] == 16 and band[0,0,4]


def prepare(path, dest, om, predict):
    def read(p):
        v, origin = grid(p,99,8,box_mpc_h=100.,omega_m=om)
        assert v.shape == (N,)*3 and not origin.any() and np.isfinite(v).all()
        return v.astype(float)

    field = read(path)
    x = rfftn(field)
    long_variance = np.dot(wt[low],abs(x[low])**2)/N**6
    # Leave DC and the Nyquist planes untouched.
    x[low] = 0
    exact = irfftn(x)
    with FortranFile(path, "r",header_dtype="<u4") as f:
        header = f.read_record(np.uint8)
    assert not dest.exists()
    with FortranFile(dest, "w",header_dtype="<u4") as f:
        f.write_record(header)
        for plane in exact:
            f.write_record(plane.astype("<f4"))
    restored = read(dest)
    assert np.array_equal(restored,exact.astype("<f4"))
    if dest.name == "ic_deltab":
        assert restored.min() > -.9 and abs(restored.mean()) < 1.e-9
    y = rfftn(restored)
    retained = np.sqrt(np.sum(wt*abs(x)**2))/N**3
    error = np.sqrt(np.sum(wt*abs(x-y)**2))/N**3
    leak = np.sqrt(np.dot(wt[low],abs(y[low])**2))/N**3
    np.testing.assert_allclose(np.mean(field**2),long_variance+retained**2,rtol=1.e-12,atol=0)
    assert leak <= error < 6.e-8*retained
    measured = y[band]/N**3
    def norm(v):
        return np.sqrt(np.dot(wt[band],abs(v)**2))
    delta = norm(measured-predict)/norm(predict)
    assert np.isfinite(delta)
    return dict(full_rms=np.sqrt(np.mean(field**2)), removed_rms=np.sqrt(long_variance),
                remaining_rms=retained, minimum=restored.min(), maximum=restored.max(),
                leakage_over_remaining=leak/retained, rounding_over_remaining=error/retained,
                signed_transfer_error_4_to_64=delta)


def main():
    norm = json.loads(Path("reference/normalization.json").read_text())
    seed = np.random.default_rng([20261218,293,0]).standard_normal((N,)*3)
    noise = rfftn(seed.T,norm="ortho")[band]
    z,y,x = np.where(band)
    waves = dict(x=x*DK,y=freq[y]*DK,z=freq[z]*DK)
    k = np.sqrt(k2[band])*DK
    amp = noise*np.sqrt(norm["force_pnorm"]*DK**3*k**norm["nspec"])
    report = {}
    for key,om,vlabel in (("q",.0493017,"velocity_factor_km_s_per_Mpc_h"),("l",.315,"lcdm_velocity_factor")):
        table = np.loadtxt(Path("reference",key,"transfer_z99.dat"))
        src = Path(key,"ic8")
        out = Path("filtered_"+key)
        out.mkdir()
        fields = {"ic_deltab":amp*spline(table,2,k)}
        for prefix,col,factor in [("velb",11,norm[vlabel])] + (
                [] if key == "q" else [("posc",1,1.),("velc",10,norm[vlabel])]):
            potential = 1j*amp*spline(table,col,k)*factor/k**2
            for axis,ki in waves.items():
                fields["ic_"+prefix+axis] = ki*potential
        for name,prediction in fields.items():
            result = prepare(src/name,out/name,om,prediction)
            report[key+"/"+name] = result
            print(key,name,result,flush=True)
        for i in range(1,4):
            p = src/f"ic_pvar_{i:05d}"
            (out/p.name).symlink_to(p.absolute())
        assert set(f.name for f in src.iterdir()) == set(f.name for f in out.iterdir())
    Path("fields.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    assert len(report) == 14
    assert max(x["signed_transfer_error_4_to_64"] for x in report.values()) < 1.e-4


if __name__ == "__main__":
    main()
