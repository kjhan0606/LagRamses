"""Quantify the absolute weight of weak gas flow modes at z99 in G973."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.fft import irfftn, rfftn

sys.path.insert(0,str(Path.cwd()))
from g973_audit import read, write
from lcdm_g434_mode_pairs import EDGES, parent_modes
from qumond_parent_spectra import spline


def main():
    select, weights, radius, k, wave = parent_modes()
    x,y,z = [np.rint(ki*25/(2*np.pi)).astype(int) for ki in wave]
    cache = np.memmap("q/work/wnoise_0009.bin", mode="r", dtype="<f8", offset=12, shape=(512,)*3)
    w = rfftn(cache.T, norm="ortho", workers=1)[z%512,y%512,x]
    w *= np.exp(.5j*np.pi*(x+y+z)/256)
    norm = json.loads(Path("q/normalization.json").read_text())
    amp = w*np.sqrt(norm["force_pnorm"]*(2*np.pi/25)**3*k**norm["nspec"])
    original = json.loads(Path("audit/bands.json").read_text())
    cells = (np.floor(np.loadtxt("audit/points.txt")*256).astype(int)+[-56,91,34])%256
    sites = tuple(cells[:,::-1].T)
    out = {}
    for key,vkey in (("q","velocity_factor_km_s_per_Mpc_h"),("l","lcdm_velocity_factor")):
        table = np.loadtxt(Path(key)/"transfer_z99.dat")
        theory = amp*spline(table,11,k)*norm[vkey]
        actual = np.zeros_like(theory)
        total = high = measured_low = 0.
        difference = np.zeros_like(k)
        for axis,ki in zip("xyz",wave,strict=True):
            data,_ = read(key,8,"velb"+axis)
            cube = data.astype(float)
            fk = rfftn(cube,workers=1)/256**3
            velocity = fk[select]
            actual -= 1j*ki*velocity
            prediction = 1j*theory*ki/k**2
            difference += abs(velocity-prediction)**2
            total += np.mean(cube**2)
            measured_low += np.dot(weights,abs(velocity)**2)
            fk[select] = 0.
            high += np.mean(irfftn(fk,workers=1)**2)*256**6
        def energy(field):
            return float(np.dot(weights,abs(field)**2))
        def trace(field):
            shape = np.zeros(select.shape, dtype=complex)
            shape[select] = field
            return irfftn(shape,workers=1)[sites].mean()*256**3
        vel_ref = energy(theory/k)
        vel_diff = np.dot(weights,difference)
        div_ref = energy(theory)
        div_diff = energy(actual-theory)
        np.testing.assert_allclose(total, high+measured_low, rtol=1e-11)
        rows = []
        for i,(lo,hi) in enumerate(zip(EDGES[:-1],EDGES[1:],strict=True)):
            use = (radius>=lo)&(radius<hi)
            ref = energy(theory*use)
            measured = energy(actual*use)
            np.testing.assert_allclose(measured/ref,original[key+"_velb"][i]["power_ratio"],rtol=1e-10)
            rows.append(dict(bounds=[int(lo),int(hi)],predicted_div_rms=np.sqrt(ref),
                             measured_div_rms=np.sqrt(measured),fraction_of_predicted_div_power=ref/div_ref,
                             velocity_diff_rms=np.sqrt(np.dot(weights[use],difference[use]))))
        out[key] = dict(velocity_rms_all=np.sqrt(total),velocity_rms_outside_band=np.sqrt(high),
                        velocity_rms_predicted_in_band=np.sqrt(vel_ref),
                        velocity_rms_error_in_band=np.sqrt(vel_diff),velocity_fractional_error=np.sqrt(vel_diff/vel_ref),
                        convergence_rms_predicted_in_band=np.sqrt(div_ref),
                        convergence_rms_error_in_band=np.sqrt(div_diff),
                        convergence_fractional_error=np.sqrt(div_diff/div_ref),
                        trace_convergence_in_band_measured=trace(actual),trace_convergence_in_band_predicted=trace(theory),
                        shells=rows)
    write("weight",out)


if __name__ == "__main__":
    main()
