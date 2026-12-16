"""Matched low-pass GRAFIC inputs for gas-only controls and LCDM with live CDM."""
from contextlib import ExitStack
import json
from pathlib import Path
import struct
import sys

import numpy as np
from scipy.fft import irfftn
from scipy.io import FortranFile

from lcdm_parent_source import support
from paired_parent_cic import staged
from lcdm_g434_music_replay import open_field, read_plane
from qumond_parent_spectra import BOX, N, modes

GAS = ("deltab","velbx","velby","velbz")
CDM = tuple(prefix+axis for prefix in ("posc","velc") for axis in "xyz")


def average(coeff,wave,n,m,*,cutoff=7):
    """Block means on m³ aligned cells from normalized rFFT coefficients on n³."""
    if m not in (16,32,64,128,256) or n%m or wave.shape!=(3,len(coeff)) or not np.isfinite(coeff).all():
        raise ValueError("Invalid restriction")
    j = np.rint(wave*BOX/(2*np.pi)).astype(int)
    np.testing.assert_allclose(j*2*np.pi/BOX,wave,atol=1.e-13,rtol=0)
    radius2 = (j*j).sum(axis=0)
    if (np.any(j[0]<0) or min(radius2)<1 or cutoff not in (7,15) or 2*cutoff>=m or max(radius2)>cutoff**2
            or np.unique(j,axis=1).shape[1]!=len(coeff)):
        raise ValueError("Invalid signed parent modes")
    phase = np.exp(1j*np.pi*j.sum(axis=0)*(1/m-1/n))
    gain = np.prod(np.sinc(j/m)/np.sinc(j/n),axis=0)
    out = np.zeros((m,m,m//2+1),complex)
    out[tuple(j[::-1])] = coeff*phase*gain
    return irfftn(out,s=(m,)*3,norm="forward",workers=1)


def store(path,data,omega,*,scale_factor=.02,box_mpc_h=BOX):
    n = len(data)
    values = data.astype("<f4")
    if values.shape!=(n,n,n) or not np.isfinite(values).all():
        raise ValueError("Invalid output cube")
    header = struct.pack("<3i9f",n,n,n,box_mpc_h/.6736/n,0,0,0,scale_factor,omega,1-omega,67.36,.0493017)
    with path.open("xb") as dest:
        f = FortranFile(dest,"w",header_dtype="<u4")
        f.write_record(np.frombuffer(header,dtype="u1"))
        for plane in values:
            f.write_record(plane)
    with ExitStack() as stack:
        stream,actual,dims = open_field(stack,path)
        if header!=actual or dims!=values.shape:
            raise ValueError("Changed GRAFIC header")
        for plane in values:
            np.testing.assert_array_equal(plane.ravel(),read_plane(stream,n*n,path))
    return dict(min=float(values.min()),max=float(values.max()),rms=float(np.sqrt(np.mean(values.astype(float)**2))))



def gas_restriction(fields):
    """Measure the momentum change from replacing coarse cells by their eight children."""
    def block(x):
        return x.reshape(16,2,16,2,16,2).mean(axis=(1,3,5))

    coarse,fine = fields[16],fields[32]
    rho = 1+fine["deltab"]
    mean = block(rho)
    parent = 1+coarse["deltab"]
    if min(rho.min(),parent.min())<=0:
        raise ValueError("Nonpositive gas density")
    # Velocities are in km/s. Densities are relative to the cosmic mean gas density.
    cov,change,spread = [],[],np.zeros_like(mean)
    for field in GAS[1:]:
        v = fine[field]
        bulk = block(v)
        flux = block(rho*v)
        cov.append(flux-mean*bulk)
        change.append(flux-parent*coarse[field])
        residual = v.reshape(16,2,16,2,16,2)-(flux/mean)[:,None,:,None,:,None]
        spread += block(rho*residual.reshape(rho.shape)**2)
    cov,change = np.stack(cov),np.stack(change)
    refined = np.zeros_like(mean,dtype=bool)
    refined[6:10,6:10,6:10] = True

    def summary(mask):
        def rms(x):
            return float(np.sqrt(np.mean(np.sum((x[:,mask]/mean[mask])**2,axis=0))))
        return dict(cells=int(mask.sum()),density_weighted_minus_volume_velocity_rms_kms=rms(cov),
                    rounding_flux_over_density_rms_kms=rms(change-cov),
                    internal_velocity_variance_kms2=float(spread[mask].sum()/mean[mask].sum()),
                    delta_mass_box_fraction=float((mean-parent)[mask].sum()/mean.size),
                    delta_momentum_per_box_gas_mass_kms=(change[:,mask].sum(axis=1)/mean.size).tolist())
    return dict(refined=summary(refined),unrefined=summary(~refined))


def prepare(archive,root,norm,n=N):
    mask,wave,_,weights = support(n,BOX)
    if weights.sum()!=1418 or norm["reference"]["z"]!=49 or norm["reference"]["h"]!=.6736:
        raise ValueError("Wrong phase support or epoch")
    report = {}
    root.mkdir()
    for branch,key,omega in (("lcdm","lcdm",.315),("qumond","qumond_baryon_only_gr",.0493017)):
        cfg = norm[key]
        if cfg["omega_m"]!=omega:
            raise ValueError("Unexpected matter density")
        amp = np.sqrt(norm["reference"]["force_pnorm"]/cfg["music_pnorm"])
        velocity = cfg["vfact_scale"]
        np.testing.assert_allclose(cfg["music_vfact_km_s_per_Mpc_h"]*velocity,
                                   cfg["target_vfact_km_s_per_Mpc_h"],rtol=1.e-12,atol=0)
        if min(amp,velocity)<=0 or not np.isfinite([amp,velocity]).all():
            raise ValueError("Invalid normalization")
        folders = {m:root/branch/("ic4" if m==16 else "ic5") for m in (16,32)}
        report[branch] = {}
        for m,folder in folders.items():
            folder.mkdir(parents=True)
            refinement = np.zeros((m,)*3)
            if m==16:
                refinement[6:10,6:10,6:10] = 1
            report[branch][m] = dict(refmap=store(folder/"ic_refmap",refinement,omega))
        gas = {m:{} for m in folders}
        for field in GAS+(CDM if branch=="lcdm" else ()):
            name = "ic_"+field
            coeff = modes(archive/("ics_"+branch)/"level_008"/name,mask,omega)
            coeff *= amp*(velocity if field.startswith("vel") else 1.)
            cubes = {m:average(coeff,wave,n,m) for m in folders}
            check = cubes[32].reshape(16,2,16,2,16,2).mean(axis=(1,3,5))
            np.testing.assert_allclose(check,cubes[16],rtol=0,atol=1.e-12*np.max(abs(cubes[32])))
            for m,folder in folders.items():
                row = store(folder/name,cubes[m],omega)
                if row["rms"]<=0 or (field=="deltab" and row["min"]<=-.9):
                    raise ValueError("Missing signal or density near floor")
                report[branch][m][field] = row
                if field in GAS:
                    gas[m][field] = cubes[m].astype("<f4").astype(float)
        report[branch]["gas_restriction"] = gas_restriction(gas)
        if branch=="lcdm":
            report[branch]["uniform_cic"] = {m:staged(folder,m) for m,folder in folders.items()}
    return report


if __name__=="__main__":
    report = prepare(Path(sys.argv[1]),Path("paired"),json.loads(Path("normalization.json").read_text()))
    with Path("paired.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
