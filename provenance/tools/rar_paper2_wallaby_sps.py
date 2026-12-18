"""Preliminary grz stellar surface-mass estimates with public SPS templates."""
import argparse
import csv
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.special import log_ndtr, logsumexp
from scipy.stats import truncnorm

C_ANGSTROM_S = 2.99792458e18
AB_NANOMAGGY = 3.631e-29
ARCSEC_PER_RAD = 206264.806247
EXTINCTION = np.array([3.214, 2.165, 1.211])
N_DRAWS = 30000
TAU_GRID = np.linspace(0, 1.5, 31)


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load_sps(folder):
    with fits.open(folder / "ftemplates-chabrier-2.2.0.fits") as hdus:
        wave = np.asarray(hdus["WAVE"].data, dtype=float)
        flux = np.asarray(hdus["FLUX"].data, dtype=float)
        lines = np.asarray(hdus["LINEFLUX"].data, dtype=float)
        info = hdus["METADATA"].data
        surviving = np.array(info["mstar"], dtype=float)
        dt = np.array(info["dt"], dtype=float)
    if flux.shape!=(len(wave),5) or lines.shape!=flux.shape or not np.all((surviving>0)&(surviving<=1)):
        raise ValueError("Unexpected SPS library or surviving stellar mass fraction")
    filters = [np.loadtxt(folder / f"decam_{band}.par") for band in "grz"]
    return wave, flux, lines, surviving, dt, filters


def photometry(wave, flux, filters, redshift):
    """AB nanomaggies at 10 pc per unit formed mass, with observed filters."""
    observed_wave = wave*(1+redshift)
    response = [np.interp(observed_wave,f[:,0],f[:,1],left=0,right=0) for f in filters]
    output = np.zeros((len(TAU_GRID),flux.shape[1],3))
    attenuation = (wave/5500.)**(-.7)
    for i,tau in enumerate(TAU_GRID):
        spectrum = flux*np.exp(-tau*attenuation)[:,None]/(1+redshift)
        for k,throughput in enumerate(response):
            num = np.trapezoid(spectrum*(observed_wave*throughput)[:,None],observed_wave,axis=0)
            den = C_ANGSTROM_S*np.trapezoid(throughput/observed_wave,observed_wave)
            output[i,:,k] = num/den/AB_NANOMAGGY
    if not np.isfinite(output).all() or np.any(output<=0):
        raise ValueError("Invalid synthetic DECam photometry")
    return output


def weighted_quantiles(values, log_weight):
    order = np.argsort(values)
    weight = np.exp(log_weight-logsumexp(log_weight))
    cum = np.cumsum(weight[order])
    return np.interp([.16,.5,.84],cum,values[order]), float(1/np.sum(weight**2))


def fit_annulus(flux, error, predictions, survival, rng):
    # A nonnegative uniform prior on formed surface mass gives a truncated
    # Gaussian conditional amplitude with an analytic evidence factor.
    inverse = 1/error**2
    a = np.sum(predictions**2*inverse[None,:],axis=1)
    b = np.sum(predictions*flux[None,:]*inverse[None,:],axis=1)
    c = np.sum(flux**2*inverse)
    mu, sigma = b/a, 1/np.sqrt(a)
    log_weight = -.5*(c-b*b/a)-.5*np.log(a)+log_ndtr(mu/sigma)
    amplitudes = truncnorm.ppf(rng.uniform(1e-6,1-1e-6,len(a)),-mu/sigma,np.inf,loc=mu,scale=sigma)
    mass=amplitudes*survival
    q,ess=weighted_quantiles(mass,log_weight)
    best = float(np.min(np.sum((predictions*np.maximum(mu,0)[:,None]-flux[None,:])**2*inverse[None,:],axis=1)))
    return q,ess,best


def main(candidates, stellar, extinction, sps_folder, expected=7):
    sources=read(candidates)
    records=read(stellar)
    reddening={r["name"]:r for r in read(extinction)}
    if len(sources)!=expected or len({r["name"] for r in sources})!=expected:
        raise ValueError("Unexpected imaging candidates")
    wave,flux,lines,surviving,dt,filters=load_sps(sps_folder)
    rng=np.random.default_rng(20261217)
    priors={"constant_sfr_broad":np.maximum(.15,5*dt/dt.sum()),"broad_formed_mass":np.full(5,.7)}
    draws={}
    for name,alpha in priors.items():
        mix=rng.dirichlet(alpha,N_DRAWS)
        tau_idx=rng.integers(0,len(TAU_GRID),N_DRAWS)
        draws[name]=(mix,tau_idx,mix@surviving)
    output,summary=[],[]
    for source in sources:
        name=source["name"]
        rings=[r for r in records if r["name"]==name and float(r["coverage"])>=.8]
        ebv=reddening[name]
        if ebv["status"]!="retrieved":
            raise ValueError(f"Missing foreground reddening for {name}")
        galactic=10**(.4*EXTINCTION*float(ebv["ebv_sfd_center"]))
        z=float(source["redshift"])
        cosine=np.cos(np.deg2rad(float(source["inclination_r_deg"])))
        # D_L/D_A = (1+z)^2. Surface brightness of a projected square pc
        # is converted directly to formed mass per face-on square pc.
        scale=(10/ARCSEC_PER_RAD)**2/(1+z)**4/cosine
        for use_lines, spectrum in ((True,flux),(False,flux-lines)):
            model=photometry(wave,spectrum,filters,z)
            for prior,(mix,tau_idx,survival) in draws.items():
                bands=np.einsum('nt,ntb->nb',mix,model[tau_idx])*scale
                total_per_mpc2=0.
                for ring in rings:
                    observed=np.array([float(ring[f"{b}_mean_nmgy_arcsec2"]) for b in "grz"])
                    formal=np.array([float(ring[f"{b}_formal_error"]) for b in "grz"])
                    sector=np.array([float(ring[f"{b}_sector_std"]) for b in "grz"])
                    # A conservative diagonal feasibility likelihood. Correlated
                    # sky and calibration draws are still needed for the prediction.
                    error=np.sqrt(formal**2+sector**2/8+(.05*np.abs(observed))**2+(.0005)**2)
                    corrected=observed*galactic
                    q,ess,chi2=fit_annulus(corrected,error*galactic,bands,survival,rng)
                    inner,outer=float(ring["inner_arcsec"]),float(ring["outer_arcsec"])
                    area_per_mpc2=np.pi*(outer**2-inner**2)*(1e6/ARCSEC_PER_RAD)**2
                    total_per_mpc2+=q[1]*area_per_mpc2
                    output.append(dict(name=name,prior=prior,template_lines=int(use_lines),inner_arcsec=inner,outer_arcsec=outer,
                        coverage=ring["coverage"],sigma_star_p16=q[0],sigma_star_p50=q[1],sigma_star_p84=q[2],
                        effective_templates=ess,best_photometric_chi2=chi2,ebv_sfd=float(ebv["ebv_sfd_center"])))
                summary.append(dict(name=name,prior=prior,template_lines=int(use_lines),measured_annuli=len(rings),
                                    enclosed_stellar_mass_per_DA_Mpc2=total_per_mpc2))
        print(name,len(rings),"annuli with preliminary SPS mass profiles",flush=True)
    write(Path("stellar_mass_profiles.csv"),output)
    write(Path("stellar_mass_summary.csv"),summary)
    print("Preliminary solar-metallicity SPS and internal attenuation sensitivity only. No target velocities or distance-fit estimates.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("candidates","stellar","extinction","sps_folder"):
        parser.add_argument(arg,type=Path)
    main(**vars(parser.parse_args()))
