"""Conditional circular-speed predictions with independent stellar and group data."""
import argparse
import csv
import json
from pathlib import Path

import camb
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.cosmology import FlatLambdaCDM
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp

H = .6736
OM = .315
OB = .0493017
G = 4.30091727003628e-6  # kpc (km/s)^2 / solar mass
KPC_M = 3.0856775814913673e19
ARCSEC = 206264.806247
C = 299792.458
DRAWS = 4096
PRIORS = ('constant_sfr_broad', 'broad_formed_mass')
GROUP_WIDTH = {'31478': .12, '41220': .15, '42975': .15}


def read(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def hmf():
    """Tinker 2008 spherical-overdensity abundance, with M200c in solar masses."""
    p = camb.CAMBparams()
    p.set_cosmology(H0=100*H, ombh2=OB*H**2, omch2=(OM-OB)*H**2,
                    omk=0., tau=.0544, TCMB=2.7255, mnu=0., num_massive_neutrinos=0, nnu=3.046)
    p.InitPower.set_params(ns=.965, As=2.1e-9)
    p.set_matter_power(redshifts=[0.], kmax=150., k_per_logint=50)
    p.NonLinear = camb.model.NonLinear_none
    result = camb.get_results(p)
    kh, _, ph = result.get_matter_power_spectrum(minkh=1e-5, maxkh=100., npoints=4096)
    k, power = kh*H, ph[0]/H**3  # Mpc^-1 and Mpc^3
    rho = 2.77536627e11 * H**2 * OM
    log_mass = np.linspace(8.5, 15.5, 701)
    mass = 10**log_mass
    radius = (3*mass/(4*np.pi*rho))**(1/3)

    def sigma(r):
        x = np.asarray(r)[..., None]*k
        window = np.where(x < .01, 1-x*x/10+x**4/280,
                          3*(np.sin(x)-x*np.cos(x))/x**3)
        return np.sqrt(np.trapz(k**3 * power * window**2/(2*np.pi**2), x=np.log(k), axis=-1))

    sigma8 = float(sigma(8/H))
    if abs(sigma8/result.get_sigma8_0()-1) > .005:
        raise ValueError('Power spectrum integral does not reproduce CAMB sigma8')
    sig = sigma(radius)
    delta = np.array([200,300,400,600,800,1200,1600,2400,3200])
    # Table 2 of Tinker et al. 2008, with interpolation in log overdensity.
    params = np.array([[.186,1.47,2.57,1.19],[.200,1.52,2.25,1.27],
                       [.212,1.56,2.05,1.34],[.218,1.61,1.87,1.45],
                       [.248,1.87,1.59,1.58],[.255,2.13,1.51,1.80],
                       [.260,2.30,1.46,1.97],[.260,2.53,1.44,2.24],
                       [.260,2.66,1.41,2.44]])
    a0,a,b,c = CubicSpline(np.log(delta),params,axis=0)(np.log(200/OM))
    f = a0 * ((sig/b)**(-a)+1)*np.exp(-c/sig**2)
    # d ln(1/sigma)/d ln(M), then convert from natural logarithm to dex.
    abundance = rho/mass*f*(-np.gradient(np.log(sig),np.log(mass)))*np.log(10)
    if not np.all(np.isfinite(abundance)&(abundance > 0)):
        raise ValueError('Invalid mass function')
    np.savetxt('hmf.csv', np.column_stack((log_mass,sig,abundance)), delimiter=',',
               header='log10_M200c_solar,sigma,dn_dlog10M_Mpc3',comments='')
    return log_mass, sig, abundance, sigma8


def distance_draws(source, group, group_distances, rng, cosmology, group_shared):
    group_id = group['group_pgc']
    z = float(source['redshift'])
    coord = SkyCoord(float(source['ra']),float(source['dec']),unit='deg',frame='icrs').galactic
    dipole = SkyCoord(l=264.021,b=48.253,unit='deg',frame='galactic')
    beta = 369.82/C
    cosangle = np.cos(coord.separation(dipole).radian)
    zcmb = (1+z)*(1+beta*cosangle)/np.sqrt(1-beta**2)-1
    if group_id in GROUP_WIDTH:
        # A deliberately broad conditional group depth test. The shared
        # standard-candle distance is correlated across group members.
        if group_id not in group_shared:
            center = float(group_distances[group_id]['median_mpc'])
            group_shared[group_id] = center*np.exp(GROUP_WIDTH[group_id]*rng.standard_normal(DRAWS))
        dl = group_shared[group_id] * np.exp(.05*rng.standard_normal(DRAWS))
        zgrid = np.linspace(0., .1, 2001)
        zcos = np.interp(dl, cosmology.luminosity_distance(zgrid).value, zgrid)
        return dl/(1+zcos)**2, zcmb, 'group_primary_conditional'
    # Barycentric systemic redshift, with CMB-dipole and broad peculiar
    # motion likelihood. Positive distances are required by construction.
    from scipy.stats import truncnorm
    mean = C*zcmb
    peculiar = truncnorm.rvs(-np.inf,mean/300.,loc=0.,scale=300.,size=DRAWS,random_state=rng)
    zcos = (1+zcmb)/(1+peculiar/C)-1
    return cosmology.angular_diameter_distance(zcos).value, zcmb, 'cmb_flow_300kms_conditional'


def halo_draws(stellar_mass, log_mass, abundance, rng, scatter):
    mass_ratio = 10**(log_mass-11.590)
    stellar_relation = log_mass + np.log10(2*.0351/(mass_ratio**(-1.376)+mass_ratio**.608))
    log_weight = -.5*((np.log10(stellar_mass)[:,None]-stellar_relation[None,:])/scatter)**2 + np.log(abundance)
    log_weight -= logsumexp(log_weight,axis=1)[:,None]
    cdf = np.cumsum(np.exp(log_weight),axis=1)
    indices = np.minimum(np.sum(cdf < rng.random(DRAWS)[:,None],axis=1),len(log_mass)-1)
    if np.any((indices == 0)|(indices == len(log_mass)-1)):
        raise ValueError('Halo mass posterior touches the integration grid boundary')
    return 10**log_mass[indices], indices


def quantiles(x):
    return [float(v) for v in np.quantile(x,[.16,.5,.84])]


def nfw_speed_squared(mass, concentration, radius):
    r200 = (G*mass/(100*(100*H/1000)**2))**(1/3)
    x = radius*concentration[:,None]/r200[:,None]
    def f(y):
        return np.log1p(y)-y/(1+y)
    dark = G*mass[:,None]*(1-OB/OM)*f(np.minimum(x,concentration[:,None]))/f(concentration[:,None])/radius
    return dark, r200


def main(candidates, group_matches, distance_summary, stellar_summary, accelerations):
    sources = read(candidates)
    groups = {r['name']:r for r in read(group_matches)}
    distances = {r['group_pgc']:r for r in read(distance_summary)}
    stellar = read(stellar_summary)
    accelerations = read(accelerations)
    rng = np.random.default_rng(20261218)
    cosmology = FlatLambdaCDM(H0=100*H, Om0=OM, Ob0=OB)
    log_mass, sig, abundance, sigma8 = hmf()
    shared = {}
    result, rings, samples = [], [], {}
    for index,source in enumerate(sources):
        name = source['name']
        group = groups[name]
        da, zcmb, distance_mode = distance_draws(source,group,distances,rng,cosmology,shared)
        for prior in PRIORS:
            st = next(r for r in stellar if r['name']==name and r['prior']==prior and r['template_lines']=='1')
            # The enclosed photometric mass is the preliminary proxy for total stellar mass.
            mstar = float(st['enclosed_stellar_mass_per_DA_Mpc2'])*da**2
            force = [r for r in accelerations if r['name']==name and r['prior']==prior
                     and r['full_nmesh']=='512' and float(r['full_box_beams'])==32.]
            force.sort(key=lambda r:float(r['radius_arcsec']))
            radius_arcsec = np.array([float(r['radius_arcsec']) for r in force])
            golden = np.array([float(r['g_baryon_m_s2']) for r in force])
            gqumond = np.array([float(r['g_qumond_m_s2']) for r in force])
            radius = da[:,None]*1.e3/ARCSEC*radius_arcsec[None,:]
            mass, indices = halo_draws(mstar,log_mass,abundance,rng,.15)
            concentration = 10**(.905-.101*np.log10(mass*H/1.e12)+.11*rng.standard_normal(DRAWS))
            dark,r200 = nfw_speed_squared(mass,concentration,radius)
            baryon = golden[None,:]*radius*KPC_M/1.e6
            vq = np.sqrt(gqumond[None,:]*radius*KPC_M/1.e6)
            vnfw = np.sqrt(baryon+dark)
            result.append(dict(name=name,prior=prior,group_pgc=group['group_pgc'],
                satellite=int(group['group_pgc']!=group['pgc']),distance_mode=distance_mode,
                z_cmb=zcmb,da_p16=quantiles(da)[0],da_p50=quantiles(da)[1],da_p84=quantiles(da)[2],
                stellar_logmass_p16=quantiles(np.log10(mstar))[0],stellar_logmass_p50=quantiles(np.log10(mstar))[1],stellar_logmass_p84=quantiles(np.log10(mstar))[2],
                halo_logmass_p16=quantiles(np.log10(mass))[0],halo_logmass_p50=quantiles(np.log10(mass))[1],halo_logmass_p84=quantiles(np.log10(mass))[2],
                hmf_extrapolation_fraction=float(np.mean((sig[indices]>4)|(sig[indices]<.4))),
                outer_ring_outside_r200_fraction=float(np.mean(radius[:,-1]>r200))))
            for j,r in enumerate(radius_arcsec):
                q,n,d = quantiles(vq[:,j]),quantiles(vnfw[:,j]),quantiles(vq[:,j]-vnfw[:,j])
                rings.append(dict(name=name,prior=prior,radius_arcsec=r,qumond_p16=q[0],qumond_p50=q[1],qumond_p84=q[2],
                    nfw_p16=n[0],nfw_p50=n[1],nfw_p84=n[2],difference_p16=d[0],difference_p50=d[1],difference_p84=d[2],
                    fraction_vq_gt_vnfw=float(np.mean(vq[:,j]>vnfw[:,j]))))
            key=f'candidate{index}_{prior}'
            samples[key+'_radius_kpc']=radius
            samples[key+'_qumond_kms']=vq
            samples[key+'_nfw_kms']=vnfw
            samples[key+'_distance_mpc']=da
            samples[key+'_halo_mass_msun']=mass
            samples[key+'_concentration']=concentration
            print(name,prior,'distance',quantiles(da),'halo logmass',quantiles(np.log10(mass)),flush=True)
    write(Path('halo_summary.csv'),result)
    write(Path('predictive_rings.csv'),rings)
    np.savez_compressed('draws.npz',**samples)
    Path('contract.json').write_text(json.dumps(dict(camb_version=camb.__version__,sigma8=sigma8,h=H,omega_m=OM,omega_b=OB,
         draws_per_candidate_prior=DRAWS,stellar_proxy='enclosed median SPS mass',scatter_stellar_dex=.15,scatter_concentration_dex=.11,
         group_width_ln_distance=GROUP_WIDTH,extra_group_depth_ln=.05,flow_peculiar_sigma_kms=300,
         source='conditional isolated QUMOND and unstripped NFW; group priors preliminary; satellite infall and stripping not modelled; no observed test velocities',
         seed=20261218,candidate_order=[r['name'] for r in sources]),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for field in ('candidates','group_matches','distance_summary','stellar_summary','accelerations'):
        parser.add_argument(field,type=Path)
    main(**vars(parser.parse_args()))
