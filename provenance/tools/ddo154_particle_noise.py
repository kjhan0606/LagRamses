"""Forecast fluctuations in the ring-averaged halo force for DDO 154."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import ellipk, ellipe

def load(file):
    return json.loads(Path(file+".json").read_text())

l, q = load("l"), load("q")
assert l["site"] == "l_PP" and q["site"] == "q_PP"
mp = l["cdm"]["fine_particle_msun"]
assert mp == q["cdm"]["fine_particle_msun"] and 24775 < mp < 24776
source = load("halo")
cases = load("ring_fields")
bound = load("bound")
dark = 1-.046/.272
G = 4.30091727003628e-6 * 1e18/3.0856775814913673e19
angles = np.arange(60,391,30)
R = angles*4040*np.pi/648000
grids = []
for c in cases:
    np.testing.assert_allclose(c["radii_kpc"], R, atol=1e-12, rtol=0)
    b,q = np.array([c["baryon_kms"],c["qumond_kms"]])**2*1e18/(3.0856775814913673e19*R)
    grids.append((c["height_kpc"], c["box_kpc"], c["mesh"], q-b))
assert len(grids)==8

with open("weights.csv") as file:
    raw = list(csv.DictReader(file))
rows = []
for mode in ("diagonal","exponential_1kpc"):
    for design in ("matched","all_triplets","above_cubic"):
        take = [row for row in raw if (row["correlation"],row["design"],row["mode"])==(mode,design,"shared")]
        assert [int(row["arcsec"]) for row in take] == angles.tolist()
        rows.append((mode,design,[float(row["weight_per_1e12th_m_s2"]) for row in take]))
W = np.array([row[2] for row in rows])
np.testing.assert_allclose(W@np.column_stack((np.ones_like(R),R)),0,atol=1e-11)


def enclosed(x):
    return np.log1p(x)-x/(1+x)


def kernel(R,s,mu,eps):
    # Full azimuthal mean of the inward radial force per Gm. mu = |cos(theta)|.
    u = s*np.sqrt(1-mu**2)
    plus = (R+u)**2 + (s*mu)**2 + eps**2
    minus = (R-u)**2 + (s*mu)**2 + eps**2
    x = 4*R*u/plus
    return (ellipk(x)+(R**2-s**2-eps**2)*ellipe(x)/minus)/(np.pi*R*np.sqrt(plus))


def check_kernel():
    phi = np.arange(65536)*2*np.pi/65536
    for s,mu in ((0.,0.),(1.,1.),(1.,.001),(1.0001,0.),(1.5,.034),(5.,.98)):
        u = s*np.sqrt(1-mu**2)
        eps = .004
        direct = np.mean((1-u*np.cos(phi))/((1-u)**2+2*u*(1-np.cos(phi))+(s*mu)**2+eps**2)**1.5)
        np.testing.assert_allclose(kernel(1.,s,mu,eps),direct,rtol=2e-9,atol=1e-12)


def quadrature_nodes(knots, order):
    x,w = np.polynomial.legendre.leggauss(order)
    v = np.unique(knots)
    size = np.diff(v)[:,None]*.5
    return (v[:-1,None]+size*(1+x)).ravel(), (size*w).ravel()


def integrate(eps, order):
    # Split at the ring radii, around the softening scale, and at each truncation.
    radii = R[:,None] + eps*np.array([-16,-4,-1,0,1,4,16])
    s,ws = quadrature_nodes(np.r_[0, radii[(radii>0)&(radii<r200.min())], 12,20,35,r200],order)
    mu,wm = quadrature_nodes(np.r_[0,eps/R.max()*np.array([.25,1,4,16]),1.],order)
    a = kernel(R[None,:,None],s[:,None,None],mu[None,None,:],eps)
    mean = a@wm
    # Independent derivative of the softened potential of a spherical shell.
    plus = np.hypot(R+s[:,None],eps)
    minus = np.hypot(R-s[:,None],eps)
    exact = 2*((R+s[:,None])/plus+(R-s[:,None])/minus)/(plus+minus)**2
    angular_error = np.max(abs(mean-exact)*R**2)
    p = ws*s/(s+rs[:,None])**2/enclosed(c200[:,None])*(s<r200[:,None])
    np.testing.assert_allclose(p.sum(axis=1),1.,atol=1e-10,rtol=0)
    # Integrate the full second moment over the same particle on all radii.
    moment = ((a*wm)@a.transpose(0,2,1)).reshape(len(s),-1)
    m = p@mean
    second = (p@moment).reshape(len(mass),len(R),len(R))
    cov = (second-m[:,:,None]*m[:,None,:])*(mass*mp*G**2)[:,None,None]
    assert np.linalg.eigvalsh(cov).min()>0
    return G*mass[:,None]*m, cov, angular_error


def record(name,data):
    with open(name+".csv","x",newline="") as file:
        writer = csv.DictWriter(file,fieldnames=data[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def span(a):
    return [float(np.min(a)),float(np.max(a))]


check_kernel()
halos = [(anchor,h) for anchor,group in source["observations"]["SPARC"]["anchors"].items() for h in group]
assert len(halos)==18 and source["distance_mpc"]==4.04
mass, r200, c200 = np.array([[p[k] for anchor,p in halos] for k in ("dmo_m200c_msun","r200c_kpc","c200c")])
mass *= dark
rs = r200/c200
def within(r):
    return mass[:,None]*enclosed(r/rs[:,None])/enclosed(c200[:,None])

np.testing.assert_allclose(within(5.92).ravel(),[p["outer_nfw_dark_mass_msun"] for _,p in halos])
true = G*within(R)/R**2
gaps = np.array([(diff-true)@W.T for _,_,_,diff in grids])
for j,(mode,design,_) in enumerate(rows):
    np.testing.assert_allclose(gaps[:,:,j].min(),bound[mode][design]["shared"]["lower"],atol=1e-10)
assert gaps.min()>0
counts = []
sizes = {}
for level in range(14,19):
    pm = mp/8**(level-14)
    values = np.column_stack([mass,within(R)[:,[0,2,8,-1]]])/pm
    sizes[level] = dict(particle_msun=pm, r200=span(values[:,0]), inner=span(values[:,1]),
                        first_matched=span(values[:,2]),last_matched=span(values[:,3]),outer=span(values[:,4]))
    for j,(anchor,p) in enumerate(halos):
        counts.append(dict(anchor=anchor,stellar=p["stellar_offset_dex"],concentration=p["concentration_offset_dex"],
                           level=level,mp_msun=pm,n200=values[j,0],**{f"n_{a}":v for a,v in zip(angles,within(R)[j]/pm)}))
record("counts",counts)

summary = dict(counts=sizes, quadrature={}, by_width={})
forecast = []
for cell_level in (19,20,21,22):
    eps = 1e5/.6736/2**cell_level
    coarse, small, check = integrate(eps,12)
    mean, cov, angular = integrate(eps,22)
    err = np.max(abs(mean/coarse-1))
    drift = np.max(np.abs(cov-small)/np.sqrt(cov.diagonal(axis1=1,axis2=2)[:,:,None]*
                                            cov.diagonal(axis1=1,axis2=2)[:,None,:]))
    summary["quadrature"][cell_level] = dict(relative_mean=err,normalized_covariance=drift,
                                            shell_error=angular,coarse_shell_error=check)
    assert err < 2e-6 and drift < 2e-4 and angular < 2e-6, summary["quadrature"]
    bias = (mean-true)@W.T
    noise = np.sqrt(np.diagonal(W@cov@W.T,axis1=1,axis2=2))
    out = dict(epsilon_pc=1000*eps)
    for j,(mode,design,_) in enumerate(rows):
        ratio = noise[:,j]/gaps[:,:,j]
        change = bias[:,j]/gaps[:,:,j]
        # Relative to the unsoftened contrast. The bias is not reduced by adding particles.
        out[mode+"_"+design] = dict(noise_L14=span(noise[:,j]),signal=span(gaps[:,:,j]),
                                    noise_to_gap_L14=span(ratio), bias_to_gap=span(change),
                                    worst_rms_to_gap={k:float(np.max(np.hypot(change,ratio/8**(.5*(k-14)))))
                                                      for k in range(14,19)})
        for i,(anchor,p) in enumerate(halos):
            for index,(height,box,mesh,_) in enumerate(grids):
                forecast.append(dict(epsilon_pc=eps*1000,anchor=anchor,stellar=p["stellar_offset_dex"],
                                     concentration=p["concentration_offset_dex"],height=height,box=box,mesh=mesh,
                                     correlation=mode,design=design,signal=gaps[index,i,j],
                                     halo_bias=bias[i,j],halo_noise_L14=noise[i,j],
                                     noise_to_gap_L14=ratio[index,i],bias_to_gap=change[index,i]))
    summary["by_width"][cell_level]=out
record("forecast",forecast)
print(json.dumps(summary,indent=2,allow_nan=False))
