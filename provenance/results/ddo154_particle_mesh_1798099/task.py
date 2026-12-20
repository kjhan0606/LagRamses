"""Test one fixed radial statistic using CIC on a uniform periodic mesh."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
from scipy.stats import qmc
from solver import poisson, reflect

G = 4.30091727003628e-6 * 1e18/3.0856775814913673e19
angles = np.arange(60,391,30)
R = angles*4040*np.pi/648000
with open("weights.csv") as f:
    rows = [x for x in csv.DictReader(f) if (x["correlation"],x["design"],x["mode"]) ==
            ("diagonal","matched","shared")]
assert [int(x["arcsec"]) for x in rows] == angles.tolist()
w = np.array([float(x["weight_per_1e12th_m_s2"]) for x in rows])
keep = w != 0
w,R = w[keep],R[keep]
assert len(R)==7


def kernel(n,dx,nt):
    # Scatter the measurement to potential cells and invert the symmetric
    # Laplacian once. Reflection folds the response, never the density noise.
    rhs = np.zeros((n,n,n))
    t = (np.arange(nt)+.5)*(np.pi/2)/nt
    unit = np.array([np.cos(t),np.sin(t)])
    for weight,radius in zip(w,R,strict=True):
        u = radius*unit/dx-.5
        ij = np.floor(u).astype(int)
        fx,fy = u-ij
        for i,a in enumerate((1-fx,fx)):
            for j,b in enumerate((1-fy,fy)):
                for shift,factor in ((1,8),(-1,-8),(2,-1),(-2,1)):
                    value = weight*a*b*factor/(12*dx*nt)
                    np.add.at(rhs[:,:,0],(reflect(ij[0]+i+shift,n),reflect(ij[1]+j,n)),value*unit[0])
                    np.add.at(rhs[:,:,0],(reflect(ij[0]+i,n),reflect(ij[1]+j+shift,n)),value*unit[1])
    assert abs(rhs.sum()) < 1e-11
    # One copy of each cell among eight reflected octants.
    return poisson(rhs,2,dx=dx)*(4*np.pi*G/(8*dx**3))


def read(K,dx,xyz):
    return map_coordinates(K, np.abs(xyz)/dx-.5, order=1,mode="reflect",prefilter=False)


def forward(n,dx,nt,xyz,mass):
    # Independent, full periodic cube with no reflection or imposed symmetry.
    N = 2*n
    a = xyz/dx+n-.5
    ijk = np.floor(a).astype(int)
    t = a-ijk
    rhs = np.zeros((N,N,N))
    for offsets in np.ndindex(2,2,2):
        u = np.array(offsets)[:,None]
        np.add.at(rhs,tuple((ijk+u)%N),mass*np.prod(np.where(u,t,1-t),axis=0))
    np.testing.assert_allclose(rhs.sum(),mass.sum())
    lam = -4*np.sin(np.pi*np.arange(N)/N)**2/dx**2
    denom = lam[:,None,None]+lam[None,:,None]+lam[None,None,:n+1]
    spec = fft.rfftn(rhs)
    spec[0,0,0] = 0
    denom[0,0,0] = 1
    phi = fft.irfftn(spec/denom)*(4*np.pi*G/dx**3)
    t = (np.arange(4*nt)+.5)*np.pi/(2*nt)
    unit = np.array([np.cos(t),np.sin(t),np.zeros_like(t)])
    loc = unit[:,None,:]*R[None,:,None]/dx+n-.5
    acc = np.zeros(loc.shape[1:])
    for axis in (0,1):
        d = (8*(np.roll(phi,-1,axis)-np.roll(phi,1,axis))
             -(np.roll(phi,-2,axis)-np.roll(phi,2,axis)))/(12*dx)
        acc += unit[axis]*map_coordinates(d,loc,order=1,mode="grid-wrap",prefilter=False)
    return w@acc.mean(axis=1)


def f(x):
    return np.log1p(x)-x/(1+x)


def points(draw):
    # Draw from the enclosed mass distribution, truncated at 15 kpc.
    p = np.interp(draw[:,0],cdf,radii)
    z = draw[:,1]
    xy = p*np.sqrt(1-z*z)
    a = draw[:,2]*np.pi/2
    return np.array([xy*np.cos(a),xy*np.sin(a),p*z])


rng = np.random.default_rng(1798088)
test = kernel(24,.5,256)
errors = []
for xyz in (rng.uniform(-11.9,11.9,(3,3000)),rng.uniform(-6,6,(3,100))):
    mass = rng.uniform(.1,3,len(xyz.T))*1e6
    expected = forward(24,.5,256,xyz,mass)
    measured = read(test,.5,xyz)@mass
    errors.append(abs(expected-measured))
    np.testing.assert_allclose(measured,expected,rtol=1e-10,atol=1e-12)

anchor = "sparc_m_l_0p5"
params = json.loads(Path("halo.json").read_text())
p, = [x for x in params["observations"]["SPARC"]["anchors"][anchor]
      if x["stellar_offset_dex"]==x["concentration_offset_dex"]==0]
rs = p["r200c_kpc"]/p["c200c"]
M = p["dmo_m200c_msun"]*params["dark_fraction_of_dmo_halo"]*f(15/rs)/f(p["c200c"])
radii = np.linspace(0,15,2**18+1)
cdf = f(radii/rs)/f(15/rs)
smooth = w@(G*M*f(R/rs)/f(15/rs)/R**2)
mp = json.loads(Path("l.json").read_text())["cdm"]["fine_particle_msun"]
N = int(round(M/mp))
with open("forecast.csv") as stream:
    base = [row for row in csv.DictReader(stream) if row["anchor"]==anchor and
            float(row["stellar"])==float(row["concentration"])==0 and
            row["correlation"]=="diagonal" and row["design"]=="matched" and
            row["mesh"]=="1024" and row["box"]=="64" and row["height"]=="0.65"]
assert len(base)==4
signal = float(base[0]["signal"])
fields = json.loads(Path("ring_fields.json").read_text())
disc, = [c for c in fields if (c["mesh"],c["box_kpc"],c["height_kpc"])==(1024,64,.65)]
difference = (np.array(disc["qumond_kms"])**2-np.array(disc["baryon_kms"])**2)[keep]
np.testing.assert_allclose(w@(difference*1e18/(3.0856775814913673e19*R))-smooth,signal,atol=1e-11)
output = dict(errors=errors, independent_draws=96, samples_per_draw=N, m15=M,
              particle_mass=M/N, unsoftened=smooth, gap=signal, grids=[])
with open("samples.csv","x",newline="") as stream:
    wr = csv.writer(stream,lineterminator="\n")
    wr.writerow(["level","nside","sample","halo_shift","sobol_mean_shift","sobol_sigma"])
    for lvl,n in [(19,64),(19,128),(20,128),(20,256),(21,256),(21,512),(22,512)]:
        dx = 1e5/.6736/2**lvl
        assert n*dx > 15
        K = kernel(n,dx,2048)
        means, noise = [], []
        draws = []
        rng = np.random.default_rng(1798088)
        for i in range(96):
            # Repeat the same positions across meshes and box sizes.
            value = read(K,dx,points(rng.random((N,3))))
            draws.append(M*value.mean()-smooth)
            if i<16:
                u = qmc.Sobol(3,seed=8055+i).random_base2(19)
                h = read(K,dx,points(u))
                means.append(M*h.mean()-smooth)
                noise.append(M*h.std()/np.sqrt(N))
            wr.writerow([lvl,2*n,i,draws[i],means[i] if i<16 else "",noise[i] if i<16 else ""])
        del K
        sigma = np.mean(noise)
        mc = np.std(draws,ddof=1)
        assert abs(np.mean(draws)-np.mean(means))<5*sigma/np.sqrt(len(draws))
        assert .65 < mc/sigma < 1.4
        bias = np.mean(means)
        output["grids"].append(dict(level=lvl, nside=2*n, box_kpc=2*n*dx, dx_pc=dx*1000,
            mc_sigma_over_gap=mc/signal, noise_over_gap=sigma/signal, bias_over_gap=bias/signal,
            bias_se_over_gap=np.std(means,ddof=1)/4/signal,
            rms_over_gap={L:np.hypot(bias,sigma*8**((14-L)/2))/signal for L in (14,15,16)}))
print(json.dumps(output,allow_nan=False,indent=2))
