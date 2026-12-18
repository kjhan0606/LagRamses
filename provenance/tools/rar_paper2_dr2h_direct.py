"""Isolated finite-thickness disc gravity from the azimuth-integrated Newton kernel."""
from pathlib import Path
import numpy as np
from scipy.special import ellipkm1,ellipe,roots_legendre
from rar_paper2_wallaby_force import read,PRIORS,G_SIGMA
from rar_paper2_wallaby_optical_geometry import write

def kernel(R,r,z):
    d2=(R+r)**2+z*z
    p=(R-r)**2+z*z
    return 2/(R*np.sqrt(d2))*(ellipkm1(p/d2)+(R*R-r*r-z*z)/p*ellipe(1-p/d2))

def weights(R,n,h):
    # Split every half beam at the gas nodes and stellar boundaries.
    # Sample the two cells adjacent to the integrable singularity more densely.
    t,w=roots_legendre(n)
    t,w=(t+1)/2,w/2
    r=[]; dr=[]
    edges=np.unique(np.r_[np.arange(0.,13.5,.5),limit,limit+(1. if h==.1 else 2.)])
    for a,b in zip(edges[:-1],edges[1:]):
        if a==R or a+.5==R:
            r.extend(R+(.5 if a==R else -.5)*t*t)
            dr.extend(t*w)
        else:
            r.extend(a+(b-a)*t)
            dr.extend((b-a)*w)
    r=np.array(r)
    z=36*h*t**2
    dz=72*t*w*np.exp(-z/h)
    grav=kernel(R,r[:,None],z)@dz*r*np.array(dr)*G_SIGMA*.01
    return r,grav

# Check the analytic ring against direct angular integration away from the singularity.
theta=2*np.pi*np.arange(16384)/16384
for R,r,z in ((.5,1.7,.1),(.5,.3,.02),(1.5,1.5,.3)):
    direct=2*np.pi*np.mean((R-r*np.cos(theta))/(R*R+r*r-2*R*r*np.cos(theta)+z*z)**1.5)
    np.testing.assert_allclose(kernel(R,r,z),direct,rtol=1e-11)
base=Path("provenance/results")
source=read(base/"rar_p2_dr2h_select_1773332/candidates.csv")[0]
name=source["name"]
assert name=="WALLABY J125956-192430"
beam=float(source["beam_major_arcsec"])
limit=float(source["supported_radius_arcsec"])/beam
stars=read(base/"rar_p2_dr2h_sps_1773341/stellar_mass_profiles.csv")
gas=[r for r in read(base/"rar_p2_dr2h_hi_1773203/hi_profiles.csv") if r["name"]==name]
rows=[]
for R in (.5,1.5):
    for h,tail in ((.1,1.),(.2,2.)):
        for n in (48,96):
            r,g=weights(R,n,h)
            for prior in PRIORS:
                star=[s for s in stars if s["name"]==name and s["prior"]==prior and s["template_lines"]=="1"]
                assert len(star)==9
                density=np.array([float(s["sigma_star_p50"]) for s in star])
                st=density[np.minimum(r.astype(int),len(star)-1)]*np.clip(1-(r-len(star))/tail,0,1)
                for variant in sorted({s["variant"] for s in gas}):
                    subset=[s for s in gas if s["variant"]==variant]
                    radii=np.array([float(s["radius_arcsec"])/beam for s in subset])
                    assert np.all(np.diff(radii)>0) and radii[-1]>limit+tail
                    hi=1.36*np.interp(r,radii,[float(s["sigma_hi_msun_pc2"]) for s in subset])
                    hi*=np.clip(1-(r-limit)/tail,0,1)

                    rows.append(dict(radius=R,height=h,order=n,prior=prior,variant=variant,
                        stellar=g@st,gas=g@hi,total=g@(st+hi)))
assert len(rows)==112
write(Path("integral.csv"),rows)
for R in (.5,1.5):
    coarse,fine=([r["total"] for r in rows if r["radius"]==R and r["order"]==n] for n in (48,96))
    print(R,"range",min(fine),max(fine),"outward",sum(x<0 for x in fine),"/",len(fine),
          "quadrature change",max(abs(np.subtract(coarse,fine))))
