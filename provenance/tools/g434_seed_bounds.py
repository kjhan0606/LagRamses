"""Conditional single-cell BH mass bounds for the Group 434 zoom."""
import csv
import hashlib
import math
from pathlib import Path
import re
from lcdm_g434_sampling import plan, RESULTS, X, MH, MPC, RHOC, MSUN

source=Path("patch/lagRamses/sink_particle.kjhan.f90").read_bytes()
assert hashlib.sha256(source).hexdigest()=="001037b81993b36bc6cd8cdbbc40e075b4e6462333f13b8bd9ff50b23e4245c4"
deck=(RESULTS/"lcdm_g434_twelve_1753530/effective.nml").read_bytes()
assert hashlib.sha256(deck).hexdigest()=="004668fafbd945f64942b107e63ca91b5e9cb56e2648fe25b24db71bddfab386"
def value(key):
    val,=re.findall(r"(?m)^\s*"+key+r"=(\S+)",deck.decode())
    return float(val)
om,h,star=value("omega_m"),value("h0")/100,value("n_star")
survey=plan()
box=survey["box_mpc"]
assert star==1 and value("boxlen")==1
# Mseed in the code is multiplied by 2e33 grams, even for a partial seed.
cap=1.e5*2.e33/MSUN
def bounds(L,a,c):
    length=box*MPC*a
    density=om*RHOC*h*h/a**3
    velocity=length*(100*h*1.e5/MPC)/a**2
    dx=2.**(-L)
    Gcode=3*om*a/(8*math.pi)
    nunit=density*X/MH
    jeans=(c*1.e5/velocity)**2*math.pi/(4*dx)**2/Gcode*nunit
    per_n=(dx*length)**3*MH/(X*MSUN)
    first=max(star,jeans)
    full=max(first,cap/per_n+jeans/4)
    def seed(n):
        if n<first:
            return 0.
        return min((n-jeans/4)*per_n,cap)
    assert math.isclose(seed(full),cap,rel_tol=1.e-12)
    if full>first:
        assert seed((first+full)/2)<cap
    assert seed(first*.999)==0 and min(.75*first*per_n,cap)<=seed(first)*(1+1e-12)
    return dict(level=L,a=a,pc=dx*length/MPC*1.e6,sqrt_P_rho_kms=c,
                jeans_nH=jeans,first_nH=first,full_nH=full,first_seed_Msun=seed(first),
                fraction=seed(first)/cap,stellar_floor_Msun=star*per_n,
                stellar_quanta_equivalent=star*per_n/survey["stellar_quantum_msun"])

with open("bounds.csv","x") as f:
    writer=None
    for L in range(17,22):
        for a in (.25,.5,1.):
            for c in (1.,3.,10.):
                row=bounds(L,a,c)
                same=bounds(L+1,2*a,c) if a<1 else bounds(L-1,a/2,c)
                for k in ("jeans_nH","full_nH","fraction","stellar_floor_Msun"):
                    assert math.isclose(row[k],same[k],rel_tol=1.e-12)
                if writer is None:
                    writer=csv.DictWriter(f,fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
