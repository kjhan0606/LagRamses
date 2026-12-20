"""Redistribute J124531 stars within fixed photometric annuli."""
import sys
import os
import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0,".")
import dense
from transfer import image,read
import csv


def write(file,rows):
    with open(file+".csv","x") as out:
        w = csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


name = "WALLABY J124531-003203"
prior = "constant_sfr_broad"
key = "5_"+prior
entry, = [x for x in read("rings") if x["name"]==name]
choice, = [x for x in read("selection") if x["name"]==name and x["prior"]==prior]
_,_,(src,stars,gas,_) = image(entry)
profile = gas[float(choice["strength"])]
beam = float(src["beam_major_arcsec"])
phot = sorted([x for x in stars if x["name"]==name and x["prior"]==prior and x["template_lines"]=="1"],
              key=lambda x:float(x["inner_arcsec"]))
edges = np.r_[0.,[float(x["outer_arcsec"])/beam for x in phot]]
surface = np.array([float(x["sigma_star_p50"]) for x in phot])
assert len(surface)==5 and np.all(surface>0.)
np.testing.assert_allclose(edges,np.arange(6))
# The independent coordinate is area / pi, in beam units squared.
area = edges**2
mass = np.r_[0.,np.cumsum(surface*np.diff(area))]
pchip = PchipInterpolator(area,mass)
anchors = pchip.derivative()(area)
# Match the unmodified surface density at the start of the outer taper.
anchors[-1] = surface[-1]
original = dense.surface_profiles
masses,changes,archive = [],[],{}
old = np.load("force.npz",allow_pickle=False)


def continuous(stellar,hydrogen,source,prior,radius,tail,half_box):
    ref,gas = original(stellar,hydrogen,source,prior,radius,tail,half_box)
    result = ref.copy()
    for j,density in enumerate(surface):
        use = (radius>=edges[j]) & (radius<edges[j+1])
        t = (radius[use]**2-area[j])/(area[j+1]-area[j])
        left,right = anchors[j:j+2]
        # A quadratic Bernstein surface is the derivative of a cubic
        # cumulative mass curve. Its endpoint values agree across rings.
        one = (1-t)**2*left+t*t*right
        basis = 2*t*(1-t)
        exact = 3*density-left-right
        # The continuous integral is exact for 'exact'. Adjust the
        # interior control value for the discrete cells actually used.
        mid = (ref[use].sum()-one.sum())/basis.sum()
        coeff = exact if method=="area" else mid
        probe = np.linspace(0,1,2049)
        values = left*(1-probe)**2+2*coeff*probe*(1-probe)+right*probe**2
        assert values.min()>=0 and np.isfinite(values).all()
        result[use] = one+coeff*basis
        discrete = result[use].sum()/ref[use].sum()-1
        continuum = (left+coeff+right)/(3*density)-1
        masses.append(dict(mesh=mesh,method=method,ring=j,mean=density,left=left,
                           right=right,mid=coeff,minimum=values.min(),
                           grid_error=discrete,area_error=continuum))
        assert abs(continuum if method=="area" else discrete)<1.e-12
    tail_mask = radius>=edges[-1]
    np.testing.assert_array_equal(result[tail_mask],ref[tail_mask])
    assert np.isfinite(result).all() and result.min()>=0
    return result,gas


for mesh,case in zip(("base","fine"),dense.CASES[:2]):
    old_b,old_q = old[key+"_"+mesh]
    for method in ("constant","grid","area"):
        print(mesh,method,flush=True)
        dense.surface_profiles = original if method=="constant" else continuous
        rows = dense.solve(stars,profile,src,prior,case,int(os.environ["SLURM_CPUS_PER_TASK"]))
        x,b,q = np.array([[p[k] for k in ("radius_beams","g_baryon_m_s2","g_qumond_m_s2")]
                          for p in rows]).T
        np.testing.assert_array_equal(x,old["radius"])
        assert np.isfinite([b,q]).all() and np.minimum(b,q)[x<=5].min()>0
        if method=="constant":
            np.testing.assert_allclose([b,q],[old_b,old_q],atol=1.e-20,rtol=1.e-8)
        archive[mesh+"_"+method] = np.array([b,q])
        for j in (31,63,95,127,159,191):
            changes.append(dict(mesh=mesh,method=method,beams=x[j],gbar=b[j],gQ=q[j],
                                delta_bar=b[j]/old_b[j]-1,delta_Q=q[j]/old_q[j]-1))
assert len(masses)==20
write("masses",masses)
write("changes",changes)
np.savez_compressed("forces.npz",radius=x,**archive)
print("STELLAR_FORCE_VERIFIED")
