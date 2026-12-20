"""Locate failed streaming solutions and measure selection on a fixed QUMOND/NFW experiment."""
import json
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,".")
from fixed import read, write, ARCSEC, KPC, G, PRIORS

def load(file):
    return np.load(file+".npz",allow_pickle=False)

def meta(file):
    return json.loads(Path(file+".json").read_text())

def median(x):
    return np.median(x) if len(x) else ""

bank,ops,force,draw = map(load,("halo","operator","force","DR1-draws"))
order = meta("DR1-contract")["candidate_order"]
sigma = np.random.default_rng(20261220).choice([7.,10.,13.],4096)
# Field, prior, fit, input profile, true structure, fit structure,
# injected label, survey (512 calibration then 512 evaluation), fitted label.
family = load("family")["lp"]
exclusions,selection = [],[]
for row in read("support"):
    if int(row["velocity_fail"])==0:
        continue
    i,name,prior,halo = int(row["index"]),row["name"],row["prior"],row["halo"]
    assert i in (2,5) and int(row["window_fail"])==0
    key = f"{i}_{prior}"
    raw = bank[key+"_raw"]
    d = draw[f"candidate{order.index(name)}_{prior}_distance_mpc"][raw]
    star, = [float(x["enclosed_stellar_mass_per_DA_Mpc2"]) for x in read("stellar")
             if x["template_lines"]=="1" and x["prior"]==prior and x["name"]==name]
    mass = meta("host" if halo=="m11q" else halo)["Mstar90"]
    dm = load("enclosed" if halo=="m11q" else halo)
    radial,radius,intensity,slope = [ops[k+str(i)] for k in ("radial","radius","intensity","slope")]
    b = np.interp(radial,np.r_[0.,force["radius"]],np.r_[0.,force[key+"_fine"][0]])*KPC/1.e6
    eligible = (abs(np.log10(star*d*d/mass))<=.3)&(d*radius.min()*1.e3/ARCSEC>=.01)&(d*radius.max()*1.e3/ARCSEC<=20.)
    assert eligible.sum()==int(row["both"])
    sig = sigma[raw]
    fail = np.zeros(len(d),bool)
    record = np.full((len(d),5),np.nan)
    for k in np.flatnonzero(eligible):
        r = d[k]*radius*1.e3/ARCSEC
        v2 = r*b+G*np.interp(r,dm["radius"][:2000],dm["dm_mass"][:2000])/r
        corrected = v2+sig[k]**2*slope
        bad = corrected<=0
        fail[k] = bad.any()
        if fail[k]:
            j = np.argmin(corrected)
            record[k] = (r[j],radial[j],intensity[bad].sum()/intensity.sum(),v2[j],slope[j])
    assert fail.sum()==int(row["velocity_fail"])
    np.testing.assert_array_equal(np.flatnonzero(eligible & ~fail),bank[key+"_"+halo+"_ix"])
    base = dict(index=i,name=name,prior=prior,halo=halo)
    for s in (7,10,13):
        mask = eligible & (sig==s)
        subset = record[mask & fail]
        exclusions.append(dict(**base,sigma=s,n=mask.sum(),fail=len(subset),
            min_radius_kpc=median(subset[:,0]),min_radius_beams=median(subset[:,1]),
            affected_flux=median(subset[:,2]),vc2=median(subset[:,3]),slope=median(subset[:,4])))
    # No FIRE prediction is assigned to rejected draws. Measure the change
    # of composition using the existing, valid NFW comparison for each.
    lp = family[i-1,PRIORS.index(prior),1]
    z = np.logaddexp(lp[...,0],lp[...,1])
    delta = z[:,:,0]-z[:,:,1]
    smooth = delta[:3,1,:,:512].max(axis=0)
    cut = np.sort(smooth,axis=-1)[:,487].max()
    for g,truth in enumerate(("Q","NFW")):
        hits = delta[:,:,g,512:]>cut
        for label,mask in (("eligible",eligible),("kept",eligible & ~fail),("excluded",fail)):
            selected = mask[1536:]
            selection.append(dict(**base,truth=truth,subset=label,n=selected.sum(),cut=cut,
                median_sigma=median(sig[1536:][selected]),median_distance=median(d[1536:][selected]),
                stable=hits[:,0,selected].all(axis=0).sum(),any_false=hits[:,1,selected].any(axis=0).sum()))
assert len(exclusions)>0 and len(selection)==2*len(exclusions)
write("exclusions",exclusions)
write("selection",selection)
print("HI_SUPPORT_VERIFIED")
