"""Synthesize beam-averaged NGC 5105 spectra without observed velocities."""
import hashlib
import json
from itertools import product
from pathlib import Path
import numpy as np
from scipy.linalg import toeplitz, solve_triangular
from scipy.special import ndtr
from rar_outer_speed import (geometries, read, write, targets, fits, sky_axes, RAYS, wafiles, wa, HELIUM_FACTOR)
from kernels import G, flatten

target = "NGC5105"
name = targets[target]["id"]
m, = (x for x in wafiles if x["name"]==name)
p = wa/"dr2_mom0"/m["file"]
assert p.name.endswith("_mom0.fits") and hashlib.sha256(p.read_bytes()).hexdigest()==m["sha256"]
hdr = fits.getheader(p)
def rows(f):
    return read(Path(f))
meta, = (x for x in rows("metadata.csv") if x["name"]==name)
assert meta["id"]=="65" and meta["qflag"]=="0.0" and meta["f_sum"]==meta["f_sum_corr"]
record, = (x for x in rows("frame.csv") if x["name"]==name)
assert record["disposition"]=="prior_imaging_subset"
rms = float(meta["rms"])
channel = 18518.5185
dv = 299792.458*channel/float(meta["freq"])
assert .001<rms<.003 and 3.<dv<5.
galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,scale = next(
    row for row in geometries(intermediate=True) if row[:2]==(target,"HI"))
shape, = (x for x in rows("stellar.csv") if x["galaxy"]==target)
q0,pa = float(shape["q_hi"]),float(shape["pa_hi"])
x,y = hx[0],q0*hx[1]
major,minor = [float(hdr[k])*3600. for k in ("BMAJ","BMIN")]
beamrot = sky_axes(hdr["BPA"])@sky_axes(pa).T
xy = beamrot@np.stack([x,y])
uv = np.vstack([RAYS,-RAYS])
data = np.load("discs.npz",allow_pickle=False)
arc,angles = data["arc"],data["angles"]
assert np.array_equal(arc,np.arange(40,69,4))
where = (beamrot@np.diag([1.,q0])@uv.T)[:,:,None]*arc
where = where.transpose(0,2,1).reshape(2,-1)
def dist2(a,b):
    return (((a[:,:,None]-b[:,None,:])/np.array([major,minor])[:,None,None])**2).sum(axis=0)
beam = np.exp(-4*np.log(2.)*dist2(where,xy))
f = np.sqrt(1-q0*q0)*uv[:,0]
ang = len(RAYS)
assert ang==11 and len(f)==22
collapse = np.kron(np.eye(16),np.abs(f[None,:ang])/np.abs(f[:ang]).sum())
# The mass conversion includes pixel area divided by the integral of the beam.
# Divide by the common gas conversion to recover Jy/beam Hz for a normalized smoothing kernel.
brightness = hm/(HELIUM_FACTOR*2.12*(1000*scale)**2)
spatial = (collapse@beam)*brightness
den = ((beam@brightness).reshape(len(arc),-1)@(f*f))
assert np.all(den>0.)
cw = (np.abs(f[:ang]).sum()/den)[:,None]*np.array([1.,-1.])[None,:]
cov = rms**2 * (collapse@np.exp(-2*np.log(2.)*dist2(where,where))@collapse.T)
ls = np.linalg.cholesky(cov)
# 153 channels centred at zero, with a guard on each side for the response.
v = dv*np.arange(-76,77)
edges = dv*np.arange(-77.5,78.5)
smooth = np.zeros((len(v),len(v)+2))
for j,a in enumerate([.25,.5,.25]):
    np.fill_diagonal(smooth[:,j:],a)
group = np.kron(np.eye(len(v)//3),np.ones((1,3)))
spec = group@smooth
covspec = spec@spec.T/.375
lt = np.linalg.cholesky(covspec)
np.testing.assert_allclose(smooth@smooth.T/.375,toeplitz(np.r_[1.,2/3,1/6,np.zeros(len(v)-3)]))
np.testing.assert_allclose(group@toeplitz(np.r_[1.,2/3,1/6,np.zeros(len(v)-3)])@group.T,covspec)
evaluation = np.arange(-2600,2601)*.1
maps = {}
for sigma in [7.,10.,13.]:
    prob = np.diff(ndtr((edges[None,:]-evaluation[:,None])/sigma),axis=1)
    maps[sigma] = prob@spec.T/channel
disc = [row for row in rows("grid.csv") if int(row["n"])==512]
saved = rows("aligned.csv")
assert len(disc)==18
curves,archive,geometry = {},[],{}
for left,right in product((0.,-.05,.05),repeat=2):
    # Invert the sky projection for a continuous tilted ring, at fixed position angle.
    ring = phase.copy()
    for _ in range(48):
        q = q0+np.interp(ring,[40.,68.],[left,right])
        ring = np.hypot(x,y/q)
    np.testing.assert_allclose(q,q0+np.interp(ring,[40.,68.],[left,right]),atol=2.e-9,rtol=0.)
    assert np.min(q)-np.abs(right-left)*68/28>0.
    geometry[left,right] = ring,np.sqrt(1-q*q)*x/np.maximum(ring,1.e-12)
halos = {}
for i,run in enumerate(("m12r_res7100","m12z_res4200")):
    host = json.loads(Path(f"host{i}.json").read_text())
    assert host["run"]==run
    raw = np.load(f"enclosed{i}.npz",allow_pickle=False)
    cyl = np.load(f"cyl{i}.npz",allow_pickle=False)
    limit = min(60.,host["min_coarse_kpc"])-.1
    for row in disc:
        key = row["case"]
        rad = data["radius"+key]
        key2 = (run,row["D"])
        if key2 not in halos:
            assert max(rad)<limit
            halo = G*np.interp(rad,raw["radius"],raw["mass"][1])/rad
            halos[key2] = halo+flatten(rad,cyl["mass"],float(cyl["step"]),limit,.12)
        curves[key,run] = np.sqrt(data["vb2"+key]+halos[key2])
        curves[key,"Q"] = np.sqrt(data["vq2"+key])
print("donors ready",flush=True)

def whiten(a):
    left = solve_triangular(ls,a,lower=True)
    return solve_triangular(lt,left.T,lower=True).T

templates,labels,checks = [],[],[]
for key,model in curves:
    item, = (row for row in disc if row["case"]==key)
    curve = curves[key,model]
    if model=="Q":
        ref = data["target"+key]
    else:
        ref = np.array([float(t["v"]) for t in saved if t["run"]==model and
                        t["case"]==key and t["model"]=="aligned"])
    combined = data["response"]@curve
    np.testing.assert_allclose(combined,ref,atol=1.e-7,rtol=0.)
    for (left,right),(ring,proj) in geometry.items():
        los = proj*np.interp(ring,np.r_[0.,angles],np.r_[0.,curve])
        assert np.max(abs(los))<240.
        if left==right==0:
            predicted = ((spatial@los).reshape(8,2)*cw).sum(axis=1)
            np.testing.assert_allclose(predicted,ref,atol=1.e-7,rtol=0.)
            checks.append(float(np.max(np.abs(predicted-ref))))
        pos = los*10.+2600.
        low = pos.astype(int)
        frac = (pos-low)[:,None]
        for sigma,table in maps.items():
            spectra = spatial@((1.-frac)*table[low]+frac*table[low+1])
            np.testing.assert_allclose(channel*spectra.sum(axis=1),spatial.sum(axis=1),rtol=1.e-6)
            if left==right==0 and sigma==10.:
                prob = np.diff(ndtr((edges[None,:]-los[:,None])/sigma),axis=1)
                full = spatial@(prob@smooth.T)
                recovered = ((full@v).reshape(8,2)*cw).sum(axis=1)
                np.testing.assert_allclose(recovered,ref,atol=1.e-5,rtol=0.)
                assert np.linalg.norm(whiten(spectra-full@group.T/channel))<.01
                archive.append(np.stack([ref,recovered]))
            templates.append(whiten(spectra).ravel())
            labels.append(dict(id=len(labels),model=model,case=key,D=item["D"],ml=item["ml"],gas=item["gas"],
                               left=left,right=right,sigma=sigma))
    print(key,model,flush=True)
assert len(labels)==1458 and len(checks)==54 and len(archive)==54
np.savez_compressed("templates.npz",X=templates,cov=cov,covspec=covspec,checks=archive,v=v,
                    spatial=spatial,phase=phase,x=x,y=y,f=f,cw=cw,angles=angles)
write("labels",labels)
report = dict(dv=dv,channel=channel,rms=rms,q=q0,pa=pa,bmaj=major,bmin=minor,bpa=hdr["BPA"],
              first_template_group_peak_jy=float(np.max(ls@np.array(templates[0]).reshape(16,-1)@lt.T)),
              spatial_condition=float(np.linalg.cond(cov)),spectral_condition=float(np.linalg.cond(covspec)),
              max_projection_error=max(checks),max_moment_error=float(np.max(np.abs(np.diff(archive,axis=1)))),
              n_source=len(hm),n_templates=len(labels),n_channels=len(v),n_group=group.shape[0])
Path("report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
print("M12_SPECTRA_VERIFIED")
