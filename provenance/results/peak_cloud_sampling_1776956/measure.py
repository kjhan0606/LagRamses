"""Uniform-grid stellar source transfer for the observed pilot radial intervals."""
import csv
import json
from pathlib import Path
import re
import numpy as np

log=Path('rank_0.log').read_text()
def width(pattern):
    values=re.findall(pattern,log)
    assert values and all(int(n)==0 and float(w)==2**-13 for n,w in values)
    return float(values[0][1])
pilot=width(r'RAR_NATIVE_PARTICLE_MODEL_V1\s+(\d+)\s+baryon\s+(\S+)')
assert pilot==width(r'RAR_NATIVE_SINK_MODEL_V1\s+(\d+)\s+(\S+)')
box=100000/.6736
def response(k,b):
    # k in radians/cell. Project the centred force onto the wavevector.
    den=4*np.sum(np.sin(.5*k)**2,axis=-1)
    gradient=np.sum(k*np.sin(k),axis=-1)/den
    overlap=np.prod(np.sinc(k/(2*np.pi))*np.sinc(k*b/(2*np.pi)),axis=-1)
    return gradient*overlap,gradient*overlap**2

# Independent periodic overlap sum and mode solve for a wave along x.
# Integrate over source phases, then gather at independently sampled phases.
def check(b,period):
    n=128
    phase=128
    x=(np.arange(n*phase)+.5)/phase
    k=2*np.pi/period
    m=np.cos(k*x)/phase
    grid=np.zeros(n)
    weights=[]
    for j in range(-2,3):
        cell=np.floor(x).astype(int)+j
        f=np.maximum(0,np.minimum(x+b/2,cell+1)-np.maximum(x-b/2,cell))/b
        np.add.at(grid,cell%n,f*m)
        weights.append((cell%n,f))
    np.testing.assert_allclose(sum(w for _,w in weights),1.,atol=1e-13)
    lap=-4*np.sin(np.pi*np.fft.rfftfreq(n))**2
    lap[0]=1
    phi=np.fft.irfft(np.fft.rfft(grid)/lap)
    force=(np.roll(phi,1)-np.roll(phi,-1))/2
    gathered=sum(w*force[idx] for idx,w in weights)
    measured=[-2*k*np.mean(force*np.sin(k*(np.arange(n)+.5))),-2*k*np.mean(gathered*np.sin(k*x))]
    expected=response(np.array([k,0.,0.]),b)
    np.testing.assert_allclose(measured,expected,rtol=2e-5,atol=1e-10)
    return max(abs(np.array(measured)-expected))
err=max(check(b,p) for b in (1,2) for p in (4,8,16,32))
theta=np.linspace(0,np.pi/4,181)
dirs=np.stack([np.cos(theta),np.sin(theta),np.zeros_like(theta)],axis=1)
report=dict(pilot_z0_kpc=pilot*box,max_check_abs_error=err,design={})
with open('budget.tsv') as src,open('response.tsv','x') as dest:
    out=csv.writer(dest,delimiter='\t',lineterminator='\n')
    out.writerow('galaxy gap_kpc width_cells level dx_pc width_pc min_grid min_gather'.split())
    for row in csv.DictReader(src,delimiter='\t'):
        if float(row['ml'])!=.5:continue
        name=row['name']
        gap=float(row['gap_kpc'])
        scales=report['design'][name]={'gap_kpc':gap}
        # Infinite force resolution with the pilot cloud still fixed in box units.
        window=np.prod(np.sinc(dirs*pilot*box/(2*gap)),axis=1)
        scales["fixed_width_max_abs_grid"]=float(max(abs(window)))
        scales["fixed_width_max_gather"]=float(max(window**2))
        # One sign reversal across a gap defines a wavelength of twice the gap.
        for b in (1,2):
            thresholds={}
            for level in range(14,25):
                dx=box/2**level
                if dx>=gap:continue
                grid,gather=response(dirs*(np.pi*dx/gap),b)
                out.writerow([name,gap,b,level,1000*dx,b*1000*dx,min(grid),min(gather)])
                for label,values in [('grid',grid),('gather',gather)]:
                    for loss in (.05,.01):
                        if min(values)>=1-loss:
                            thresholds.setdefault(f'{label}_{loss}',dict(level=level,width_pc=b*dx*1000,
                                minimum_leaf_level=level-(b==2),response=min(values)))
            scales[str(b)]=thresholds
assert len(report['design'])==3
print(json.dumps(report,indent=2,allow_nan=False))
