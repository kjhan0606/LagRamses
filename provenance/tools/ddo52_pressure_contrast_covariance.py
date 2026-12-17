#!/usr/bin/env python3
"""Post-hoc exact covariance of recovered pressure-corrected log acceleration."""
import json,sys
from pathlib import Path
import numpy as np
from ddo52_ring_covariance import load_json_verified, MODELS, SEED, NBOOT, TARGET


def run(manifest_path,plan_path):
 manifest=json.loads(Path(manifest_path).read_text());plan=json.loads(Path(plan_path).read_text())
 pairs=manifest['test']
 if len(pairs)!=36 or [a for a,b in pairs]!=plan['test'] or len(set(b for a,b in pairs))!=36:
  raise ValueError('Unexpected scored test sample')
 log_r=np.log10(TARGET);wr=(log_r[1]-log_r[0])/(log_r[2]-log_r[0]);w=np.array([wr-1.,1.,-wr])
 values={m:[] for m in MODELS};injected={m:[] for m in MODELS};noise=[]
 for seed,path in pairs:
  data=load_json_verified(path);c=data['common']
  if c['seed']!=seed or c['radial_kms']!=0 or c['weighting']!='natural' or c['response']!=1:
   raise ValueError('Unexpected seed or mock settings')
  noise.append(c['noise_sha256'])
  for model in MODELS:
   a=data['models'][model]
   if a['status']!='complete':raise ValueError(f'Failed fit {seed} {model}; do not drop it')
   radii=np.asarray(a['ring_inputs']['radius_arcsec'],float)
   idx=[int(np.flatnonzero(radii==r).item()) for r in TARGET]
   v=np.asarray(a['rotation_kms'],float)[idx]
   fit=a['pressure'];sigma=fit['dispersion_km_s'];core=fit['core_arcsec'];scale=fit['scale_arcsec']
   if fit['at_parameter_bound'] or not np.all(np.isfinite([sigma,core,scale])) or min(sigma,core,scale)<=0:
    raise ValueError('Invalid pressure fit')
   t=TARGET/scale;pressure=sigma**2*t*np.exp(t-np.logaddexp(np.log(core),t))
   acc=(v*v+pressure)/TARGET
   if not np.all(np.isfinite(acc)&(acc>0)):raise ValueError('Invalid corrected acceleration')
   loga=np.log10(acc);contrast=float(w@loga)
   if abs(contrast-a['estimated_pressure_dex'])>1.e-11:raise ValueError('Reconstructed contrast disagrees')
   values[model].append(loga);injected[model].append(float(a['force_dex']))
 if len(set(noise))!=36:raise ValueError('Repeated noise hash')
 rng=np.random.default_rng(SEED);indices=rng.integers(0,len(pairs),size=(NBOOT,len(pairs)));result={}
 for model in MODELS:
  y=np.asarray(values[model]);truth=np.asarray(injected[model])
  if not np.allclose(truth,truth[0],rtol=0,atol=1e-12):raise ValueError('Changing injected force')
  cov=np.cov(y,rowvar=False,ddof=1);diag=np.diag(np.diag(cov));std=np.sqrt(np.diag(cov))
  full=float(np.sqrt(w@cov@w));independent=float(np.sqrt(w@diag@w))
  if independent<=0 or np.any(std<=0):raise ValueError('Degenerate covariance')
  actual=float(np.std(y@w,ddof=1))
  if not np.isclose(actual,full,rtol=1e-12,atol=1e-14):raise ValueError('Contrast covariance mismatch')
  boots=[]
  for ix in indices:
   c=np.cov(y[ix],rowvar=False,ddof=1);v=float(w@c@w);d=float(w@np.diag(np.diag(c))@w)
   if d<=0 or v<0:raise ValueError('Degenerate bootstrap sample')
   boots.append(np.sqrt(v/d))
  result[model]={'seed_count':len(pairs),'injected_force_contrast_dex':float(truth[0]),
   'mean_recovered_contrast_dex':float(np.mean(y@w)),
   'mean_minus_injected_contrast_dex':float(np.mean(y@w)-truth[0]),
   'log_acceleration_std_dex':std.tolist(),'covariance_dex2':cov.tolist(),
   'correlation':(cov/np.outer(std,std)).tolist(),'contrast_std_full_cov_dex':full,
   'contrast_std_diagonal_dex':independent,'ratio_full_over_diagonal':full/independent,
   'ratio_seed_bootstrap_95_percentile':np.quantile(boots,[.025,.975]).tolist()}
 return {'note':'Post-hoc analysis of previously scored DDO 52 mocks, not actual measurement errors or a new blind test.',
   'radii_arcsec':TARGET.tolist(),'contrast_weights_log_r':w.tolist(),'bootstrap_seed':SEED,
   'bootstrap_samples':NBOOT,'model_results':result}

if __name__=='__main__':print(json.dumps(run(sys.argv[1],sys.argv[2]),indent=2,allow_nan=False))
