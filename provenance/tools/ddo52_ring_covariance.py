#!/usr/bin/env python3
"""Post-hoc covariance of the already scored DDO 52 mock rotation speeds."""
import hashlib,json,sys
from pathlib import Path
import numpy as np

SEED=20261217
NBOOT=5000
MODELS=('qumond','nfw_plus_baryons','local_vector','smooth_null')
TARGET=np.array([36.,72.,108.])

def load_json_verified(path):
 root=Path(path)
 marker=(root/'COMPLETE').read_text().strip()
 if marker!='DDO52_FIELD_PAIR_COMPLETE':raise ValueError('Missing completion: '+str(root))
 entries={line.split(maxsplit=1)[1]:line.split(maxsplit=1)[0] for line in (root/'artifacts.sha256').read_text().splitlines()}
 data=(root/'recovery.json').read_bytes()
 if hashlib.sha256(data).hexdigest()!=entries.get('recovery.json'):raise ValueError('Changed recovery: '+str(root))
 return json.loads(data)

def run(manifest,plan):
 manifest=json.loads(Path(manifest).read_text());plan=json.loads(Path(plan).read_text())
 pairs=manifest['test']
 if len(pairs)!=36 or [a for a,b in pairs]!=plan['test'] or len(set(b for a,b in pairs))!=36:
  raise ValueError('Unexpected scored test sample')
 records={m:[] for m in MODELS};truth={m:[] for m in MODELS};noise=[]
 for seed,path in pairs:
  d=load_json_verified(path);c=d['common']
  if c['seed']!=seed or c['radial_kms']!=0 or c['weighting']!='natural' or c['response']!=1:
   raise ValueError('Unexpected seed or mock settings')
  noise.append(c['noise_sha256'])
  for m in MODELS:
   a=d['models'][m]
   if a['status']!='complete':raise ValueError(f'Failed fit {seed} {m}; do not drop it')
   radii=np.asarray(a['ring_inputs']['radius_arcsec'],float)
   idx=[int(np.flatnonzero(radii==r).item()) for r in TARGET]
   y=np.asarray(a['rotation_kms'],float)[idx];ref=np.asarray(a['ring_inputs']['c1_kms'],float)[idx]
   if not np.all(np.isfinite(y)) or not np.all(np.isfinite(ref)):raise ValueError('Nonfinite speeds')
   records[m].append(y);truth[m].append(ref)
 if len(set(noise))!=36:raise ValueError('Repeated noise seed hash')
 w=np.array([-.5,1.,-.5]);rng=np.random.default_rng(SEED)
 indices=rng.integers(0,len(pairs),size=(NBOOT,len(pairs)))
 result={}
 for m in MODELS:
  y=np.asarray(records[m]);target=np.asarray(truth[m])
  if not np.allclose(target,target[0],rtol=0,atol=1e-12):raise ValueError('Injections vary with seed')
  error=y-target;cov=np.cov(error,rowvar=False,ddof=1);diag=np.diag(np.diag(cov));sigma=np.sqrt(np.diag(cov))
  full=float(np.sqrt(w@cov@w));independent=float(np.sqrt(w@diag@w))
  if independent<=0 or np.any(sigma<=0):raise ValueError('Degenerate sample covariance')
  boots=[]
  for ix in indices:
   c=np.cov(error[ix],rowvar=False,ddof=1);v=float(w@c@w);d=float(w@np.diag(np.diag(c))@w)
   if d<=0 or v<0:raise ValueError('Degenerate bootstrap sample')
   boots.append(np.sqrt(v/d))
  result[m]={'seed_count':len(pairs),'mean_ring_error_kms':np.mean(error,axis=0).tolist(),
             'ring_std_kms':sigma.tolist(),'covariance_kms2':cov.tolist(),
             'correlation':(cov/np.outer(sigma,sigma)).tolist(),
             'bend_std_full_cov_kms':full,'bend_std_diagonal_kms':independent,
             'ratio_full_over_diagonal':full/independent,
             'ratio_seed_bootstrap_95_percentile':np.quantile(boots,[.025,.975]).tolist()}
 return {'note':'Exploratory post-hoc analysis of 36 previously scored noise draws for one synthetic DDO 52 setup. Not IC 1954 covariance or a confirmatory test.',
   'radii_arcsec':TARGET.tolist(),'bend_weights':w.tolist(),'bootstrap_seed':SEED,'bootstrap_samples':NBOOT,
   'model_results':result}

if __name__=='__main__':print(json.dumps(run(sys.argv[1],sys.argv[2]),indent=2,allow_nan=False))
