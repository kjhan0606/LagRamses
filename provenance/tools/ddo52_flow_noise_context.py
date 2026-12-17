#!/usr/bin/env python3
"""Compare one paired flow response with existing zero-flow mock noise scatter."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
from ddo52_ring_covariance import load_json_verified

EXPECTED='14274ab278c851593ca9e137f6cd45aca957ea9136358cc6d094a6ef7facea0c'
SEED=20261217
NBOOT=5000

def metrics(rec):
 if any(rec['models'][m]['status']!='complete' for m in ('qumond','nfw_plus_baryons','local_vector','smooth_null')):
  raise ValueError('Incomplete fit; do not omit')
 return {'q_minus_nfw':rec['qumond_minus_nfw']['estimated_pressure_dex'],
         'q_minus_local':rec['local_control']['qumond_minus_local']['estimated_pressure_dex'],
         'smooth':rec['models']['smooth_null']['estimated_pressure_dex']}

def run(manifest_path,plan_path,flow_path):
 manifest=json.loads(Path(manifest_path).read_text());plan=json.loads(Path(plan_path).read_text());pairs=manifest['test']
 if len(pairs)!=36 or [p[0] for p in pairs]!=plan['test'] or len({p[1] for p in pairs})!=36:raise ValueError('Unexpected scored split')
 raw=Path(flow_path).read_bytes()
 if hashlib.sha256(raw).hexdigest()!=EXPECTED:raise ValueError('Changed fixed flow analysis')
 flow=json.loads(raw);results={k:[] for k in ('q_minus_nfw','q_minus_local','smooth')};noise=[]
 for seed,path in pairs:
  rec=load_json_verified(path);common=rec['common']
  if common['seed']!=seed or common['radial_kms']!=0 or common['weighting']!='natural' or common['response']!=1:
   raise ValueError('Unexpected mock')
  noise.append(common['noise_sha256'])
  for k,v in metrics(rec).items():
   if v is None or not np.isfinite(v):raise ValueError('Missing recovery')
   results[k].append(v)
 if len(set(noise))!=36:raise ValueError('Repeated noise hash')
 def flowmetrics(case):
  if not case['available']:raise ValueError('Missing flow case')
  return {'q_minus_nfw':case['qumond_minus_nfw']['estimated_pressure_dex'],
          'q_minus_local':case['qumond_minus_local']['estimated_pressure_dex'],
          'smooth':case['models']['smooth_null']['estimated_pressure_dex']}
 cases={k:flowmetrics(flow['cases'][k]) for k in ('0.0','-5.0','5.0')}
 rng=np.random.default_rng(SEED);index=rng.integers(0,36,size=(NBOOT,36));out={}
 for key,values in results.items():
  arr=np.asarray(values);sd=float(np.std(arr,ddof=1))
  if sd<=0:raise ValueError('Degenerate scatter')
  boot=np.std(arr[index],axis=1,ddof=1)
  change={vr:cases[vr][key]-cases['0.0'][key] for vr in ('-5.0','5.0')}
  out[key]={'zero_flow_noise_sample_count':36,'zero_flow_mean_dex':float(np.mean(arr)),
    'zero_flow_sample_sd_dex':sd,'sd_seed_bootstrap_95_percentile':np.quantile(boot,[.025,.975]).tolist(),
    'flow_seed_521501_baseline_dex':cases['0.0'][key],
    'flow_seed_521501_perturbed_dex':{v:cases[v][key] for v in change},
    'same_seed_flow_change_dex':change,
    'same_seed_change_over_zero_flow_sd':{v:d/sd for v,d in change.items()}}
 return {'interpretation':'post-hoc descriptive context only; paired synthetic model scatter is not the observational uncertainty of a single galaxy and one flow seed cannot estimate a flow distribution',
   'noise_scatter':'36 previously scored zero-flow seeds, models share noise within each seed',
   'flow_response':'one independent development seed with same noise for baseline and both imposed flows',
   'bootstrap_seed':SEED,'bootstrap_samples':NBOOT,'results':out}

if __name__=='__main__':print(json.dumps(run(sys.argv[1],sys.argv[2],sys.argv[3]),indent=2,allow_nan=False))
