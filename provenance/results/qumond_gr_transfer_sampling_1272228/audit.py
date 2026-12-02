#!/usr/bin/env python3
"""Compare signed CAMB baryon transfers at distinct lattice wavenumbers."""
import json,sys
from pathlib import Path
import numpy as np
out=Path(sys.argv[1]);roots=list(map(Path,sys.argv[2:])); n=256; box=25.
f=np.fft.fftfreq(n)*n
k2=(f[:,None,None]**2+f[None,:,None]**2+f[None,None,:]**2).astype(np.int32)
vals,weights=np.unique(k2,return_counts=True); kval=np.sqrt(vals)*2*np.pi/box
sel=(kval>=.25)&(kval<=56.);k=kval[sel];weights=weights[sel]
if len(k)==0:raise ValueError('empty lattice')
transfer=[]
for root in roots:
 t=np.loadtxt(root/'dense_transfer.dat');settings=json.loads((root/'settings.json').read_text())
 if np.any(np.diff(t[:,0])<=0) or t[0,0]>k.min() or t[-1,0]<k.max():raise ValueError('bad k domain')
 transfer.append((root,settings,{name:np.interp(np.log(k),np.log(t[:,0]),t[:,col]) for name,col in [('baryon_density',2),('newtonian_baryon_velocity',11)]}))
ref=transfer[-1];bands=[(.25,.5),(.5,1.),(1.,2.),(2.,4.),(4.,8.),(8.,16.),(16.,32.),(32.,56.)]; runs={}
for root,settings,fields in transfer:
 report={}
 for name,x in fields.items():
  y=ref[2][name];rows=[]
  for lo,hi in bands:
   s=(k>=lo)&(k<hi);a=x[s];b=y[s];w=weights[s]
   if not len(a):continue
   rms=float(np.sqrt(np.average(b*b,weights=w)))
   if rms==0:raise ValueError('zero reference norm')
   near_zero=abs(b)<.01*rms;nonzero=~near_zero
   sign_disagreement=np.sign(a)!=np.sign(b)
   sign_nonzero=float(np.average(sign_disagreement[nonzero],weights=w[nonzero])) if np.any(nonzero) else 1.0
   rows.append({'k_range_h_Mpc':[lo,hi],'distinct_modes':int(s.sum()),'weighted_modes':int(w.sum()),'rms_difference_over_reference_rms':float(np.sqrt(np.average((a-b)**2,weights=w))/rms),'max_absolute_difference_over_reference_rms':float(np.max(np.abs(a-b))/rms),'sign_disagreement_fraction':float(np.average(sign_disagreement,weights=w)),'sign_disagreement_fraction_excluding_reference_near_zero':sign_nonzero,'reference_near_zero_fraction_below_1pct_rms':float(np.average(near_zero,weights=w))})
  report[name]=rows
 runs[root.name]={'settings':settings,'fields':report}
candidate=transfer[-2][0].name
limits={'rms_difference_over_reference_rms_max':0.01,'sign_disagreement_fraction_excluding_reference_near_zero_max':0.001,'near_zero_definition':'abs(reference transfer) < 0.01 times the weighted reference RMS in each k band'}
gate={}
for field,rows in runs[candidate]['fields'].items():
 gate[field]=[{'k_range_h_Mpc':row['k_range_h_Mpc'],'rms_pass':row['rms_difference_over_reference_rms']<=limits['rms_difference_over_reference_rms_max'],'sign_pass':row['sign_disagreement_fraction_excluding_reference_near_zero']<=limits['sign_disagreement_fraction_excluding_reference_near_zero_max']} for row in rows]
gate_pass=all(item['rms_pass'] and item['sign_pass'] for rows in gate.values() for item in rows)
out.write_text(json.dumps({'reference':ref[0].name,'candidate_against_reference':candidate,'sampling_gate_limits':limits,'candidate_sampling_gate_pass':gate_pass,'candidate_sampling_gate_by_field':gate,'runs':runs,'scope':'Signed transfer comparisons at all distinct parent 256^3 lattice k up to the 256^3 parent corner, 55.72 h/Mpc; logarithmic-k linear interpolation, weighted by mode multiplicity. The sampling gate evaluates only 51200-versus-102400 interpolation sensitivity for this baryon-only GR CAMB calculation. Passing does not validate a MOND transfer or cosmological QUMOND initial conditions.'},indent=2,allow_nan=False)+'\n')
print(out.read_text())
