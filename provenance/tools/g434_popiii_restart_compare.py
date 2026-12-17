#!/usr/bin/env python3
"""Measure a one-rank experimental restart; report differences, not a pass."""
import json,sys
import h5py,numpy as np

def delta(a,b):
 a=np.asarray(a);b=np.asarray(b)
 if a.shape!=b.shape: return {'shape_a':list(a.shape),'shape_b':list(b.shape)}
 if not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)): raise ValueError('nonfinite field')
 if not a.size:return {'max_abs':0.,'scaled_max':0.,'exact':True}
 d=np.abs(a.astype(float)-b.astype(float)); scale=max(float(np.max(np.abs(a))),float(np.max(np.abs(b))),1.e-300)
 return {'max_abs':float(d.max()),'scaled_max':float(d.max()/scale),'exact':bool(np.array_equal(a,b))}

def inspect(pa,pb):
 report={'header':{},'particles':{},'sinks':{},'grid':{}}
 with h5py.File(pa) as a,h5py.File(pb) as b:
  for k in ('aexp','time','nstep','nstep_coarse','mass_sph','dtold','dtnew','aexp_old','epot_tot_int','epot_tot_old','const'):
   report['header'][k]=delta(a['header'].attrs[k],b['header'].attrs[k])
  p=a['particles'];q=b['particles']
  def keyed(x):
   typ=np.asarray(x['ptypep']);ids=np.asarray(x['identity']);keys=np.rec.fromarrays([typ,ids],names=['type','id'])
   unique,inv,counts=np.unique(keys,return_inverse=True,return_counts=True)
   keep=counts[inv]==1
   idx=np.flatnonzero(keep);idx=idx[np.argsort(keys[idx],kind='stable')]
   dup=unique[counts>1]
   return idx,keys[idx],{'particles':int(len(keys)),'duplicate_key_groups':int(len(dup)),
       'particles_in_duplicate_groups':int((counts[counts>1]).sum()),
       'example_keys':[[int(z['type']),int(z['id'])] for z in dup[:8]]}
  ia,ka,da=keyed(p);ib,kb,db=keyed(q)
  report['particle_identity_diagnostics']={'reference':da,'restart':db}
  report['unique_particle_keys_equal']=bool(np.array_equal(ka,kb))
  report['particle_counts_by_type']={str(int(v)):[int(np.count_nonzero(p['ptypep'][:]==v)),int(np.count_nonzero(q['ptypep'][:]==v))] for v in np.union1d(p['ptypep'][:],q['ptypep'][:])}
  if report['unique_particle_keys_equal']:
   for k in ('mass','mp0','indtab','tpp','metallicity','birth_epoch','levelp','x_1','x_2','x_3','v_1','v_2','v_3'):
    report['particles'][k]=delta(p[k][:][ia],q[k][:][ib])
  for typ in np.union1d(p['ptypep'][:],q['ptypep'][:]):
   aa=np.asarray(p['ptypep'])==typ;bb=np.asarray(q['ptypep'])==typ
   for k in ('mass','mp0'):
    report['particles'][f'type_{typ}_{k}_sum']=delta(np.array([np.sum(p[k][:][aa])]),np.array([np.sum(q[k][:][bb])]))
  for k in ('idsink','msink','xsink_1','xsink_2','xsink_3','vsink_1','vsink_2','vsink_3','Esave'):
   if k in a['sinks'] and k in b['sinks']:report['sinks'][k]=delta(a['sinks'][k],b['sinks'][k])
  levels=sorted(set(a['amr'])|set(b['amr']))
  for lev in levels:
   if lev not in a['amr'] or lev not in b['amr']:
    report['grid'][lev]={'missing_level':True};continue
   ag=a['amr'][lev];bg=b['amr'][lev]
   def grid(g):
    coords=np.column_stack([g[f'xg_{i}'][:] for i in (1,2,3)]);idx=np.lexsort((coords[:,2],coords[:,1],coords[:,0]));return coords[idx],idx
   ca,ia=grid(ag);cb,ib=grid(bg);out={'coordinates_equal':bool(np.array_equal(ca,cb))};report['grid'][lev]=out
   if not out['coordinates_equal']:continue
   def arr(g,k,idx):return g[k][:].reshape(-1,8)[idx,:]
   out['son_flag']=delta(arr(ag,'son_flag',ia),arr(bg,'son_flag',ib))
   for k in range(1,19):out[f'uold_{k}']=delta(arr(a['hydro'][lev],f'uold_{k}',ia),arr(b['hydro'][lev],f'uold_{k}',ib))
 return report
print(json.dumps(inspect(sys.argv[1],sys.argv[2]),indent=2,allow_nan=False))
