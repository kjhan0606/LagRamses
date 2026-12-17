"""Classify success or source-domain rejection without equating either to production readiness."""
from pathlib import Path
import json
import re
import sys

root=Path(sys.argv[1])
result={}
for case in ('zero','subgrid','low'):
    path=root/case/'run'
    log=(path/'run.log').read_text(errors='replace')
    status=int((path/'srun.status').read_text())
    births=log.count('RAR_BIRTH_COMPOSITION_V1')
    if not births: raise ValueError(f'{case}: no stellar birth composition')
    bad='High-mass previous cumulative failed:' in log and 'Phase 0 source evaluation failed:' in log
    if status==0 and 'Run completed' in log and not bad:
        outcome='completed'
    elif status!=0 and bad:
        outcome='stellar_source_domain_rejection'
    else:
        raise ValueError(f'{case}: unexpected failure, status {status}')
    result[case]={'srun_status':status,'outcome':outcome,'birth_composition_records':births,
                  'popiii_transactions':log.count('RAR_POPIII_V1'),
                  'source_errors':re.findall(r'Phase 0 source evaluation failed:\s*(\d+)',log)}
if result['zero']['outcome']!='completed' or result['zero']['popiii_transactions']==0:
    raise ValueError('Zero-metallicity Pop III control failed')
if result['low']['outcome']!='completed': raise ValueError('Known low-metallicity control failed')
print(json.dumps({'cases':result,'scope':'Synthetic metallicity-domain probe; no production or cosmological inference.'},indent=2))
