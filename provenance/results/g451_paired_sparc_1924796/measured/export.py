"""Extract observed SPARC medians and check the separate G451 and artificial profiles."""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
subprocess.run(['sha256sum','--strict','--quiet','-c','artifacts.sha256'],cwd=here,check=True)
raw = (here.parents[1]/'g451_rar_inputs_1923559/reference.json').read_bytes()
if hashlib.sha256(raw).hexdigest() != 'a2d560c2704d446aab9fb0700d1c6d4d01ddd0e20f117dad03610255e429416e':
    raise ValueError('SPARC grid changed')
grid = json.loads(raw)
result = json.loads((here/'comparison.json').read_text())
if result['inputs'] != grid['inputs_sha256'] or len(result['intervals']) != 10:
    raise ValueError('Different reference sample')
for watch, status in zip(('1923728','1923742'),result['original_g451'],strict=True):
    if (status != json.loads((here.parent/f'status_{watch}.json').read_text()) or
            status['status'] != 'no_stars' or status['intervals']):
        raise ValueError('Unexpected G451 result')
writer = csv.writer(sys.stdout,lineterminator='\n')
writer.writerow(['log_gbar_mid','strict_n','matched_n','selection_mid_dex',
                 'ml_median_shift_mid_dex','ml_median_paired_mid_dex',
                 'selection_outer_minus_inner_dex','ml_median_shift_outer_minus_inner_dex',
                 'ml_median_paired_outer_minus_inner_dex'])
for source, row in zip(grid['intervals'],result['intervals'],strict=True):
    n, k = row['strict_count'], row['matched_count']
    if (row['log_gbar'] != source['log_gbar'] or n != len(source['strict_rows']) or
            k != len(source['paired_rows']) or len(row['injected_contrast_dex']) != 3 or
            any(not math.isclose(x,.2,rel_tol=0,abs_tol=1e-12) for x in row['injected_contrast_dex'])):
        raise ValueError('Interval, sample size or interpolation mismatch')
    s, m, d = row['selection_at_ml05'], row['ml07_minus_ml05_same_galaxies'], source['paired_ml07_minus_ml05_dex']
    values = [None]*6
    if k:
        values = [s['at_samples_dex'][1],m['at_samples_dex'][1],d['at_samples'][1][1],
                  s['outer_minus_inner_dex'],m['outer_minus_inner_dex'],d['outer_minus_inner'][1]]
    elif any(x is not None for x in (s,m,d)):
        raise ValueError('Unsupported interval')
    writer.writerow([row['log_gbar'][1],n,k,*[None if x is None else f'{x:.6f}' for x in values]])
