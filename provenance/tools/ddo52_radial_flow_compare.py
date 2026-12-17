#!/usr/bin/env python3
"""Compare prespecified paired DDO 52 synthetic radial-flow stress tests."""
import json
from pathlib import Path
import sys

MODELS=('qumond','nfw_plus_baryons','local_vector','smooth_null')
FIELDS=('status','missing_arcsec','force_dex','streaming_dex','refit_dex','known_pressure_dex','estimated_pressure_dex')
KEEP=('weighting','seed','noise_sha256','response','cutoff_arcsec','sigma_kms','scale_arcsec','core','angles_deg')

def read_case(path,expected):
    path=Path(path)
    if not (path/'COMPLETE').exists():
        return {'available':False,'directory':str(path),'failed_marker':(path/'FAILED').exists(),
                'reason':'Missing workflow completion marker. Do not drop this case.'}
    if (path/'COMPLETE').read_text().strip()!='DDO52_FIELD_PAIR_COMPLETE':raise ValueError('Unexpected job marker')
    rec=json.loads((path/'recovery.json').read_text());sec=json.loads((path/'sectors.json').read_text())
    common=rec['common']
    if common!=sec['common'] or common['seed']!=521501 or common['radial_kms']!=expected:
        raise ValueError('Unexpected paired intervention')
    if set(rec['models'])!=set(MODELS):raise ValueError('Missing model injection')
    return {'available':True,'directory':str(path),'common':common,
            'models':{m:{k:rec['models'][m].get(k) for k in FIELDS} for m in MODELS},
            'qumond_minus_nfw':rec['qumond_minus_nfw'],
            'qumond_minus_local':rec['local_control']['qumond_minus_local'],
            'sector_qumond_minus_nfw':sec['qumond_minus_nfw'],
            'sector_qumond_minus_local':sec['qumond_minus_local']}

def change(a,b):
    return None if a is None or b is None else a-b

def run(paths):
    cases={str(v):read_case(p,v) for v,p in zip((0.,-5.,5.),paths,strict=True)}
    if not cases['0.0']['available']:raise ValueError('Missing baseline')
    base=cases['0.0'];differences={}
    for val in ('-5.0','5.0'):
        case=cases[val]
        if not case['available']:continue
        if any(case['common'][k]!=base['common'][k] for k in KEEP):raise ValueError('Non-matching common settings or noise')
        differences[val]={'models':{},'qumond_minus_nfw':{},'qumond_minus_local':{},'sectors':{}}
        for m in MODELS:
            row=case['models'][m];z=base['models'][m]
            if abs(row['force_dex']-z['force_dex'])>1.e-12:raise ValueError('Changed force input')
            differences[val]['models'][m]={k:change(row[k],z[k]) for k in FIELDS if k.endswith('_dex')}
        for key in ('qumond_minus_nfw','qumond_minus_local'):
            differences[val][key]={k:change(case[key][k],base[key][k]) for k in case[key]}
        for key in ('sector_qumond_minus_nfw','sector_qumond_minus_local'):
            differences[val]['sectors'][key]={}
            for side in ('positive_major_axis','negative_major_axis','positive_minus_negative'):
                a=case[key][side]['masked_dex'];b=base[key][side]['masked_dex']
                differences[val]['sectors'][key][side]={'masked_dex':a,'change_from_zero_dex':change(a,b)}
    return {'interpretation':'one prespecified development noise draw; not a statistical detection, probability, or calibration',
            'cases':cases,'changes_from_zero':differences}

if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('Usage: baseline inflow outflow')
    print(json.dumps(run(sys.argv[1:]),indent=2,allow_nan=False))
