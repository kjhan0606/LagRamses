"""Check staged metadata and compare z24 inputs with the two G451 production decks."""
from pathlib import Path
import json
import re
import subprocess
import sys

here = Path(__file__).resolve().parent
runs = Path('/gpfs/kjhan/RAR_QUMOND/runs')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def deck(text, model, stop):
    """Predict the exact child by changing only approved single-line assignments."""
    changes = dict(nrestart=6, nstepmax=stop, nsinkmax=2000, aout=format(.04, '.17g'))
    if model == 'q':
        changes['nparttot'] = 67108864
    for key, value in changes.items():
        text, count = re.subn(r'(?m)^([ \t]*)'+key+r'=[^\n]*$', rf'\g<1>{key}={value}', text)
        require(count == 1, key)
    for setting in ('hydro=.true.', 'poisson=.true.', 'cooling=.true.', 'haardt_madau=.true.',
                    'metal=.true.', 'sink_AGN=.true.', 'agn=.true.', 'dust_mass_enabled=.false.',
                    'rt=.false.', "radiation_transport='none'", 'noutput=1', 'match_aout=.true.',
                    'tout=1.0d100', 'foutput=1000000000', 'fbackup=1000000000',
                    'use_mond='+('.true.' if model == 'q' else '.false.')):
        require(sum(line.strip() == setting for line in text.splitlines()) == 1, setting)
    require("feedback_mode='channel_resolved'" in text, 'stellar feedback')
    return text


def audit(children):
    subprocess.run(['sha256sum','--quiet','--strict','-c','artifacts.sha256'],cwd=here,check=True)
    stage = json.loads((here/'staging.json').read_text())
    require(stage['example_headers'] and not stage['hydro_launched'], 'trial scope')
    fixed = stage['fixed']
    require(fixed['paired_decks_verified'] and fixed['excess_memory_rejected']
            and not fixed['resubmitted'], 'staging guards')
    rows = fixed['intervals']
    require(len(rows) == 20, 'coverage')
    for index, (m, jid, ranks) in enumerate([('l',1923828,32),('q',1913546,64)]):
        parent = runs/f'g451_z29_{m}_{jid}'
        source = (here/f'{m}_z29.nml').read_text()
        policy = json.loads((here/f'{m}_policy.json').read_text())
        require(policy['namelist'] == str(parent/'effective.nml') and policy['model'] == m
                and policy['output_number'] == 6 and policy['reader_ranks'] == ranks, 'parent')
        for z in [24,19,14,9,7,4,3,2,1,0]:
            matches = [r for r in rows if r['model']==m and r['z']==z]
            require(len(matches)==1, 'missing or repeated interval')
            r = matches[0]
            cap = 1024 if z <= 4 or (z==9 and m=='l') else 512
            require(r['step_cap']==cap and r['ranks']==ranks and
                    r['hydro_transport']=='llf_sonic_minmod', (m,z))
        trial = (here/f'{m}_same29.nml').read_text()
        stop = int(re.search(r'(?m)^[ \t]*nstepmax=(\d+)$',trial)[1])
        require(trial == deck(source,m,stop), 'unexpected trial change')
        if children:
            job = children[index]
            require(re.fullmatch('[1-9][0-9]*',job), 'Slurm ID')
            folder = runs/f'g451_z24_{m}_{job}'
            require((parent/'effective.nml').read_text()==source, 'parent changed')
            require((parent/'COMPLETE').read_text().strip()==f'G451_Z29_VERIFIED {m}', 'parent status')
            info = json.loads((parent/'summary.json').read_text())
            live = json.loads((folder/'policy.json').read_text())
            require(live['start_step']==info['step'] and live['route']=='same29'
                    and live['binary_sha256']==policy['binary_sha256']
                    and live['reader_ranks']==live['writer_ranks']==ranks
                    and live["input_number"]==6 and live["redshift"]==24
                    and live["nstepmax"]==info["step"]+512 and live["scheduled_aout"]==.04
                    and live['output_number']==7 and live['expected_backups']==0
                    and live['expected_new_dumps']==1 and live['model']==m
                    and live['namelist']==str(folder/'effective.nml'), 'production policy')
            require((folder/'effective.nml').read_text()==deck(source,m,info['step']+512),
                    'unexpected production change')
            print(folder/'effective.nml')
    print('Both production inputs checked.' if children else 'Synthetic restart settings only. No production restart verified.')


if __name__ == '__main__':
    require(len(sys.argv) in (1,3), 'supply both z24 job IDs or neither')
    audit(sys.argv[1:])
