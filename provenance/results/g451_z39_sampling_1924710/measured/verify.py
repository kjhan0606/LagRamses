"""Match independently archived aperture counts at z39."""
import json
from pathlib import Path
import subprocess

if not __debug__:
    raise SystemExit("Run without -O")
here = Path(__file__).resolve().parent
old = here.parents[1]/'g451_overdensity_1924011/measured'
cdm = here.parents[1]/'g451_apertures39_1923633/measured'
for folder in (old, cdm, here):
    subprocess.run(['sha256sum','--strict','--quiet','-c','artifacts.sha256'],cwd=folder,check=True)
    assert (folder/'snapshots.txt').read_bytes() == (here/'snapshots.txt').read_bytes()
assert (here/'snapshots.sha256').read_bytes() == (old/'snapshots.sha256').read_bytes()
assert (here/'COMPLETE').read_text().strip() == 'G451_RESOLUTION_VERIFIED z39'
prior, current = [json.loads((p/'resolution.json').read_text()) for p in (old,here)]
ref = json.loads((cdm/'comparison.json').read_text())
assert prior['peak_centres_box'] == current['peak_centres_box']
for site in ('l','q'):
    assert current['peak_centres_box'][site] == ref[site]['current_centre']
    for model in ('l','q'):
        data = current['models'][model]
        inner = prior['models'][model]['peak_apertures'][site]
        extended = data['peak_sampling'][site]
        assert len(inner) == 6 and len(extended) == 9
        assert data['inventory']['stars'] == data['inventory']['sinks'] == 0
        for x,y in zip(inner,extended[:6],strict=True):
            for key in ('radius_kpc','gas_count','gas_msun'):
                assert x[key] == y[key], (site,model,key)
        if model == 'l':
            for x,y in zip(extended,ref[site]['current_proper'],strict=True):
                for key in ('radius_kpc','fine_cdm_count','coarse_cdm_count'):
                    assert x[key] == y[key], (site,key)
        for row in extended[5:]:
            shell = row['gas_sampling']['shell']
            print(site,model,row['radius_kpc'],shell['positive_count'],
                  round(shell['effective_count']),row['coarse_cdm_count'])
