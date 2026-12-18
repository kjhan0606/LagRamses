"""Evaluate long-only evolutions at positions frozen from the original initial conditions."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy.fft import rfftn,irfftn
from g434_matched_density import snapshot_density,grafic_density

n=256
k=np.rint(n*np.fft.fftfreq(n)).astype(int)
k2=k[:,None,None]**2+k[None,:,None]**2+np.arange(n//2+1)**2
window=((k2>=16)&(k2<=112**2))*np.exp(-.5*(2*np.pi/n)**2*k2)
sites=dict(np.load('sites.npz',allow_pickle=False))
assert {key:len(x) for key,x in sites.items()}==dict(q=54,l=13610,random=8192)
with open('pilot.tsv') as f:
    pilots=list(csv.DictReader(f,delimiter='\t'))
assert len(pilots)==6
sites['pilot']=np.array([[int(row['i'+a]) for a in 'xyz'] for row in pilots])
for row,xyz in zip(pilots,sites['pilot']):
    np.testing.assert_array_equal(sites[row['sample_signs'][0]][int(row['source_index'])],xyz)

def compare(full,pred):
    assert np.isfinite([full,pred]).all()
    norm=np.linalg.norm
    return dict(count=len(full),rms_full=norm(full)/np.sqrt(len(full)),
                ratio=norm(pred)/norm(full),cosine=np.vdot(full,pred)/norm(full)/norm(pred),
                score=1-(norm(full-pred)/norm(full))**2,
                same_sign=int(np.sum(full*pred>0)))

def read(folder):
    before,header=grafic_density(folder/'ic8/ic_deltab')
    after,meta=snapshot_density(folder/'output_00001/data_00001.h5')
    report=json.loads((folder/'summary.json').read_text())
    assert report['steps']==621 and report['saved']==meta
    np.testing.assert_allclose(meta['aexp'],.020007157295234,rtol=1e-10,atol=0)
    np.testing.assert_allclose(header['omega_m'],meta['omega_m'],rtol=1e-6)
    assert np.isfinite(after).all() and after.min()>-1
    growth=irfftn(rfftn(after-before)*window)
    return {key:growth[tuple(xyz.T)] for key,xyz in sites.items()}

# Both the signal and the change under reversal are physical field
# differences. No fitted coefficient, shifting of sites or sign selection.
mode=sys.argv[1]
names={'both_n':['base','plus','flip','minus'], 'plus':['base','plus'], 'both':['base','plus','flip','minus'],
       'reversed_q':['flip','minus'], 'reversed_n':['flip','minus']}[mode]
data={key:read(Path(d)) for key,d in zip(names,sys.argv[2:],strict=True)}
old=np.load('reference.npz',allow_pickle=False)
rows=[]
for key in sites:
    if mode.startswith('reversed_'):
        rows.append(dict(selection=key,case=mode,**compare(data['flip'][key],data['minus'][key])))
        continue
    a,b=[data[r][key] for r in ('base','plus')]
    if mode=='both_n':
        for field in ('flip','minus'):
            np.testing.assert_array_equal(data[field][key],old[field+'_'+key])
    elif key!='pilot':
        np.testing.assert_allclose(a,old[key+'_short_q'],atol=1e-15,rtol=1e-11)

    rows.append(dict(selection=key,case='original',**compare(a,b)))
    if mode in ('both','both_n'):
        c,d=[data[r][key] for r in ('flip','minus')]
        for case,x,y in [('reversed',c,d),('odd',(a-c)/2,(b-d)/2),('even',(a+c)/2,(b+d)/2)]:
            rows.append(dict(selection=key,case=case,**compare(x,y)))
        np.testing.assert_allclose(np.sum((a-b)**2+(c-d)**2),
                                   .5*np.sum(((a-c)-(b-d))**2+((a+c)-(b+d))**2),atol=0,rtol=1e-11)
with open('response.csv','x') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys())
    w.writeheader()
    w.writerows(rows)
with open('pilot.csv','x') as f:
    w=csv.writer(f)
    w.writerow(['site',*data])
    for i,p in enumerate(pilots):
        w.writerow([p['sample_signs'],*[v['pilot'][i] for v in data.values()]])
np.savez('samples.npz',**{k+'_'+s:y for k,tab in data.items() for s,y in tab.items()})
