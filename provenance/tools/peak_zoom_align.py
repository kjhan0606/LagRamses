"""Compare native acceleration and peculiar velocity in the paired gas zooms."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from peak_align import split, norm, cosine, check
from peak_gas_impulse import read, WIDTH, core, DX, M_PER_KPC


def elements(field, x):
    g = field-field.mean(axis=0,keepdims=True)
    trace, iso, tide, rest = split(g[None],x)
    return dict(full=g[None],iso=iso,tide=tide,rest=rest),trace.item()


def evaluate(field, x, site, epoch, radius, name, cell):
    assert x.shape[1]==3
    check(x.T@x,np.eye(3)*(x[:,0]**2).sum(),atol=1.e-10)
    check(x.sum(axis=0),0.,atol=1.e-10)
    unit = (31557600.e6)**(2 if name=='gravity' else 1)/(cell*M_PER_KPC)
    row = dict(site=site,epoch=epoch,radius=radius,cells=len(x),field=name,dx_kpc=cell)
    data = {}
    for k in 'lqn':
        data[k],trace = elements(field[k],x)
        row['compression_'+k] = trace*unit
    contributions = []
    for key in ('full','iso','tide','rest'):
        l,q,n = [data[k][key] for k in 'lqn']
        def length(v):
            return norm(v).item()/np.sqrt(len(x))
        for label,value in [('L',l),('Q',q),('N',n),('QL',q-l),('NL',n-l),('QN',q-n)]:
            row[key+'_rms_'+label] = length(value)
        row[key+'_ratio'] = length(q)/length(l)
        row[key+'_cos'] = cosine(q,l).item()
        row[key+'_gain'] = 1-(length(q-l)/length(n-l))**2
        if key!='full':
            part = (length(q-l)/row['full_rms_QL'])**2
            row[key+'_fraction'] = part
            contributions.append(part)
    check(sum(contributions),1.,rtol=1.e-10,atol=0)
    assert np.isfinite([v for v in row.values() if not isinstance(v,str)]).all()
    return row


def main(site):
    ref = json.loads(Path('summary.json').read_text())
    info = json.loads(Path('site.json').read_text())
    assert site==ref['site']==info['site']
    centre = ((np.asarray(info['original_xyz'])+info['shift_xyz'])%256)*64+32
    np.testing.assert_array_equal(centre,ref['centre'])
    np.testing.assert_array_equal(centre,np.array(info['shifted_box'])*16384)
    xyz = np.indices((WIDTH-4,)*3,dtype=float)-(WIDTH-5)*.5
    out = []
    for epoch in (0,1):
        fields = {'gravity':{},'velocity':{}}
        for k in 'lqn':
            (_,v,g,_),head = read(k+str(epoch),centre,epoch,primitives=True)
            assert head==ref['inputs'][k][epoch]
            dx = head['dx_kpc']
            if k=='l':
                cell = dx
            check(dx,cell,rtol=1.e-10,atol=0)
            fields['gravity'][k] = core(g)*(head['vunit_ms']**2)*DX/(M_PER_KPC*dx)
            fields['velocity'][k] = core(v)*head['vunit_ms']
        for radius in (8,16,32,40):
            inside = np.sum(xyz**2,axis=0)<radius**2
            x = xyz[:,inside].T
            for name,grid in fields.items():
                values = {k:v[:,inside].T for k,v in grid.items()}
                row = evaluate(values,x,site,epoch,radius,name,cell)
                if name=='velocity':
                    scale = ref['inputs']['q'][1]['vunit_ms']/ref['inputs']['q'][epoch]['vunit_ms']
                    for tag,pair in [('Q','q'),('L','l'),('N','n'),('QL','q-l'),('QN','q-n'),('NL','n-l')]:
                        prior = ref['fields'][pair][str(radius)]['centred']
                        assert prior['cells']==len(x)
                        check(row['full_rms_'+tag]*scale,prior['rms_ms'][('start','end')[epoch]],
                              rtol=1.e-8,atol=1.e-8)
                out.append(row)
    assert len(out)==16
    with open('zoom.csv','x') as f:
        w = csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(out)


if __name__=='__main__':
    main(sys.argv[1])
