"""Check every density result against compact raw time brackets using the real FFT."""
from pathlib import Path
import sys
import csv
import numpy as np

CASES=('archive_lcdm','archive_newtonian','archive_qumond','dense_newtonian','dense_qumond')
EPOCHS=(48.75,48.5,48.,47.)


def subset(base):
    # Store unmodified binary rows, including both neighbours of every target.
    pack={}
    new=base/'runs/paired_dense_1759177'
    for l in (4,5):
        for case in CASES:
            source,branch=case.split('_')
            folder=new/str(l) if source=='dense' else Path((new/str(l)/'prior.txt').read_text().strip())
            raw=np.fromfile(folder/branch/'run/gas_base.bin','<f8').reshape(-1,4105)
            indices={0}
            for z in EPOCHS:
                j=int(np.argmax(raw[:,1]>=1/(1+z)))
                assert j>0
                indices.update((j-1,j))
            pack[f'{2**l}_{case}']=raw[sorted(indices)]
    np.savez_compressed('brackets.npz',**pack)


def verify():
    with np.load('brackets.npz') as f:
        records=dict(f)
    k=np.arange(-8,8)
    k=np.fft.ifftshift(k)
    j2=k[:,None,None]**2+k[None,:,None]**2+np.arange(9)[None,None,:]**2
    mult=np.broadcast_to(np.where(np.arange(9)>0,2.,1.),j2.shape)
    assert mult[(j2>0)&(j2<=49)].sum()==1418
    def modes(m,c,z):
        a=records[f'{m}_{c}']
        if z==49:
            return np.fft.rfftn(a[0,9:].reshape(16,16,16)/a[0,9:].mean()-1.)/4096
        target=1/(1+z)
        first=a[a[:,1]<target][-1]
        last=a[a[:,1]>=target][0]
        assert last[0]-first[0]==1
        # Transform the two density records first, normalize separately, then interpolate.
        def coeff(row):
            return np.fft.rfftn(row[9:].reshape(16,16,16))/row[9:].sum()
        return ((last[1]-target)*coeff(first)+(target-first[1])*coeff(last))/(last[1]-first[1])
    def norm(f,band='0_7'):
        lo,hi=map(int,band.split('_'))
        use=(j2>lo**2)&(j2<=hi**2)
        return np.sqrt(np.sum(mult[use]*abs(f[use])**2))
    with open('growth.csv') as f:
        growth=list(csv.DictReader(f))
    with open('responses.csv') as f:
        responses=list(csv.DictReader(f))
    assert len(growth)==40 and len(responses)==64
    for r in growth:
        m,c,z=2**int(r['base']),r['case'],float(r['z'])
        a,b=modes(m,c,49),modes(m,c,z)
        np.testing.assert_allclose([norm(b)/norm(a),norm(b),norm(b-a)],
              [float(r[x]) for x in ('growth','rms','delta_rms')],rtol=1.e-9,atol=0.)
    for r in responses:
        m,z,band=int(r['base']),float(r['z']),r['band']
        def delta(m,key):
            return modes(m,key+'_qumond',z)-modes(m,key+'_newtonian',z)
        comparison=r['comparison']
        if comparison=='change_seed':
            x,y=delta(m,'archive'),delta(m,'dense')
        else:
            key=comparison.split('_')[1]
            x,y=delta(m//2,key),delta(m,key)
        np.testing.assert_allclose([norm(x,band),norm(y,band),norm(x-y,band)/norm(y,band)],
              [float(r[k]) for k in ('low_norm','high_norm','relative_shift')],rtol=1.e-7,atol=0.)
    print('Reproduced all 40 growth and 64 response rows from matched time brackets.')


if __name__=='__main__':
    if len(sys.argv)==2:
        subset(Path(sys.argv[1]))
    verify()
