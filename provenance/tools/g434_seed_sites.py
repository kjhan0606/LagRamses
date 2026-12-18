"""Test signed transfer alignment in actual L8 gas inputs and fixed cells."""
from pathlib import Path
import csv
import numpy as np
from scipy.fft import rfftn,irfftn
from qumond_parent_spectra import spline
from g434_matched_density import grafic_density,N
from g434_matched_thermal import refmap

ref=np.load('fields.npz',allow_pickle=False)
xyz=ref['xyz']
ix=tuple(xyz.T)
k=np.rint(np.fft.fftfreq(N)*N).astype(int)
s=k[:,None,None]**2+k[None,:,None]**2+np.arange(N//2+1)**2
wave=2*np.pi*np.sqrt(np.arange(1,s.max()+1))/25
tables=[np.loadtxt(p) for p in ('q/transfer_z99.dat','l/200/transfer_z99.dat')]
sign=np.r_[1.,np.sign(spline(tables[0],2,wave)*spline(tables[1],2,wave))]
assert np.all(abs(sign)==1)
flip=sign[s]
mask=(s>0)&(abs(k[:,None,None])<128)&(abs(k[None,:,None])<128)
mask[:,:,-1]=False
flip[~mask]=1
weight=np.broadcast_to(np.where(np.arange(129)%128==0,1,2),s.shape)
f={}
values={}
for tag,root in [('Q','q/zoom/ics'),('L','l/ics')]:
    folder=Path(root)/'level_008'
    region,_=refmap(folder/'ic_refmap')
    np.testing.assert_array_equal(np.argwhere(region),xyz)
    a,h=grafic_density(folder/'ic_deltab')
    np.testing.assert_allclose([h['cell_mpc'],h['aexp']],[25/.6736/N,.01],rtol=1e-6)
    values[tag]=a[ix]
    f[tag]=rfftn(a)
    np.testing.assert_allclose(irfftn(f[tag]),a,atol=1e-14)
alt=irfftn(f['Q']*flip)
np.testing.assert_allclose(alt.std(),irfftn(f['Q']).std(),rtol=1e-12)
values['signed_control']=alt[ix]
def cosine(x,y,w):
    return np.sum(w*(x*y.conj()).real)/np.sqrt(np.sum(w*abs(x)**2)*np.sum(w*abs(y)**2))
with open('bands.csv','x') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(['min_index','max_exclusive','modes','opposite','raw','aligned','amplitude_limit'])
    for lo,hi in [(1,2),(2,4),(4,8),(8,16),(16,32),(32,64),(64,128),(1,222)]:
        take=mask&(s>=lo**2)&(s<hi**2)
        x,y,w=f['Q'][take],f['L'][take],weight[take]
        mult=flip[take]
        writer.writerow([lo,hi,w.sum(),w[mult<0].sum(),cosine(x,y,w),cosine(x*mult,y,w),cosine(abs(x),abs(y),w)])
for tag in 'QL':
    for j in (0,1):
        values[tag+str(j)]=ref[f'{tag}{j}_0']
def top(x):
    i=np.argsort(-x)
    assert x[i[151]]>x[i[152]]
    return i[:152]
with open('sites.csv','x') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(['left','right','correlation','shared_top152','left_std','right_std'])
    for left,right in [('Q','L'),('signed_control','L'),('Q','Q0'),('L','L0'),('Q','Q1'),('L','L1'),('Q','L1'),('L','Q1'),('Q1','L1')]:
        x,y=values[left],values[right]
        writer.writerow([left,right,np.corrcoef(x,y)[0,1],len(np.intersect1d(top(x),top(y))),x.std(),y.std()])

# A spatial mask couples distinct Fourier bands. Keep every off-diagonal term.
ranges=[(1,2),(2,4),(4,8),(8,16),(16,32),(32,64),(64,128),(128,222)]
def components(x):
    out=[irfftn(np.where((s>=lo**2)&(s<hi**2),x,0))[ix] for lo,hi in ranges]
    y=np.array(out)
    return y-y.mean(axis=1,keepdims=True)
with open('covariance.csv','x') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(['field','first_mode','rms_over_total','projection_on_total','projection_on_other',
                     *[f'other_{lo}' for lo,hi in ranges]])
    parts={k:components(t) for k,t in [('Q',f['Q']),('L',f['L']),('signed_control',f['Q']*flip)]}
    for key,x in parts.items():
        y=parts['L' if key!='L' else 'Q']
        u=x.sum(axis=0)
        v=y.sum(axis=0)
        np.testing.assert_allclose(u,values[key]-values[key].mean(),atol=1e-14,rtol=1e-11)
        norm=np.linalg.norm
        cross=(x@y.T)/(norm(u)*norm(v))
        np.testing.assert_allclose(cross.sum(),np.corrcoef(u,v)[0,1],atol=1e-12)
        for j,(lo,hi) in enumerate(ranges):
            writer.writerow([key,lo,norm(x[j])/norm(u),x[j]@u/(u@u),cross[j].sum(),*cross[j]])
