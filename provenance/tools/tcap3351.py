"""NGC 3351 odd angular power and an inverse density test, no kinematics."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from ngc2403_external_halo import G, DARK_FRACTION, M_PER_KPC, halo_structure, dm_v2, nfw_f
from vla_angst_metadata import read_csv, write_csv

assert __debug__
root = Path('provenance/results')
fits, params = [], []
weights = np.array([-.5,1.,-.5])
orders = np.arange(1,26,2)
phi = np.arange(360)*np.pi/180
templates = np.exp(1j*orders[:,None]*phi)
cache = {}


def response(r,m,c,lo,hi):
    # Inward dPhi/dr for a sectoral harmonic of unit fractional density.
    r200,nominal = halo_structure(m,0.)
    np.testing.assert_allclose(nominal,c)
    rs = r200/c
    scale = G*DARK_FRACTION*m*1e16/(M_PER_KPC*nfw_f(c))
    def envelope(s):
        return np.sin(np.pi*(s-lo)/(hi-lo))**2
    def field(x,l,full=False):
        # 4 pi G rho(s) s ds in the working acceleration units times length
        def f(s):
            return (1. if full else envelope(s))/(rs+s)**2
        a,b = (0.,x) if full else (lo,hi)
        mid = np.clip(x,a,b)
        inner = quad(lambda s:f(s)*(s/x)**(l+1),a,mid,epsabs=1e-16)[0]
        outer = quad(lambda s:f(s)*(x/s)**l,mid,b,epsabs=1e-16)[0]
        return scale/(2*l+1)*np.array([-(inner+outer),((l+1)*inner-l*outer)/x])
    for x in r:
        np.testing.assert_allclose(field(x,0,True)[1],dm_v2(x,m,r200,c)*1e16/(M_PER_KPC*x),rtol=1e-11)
    for l in orders:
        for x in [*r,(lo+hi)/2]:
            h = x*1e-5
            derivative = (field(x+h,l)[0]-field(x-h,l)[0])/(2*h)
            np.testing.assert_allclose(derivative,field(x,l)[1],rtol=1e-6,atol=1e-10)
    return np.array([[field(x,l)[1] for l in orders] for x in r])


def rms(y):
    return np.sqrt(np.mean(y*y))


def unpack(coeff):
    return (coeff@templates).real


transforms = np.array([weights,[-1.,0.,1.],[1/3,1/3,1/3]])

def project(z,cap):
    mod = abs(z)
    u = np.sort(mod,axis=0)[::-1]
    t = ((u.cumsum(axis=0)-cap)/np.arange(1,len(u)+1)[:,None]).max(axis=0)
    return z*np.maximum(0,1-np.maximum(0,t)/np.maximum(mod,1e-30))


def fit(A,b,cap):
    # Complex group L1 constraints, independently on each shell.
    step = 1/np.linalg.norm(A,ord=2,axis=(1,2)).max()**2
    x = np.zeros((len(A),3),complex)
    y = x.copy()
    adj = A.transpose(0,2,1)
    def grad(z):
        return (adj@(A@z[:,:,None]-b[:,:,None]))[:,:,0]
    for i in range(10000):
        prev = x
        x = project(y-step*grad(y),cap)
        y = x+i/(i+3)*(x-prev)
        if i%25==0:
            g = grad(x)
            gap = (np.vdot(g,x).real+cap*abs(g).max(axis=0).sum())/(.5*np.vdot(b,b).real)
            if gap < 1e-7:
                assert gap>=-1e-12 and abs(x).sum(axis=0).max()<=cap+1e-12
                return x,gap,i
    raise RuntimeError((cap,gap))


T = transforms[:2]/np.linalg.norm(transforms[:2],axis=1)[:,None]
np.testing.assert_allclose(T.T@T,np.eye(3)-np.ones((3,3))/3,atol=1e-14)
if __name__ == '__main__':
    for ml in (.5,.7):
        bank = {}
        for mode,job in [('base',1764225),('wide',1764226),('fine',1764227)]:
            path = root/f'tfield3351_{job}'
            rr = [a for a in read_csv(path/'rings.csv') if float(a['ml'])==ml and a['kind']=='none']
            r = np.array([float(a['kpc']) for a in rr])
            mass,c = float(rr[0]['m200']),float(rr[0]['c'])
            if mode=='base':
                ranges = [(r[0],r[1]),(r[1],r[2]),(.4*r[0],r[0])]
                mat = np.stack([response(r,mass,c,*s) for s in ranges],axis=-1).transpose(1,0,2)
                reference = [*r,mass,c]
            np.testing.assert_allclose([*r,mass,c],reference)
            data = np.load(path/'forces.npz',allow_pickle=False)
            for kind in ('broad','strict'):
                b,q,h = data[f'{kind}_{ml}']
                delta = q-h
                odd = .5*(delta-np.roll(delta,180,axis=1))
                bank[mode,kind] = T@odd
        for (mode,kind),target in bank.items():
            coeff = np.fft.rfft(target,axis=1)[:,orders].T/180
            for cap in (.05,.10,.20,.40):
                a,gap,it = fit(T@mat,coeff,cap)
                pred = unpack(((T@mat)@a[:,:,None])[:,:,0].T)
                meta = dict(ml=ml,mode=mode,kind=kind,cap=cap)
                for j,l in enumerate(orders):
                    for s in range(3):
                        params.append(dict(**meta,m=l,shell=s,cos=a[j,s].real,sin=-a[j,s].imag))
                other = bank[mode,'strict' if kind=='broad' else 'broad']
                fine = bank['fine',kind]
                err = target-pred
                fits.append(dict(**meta,gap=gap,iterations=it,signal=rms(target),residual=rms(err)/rms(target),
                                 bend=rms(err[0])/rms(target[0]),slope=rms(err[1])/rms(target[1]),
                                 other_mask=rms(other-pred)/rms(other),fine=rms(fine-pred)/rms(fine),
                                 grid_change=rms(fine-target)/rms(fine)))
    assert (len(fits),len(params))==(48,1872)
    write_csv(Path('fits.csv'),fits)
    write_csv(Path('coefficients.csv'),params)
