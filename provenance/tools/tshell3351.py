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
for ml in (.5,.7):
    for mode,job in [('base',1764225),('wide',1764226),('fine',1764227)]:
        path = root/f'tfield3351_{job}'
        rr = [a for a in read_csv(path/'rings.csv') if float(a['ml'])==ml and a['kind']=='none']
        r = np.array([float(a['kpc']) for a in rr])
        mass,c = float(rr[0]['m200']),float(rr[0]['c'])
        assert [int(a['arcsec']) for a in rr]==[40,72,104]
        if mode=='base':
            ranges = [(r[0],r[1]),(r[1],r[2]),(.4*r[0],r[0])]
            mat = np.stack([response(r,mass,c,*s) for s in ranges],axis=-1).transpose(1,0,2)
            reference = [*r,mass,c]
        np.testing.assert_allclose([*r,mass,c],reference)
        data = np.load(path/'forces.npz',allow_pickle=False)
        for kind in ('none','broad','strict'):
            b,q,h = data[f'{kind}_{ml}']
            delta = q-h
            odd = .5*(delta-np.roll(delta,180,axis=1))
            target = transforms@odd
            coeff = np.fft.rfft(target,axis=1)[:,orders].T/180
            for count in (1,2,3):
                design = transforms[:count]@mat[:,:,:count]
                amp = np.linalg.solve(design,coeff[:,:count,None])[:,:,0]
                raw = (mat[:,:,:count]@amp[:,:,None])[:,:,0]
                np.testing.assert_allclose(raw@transforms[:count].T,coeff[:,:count],atol=1e-12)
                meta = dict(ml=ml,mode=mode,kind=kind,shells=count)
                for j,l in enumerate(orders):
                    for k in range(count):
                        params.append(dict(**meta,l=l,shell=k,cos=amp[j,k].real,sin=-amp[j,k].imag,
                                           condition=np.linalg.cond(design[j])))
                for limit in (1,3,5,9,15,25):
                    keep = orders<=limit
                    pred = unpack((raw*keep[:,None]).T)
                    err = transforms@(odd-pred)
                    a = amp[keep].T
                    bound = abs(a).sum(axis=1).max()
                    # On the unit disc the angular series is harmonic. Maximum
                    # absolute value occurs on its edge. Bound the unsampled
                    # interval by the maximum first derivative times half-step.
                    series = np.zeros((count,4096),complex)
                    series[:,orders[keep]] = a
                    peak = abs(np.fft.fft(series).real).max(axis=1)
                    upper = peak+np.pi/4096*(abs(a)@orders[keep])
                    fits.append(dict(**meta,limit=limit,bound=bound,peak=peak.max(),upper=upper.max(),
                                     positive=int(upper.max()<1),bend=rms(err[0])/rms(target[0]),
                                     slope=rms(err[1])/rms(target[1]),mean=rms(err[2])/rms(target[2]),
                                     total=rms(odd-pred)/rms(odd)))
assert (len(fits),len(params))==(324,1404)
prior = read_csv(root/'tharm3351_1764312'/'fits.csv')
for rec in prior:
    row, = [a for a in fits if a['shells']==1 and all(str(a[k])==rec[k] for k in ('ml','mode','kind','limit'))]
    np.testing.assert_allclose([row['bound'],row['bend'],row['slope']],
                               [float(rec[k]) for k in ('bound','unmatched','slope_relative')],atol=1e-11)
write_csv(Path('fits.csv'),fits)
write_csv(Path('coefficients.csv'),params)
