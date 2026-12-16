"""NGC 3351 odd angular power and an inverse density test, no kinematics."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from ngc2403_external_halo import G, DARK_FRACTION, M_PER_KPC, halo_structure, dm_v2, nfw_f
from vla_angst_metadata import read_csv, write_csv

assert __debug__
root = Path('provenance/results')
modes, fits, cross = [], [], []
weights = np.array([-.5,1.,-.5])
orders = np.arange(1,16,2)
phi = np.arange(360)*np.pi/180
templates = np.exp(1j*orders[:,None]*phi)
cache = {}


def response(r,m,c):
    # Inward dPhi/dr for a sectoral harmonic of unit fractional density.
    r200,nominal = halo_structure(m,0.)
    np.testing.assert_allclose(nominal,c)
    rs = r200/c
    scale = G*DARK_FRACTION*m*1e16/(M_PER_KPC*nfw_f(c))
    lo,hi = r[:2]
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


for ml in (.5,.7):
    bank = {}
    for mode,job in [('base',1764225),('wide',1764226),('fine',1764227)]:
        path = root/f'tfield3351_{job}'
        rr = [a for a in read_csv(path/'rings.csv') if float(a['ml'])==ml and a['kind']=='none']
        r = np.array([float(a['kpc']) for a in rr])
        mass,c = float(rr[0]['m200']),float(rr[0]['c'])
        assert [int(a['arcsec']) for a in rr]==[40,72,104]
        if mode=='base':
            mat = response(r,mass,c)
            gain = weights@mat
            assert min(abs(gain))>1e-8
        else:
            np.testing.assert_allclose([*r,mass,c],reference)
        reference = [*r,mass,c]
        data = np.load(path/'forces.npz',allow_pickle=False)
        for kind in ('none','broad','strict'):
            b,q,h = data[f'{kind}_{ml}']
            delta = q-h
            odd = .5*(delta-np.roll(delta,180,axis=1))
            target = weights@odd
            coef = np.fft.rfft(target)/180
            np.testing.assert_allclose(coef[::2],0.,atol=1e-13)
            np.testing.assert_allclose((abs(coef)**2).sum()/2,rms(target)**2)
            coeff = coef[orders]
            amp = coeff/gain
            bank[mode,kind] = target,coeff
            meta = dict(ml=ml,mode=mode,kind=kind)
            for i,l in enumerate(orders):
                modes.append(dict(**meta,l=l,real=coeff[i].real,imag=coeff[i].imag,
                                  power=abs(coeff[i])**2/(2*rms(target)**2),
                                  response=gain[i],density=abs(amp[i])))
            for limit in (1,3,5,9,15):
                a = amp*(orders<=limit)
                predicted = unpack(mat*a)
                residual = odd-predicted
                bound = abs(a).sum()
                # The outer minus inner radial difference is not fitted.
                slope = odd[2]-odd[0]
                fits.append(dict(**meta,limit=limit,bound=bound,positive=int(bound<1),
                                 signal=rms(target),unmatched=rms(weights@residual)/rms(target),
                                 slope_relative=rms(residual[2]-residual[0])/rms(slope)))
                np.testing.assert_allclose(weights@predicted,unpack(coeff*(orders<=limit)),atol=1e-13)
    for mode,kind in bank:
        if mode=='base':
            other = [('wide',kind),('fine',kind)]
        elif mode=='fine' and kind=='broad':
            other = [('fine','strict'),('fine','none')]
        else:
            continue
        y,a = bank[mode,kind]
        for mode2,kind2 in other:
            z,b = bank[mode2,kind2]
            for limit in (1,3,5,9,15):
                fit = unpack(a*(orders<=limit))
                cross.append(dict(ml=ml,source=mode+'_'+kind,dest=mode2+'_'+kind2,limit=limit,
                                  relative=rms(z-fit)/rms(z),full_change=rms(z-y)/rms(z),
                                  cosine=(y@z)/(360*rms(y)*rms(z))))
assert (len(modes),len(fits),len(cross))==(144,90,80)
for name,table in [('modes',modes),('fits',fits),('transfer',cross)]:
    write_csv(Path(name+'.csv'),table)
