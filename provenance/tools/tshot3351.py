"""Recover the capped halo response with paired hemispheres and independent particles."""
from tcap3351 import (np, root, orders, read_csv, write_csv, Path, response, T, unpack, rms,
                      halo_structure, quad)

rng = np.random.default_rng(33511764368)
inputs = root/'tcap3351_1764364'
budget = read_csv(root/'tparent3351_1764368'/'budget.csv')
coefs = read_csv(inputs/'coefficients.csv')
targets = read_csv(inputs/'fits.csv')
rings = read_csv(root/'tfield3351_1764227'/'rings.csv')
rows, checks = [], []
u2 = np.array([quad(lambda z:(1-z*z)**l,0,1)[0] for l in orders])


def sample(count,lo,hi,rs,a,norm):
    # Rejection sample the NFW shell. Its radial PDF increases up to rs.
    assert hi<rs
    top = hi/(rs+hi)**2
    parts = []
    left = count
    while left>0:
        x = rng.uniform(lo,hi,2*left+16)
        x = x[rng.random(len(x))*top < x/(rs+x)**2][:left]
        left -= len(x)
        parts.append(x)
    w = np.sin(np.pi*(np.concatenate(parts)-lo)/(hi-lo))**2
    z = rng.uniform(-1,1,count)
    xy = np.sqrt(1-z*z)*np.exp(-2j*np.pi*rng.random(count))
    basis = w[:,None]*xy[:,None]**orders
    perturb = (basis@a.conj()).real
    assert np.max(abs(perturb))<=.20000001
    # Invert a direction with probability (1-perturb)/2. All modes are odd.
    sign = np.where(2*rng.random(count)<1+perturb,1.,-1.)
    return 2*(sign@basis)/count/norm


for ml in (.5,.7):
    rr = [v for v in rings if float(v['ml'])==ml and v['kind']=='none']
    r = np.array([float(v['kpc']) for v in rr])
    m,c = float(rr[0]['m200']),float(rr[0]['c'])
    rs = halo_structure(m,0.)[0]/c
    ranges = [(r[0],r[1]),(r[1],r[2]),(.4*r[0],r[0])]
    A = T@np.stack([response(r,m,c,*s) for s in ranges],axis=-1).transpose(1,0,2)
    choose = lambda v: float(v['ml'])==ml and v['mode']=='fine' and float(v['cap'])==.2
    for kind in ('broad','strict'):
        ref, = [v for v in targets if choose(v) and v['kind']==kind]
        a = np.full((13,3),np.nan+0j)
        for v in coefs:
            if choose(v) and v['kind']==kind:
                a[int(v['m'])//2,int(v['shell'])] = float(v['cos'])-1j*float(v['sin'])
        assert np.max(abs(a).sum(axis=0))<=.20000001
        amp = rms(unpack((A@a[:,:,None])[:,:,0].T))
        signal = float(ref['signal'])
        left = signal*float(ref['residual'])
        draws = 256
        trial = 2048
        errors = np.zeros((draws,13,2),complex)
        per = np.zeros((13,3))
        trial_var = np.zeros_like(per)
        for j,(lo,hi) in enumerate(ranges):
            b, = [v for v in budget if float(v['ml'])==ml and int(v['level'])==12 and
                  int(v['order'])==1 and int(v['shell'])==j]
            np.testing.assert_allclose([lo,hi],[float(b['lo']),float(b['hi'])])
            norm = float(b['w2'])*u2
            # For odd perturbations |basis|² has exactly the isotropic mean.
            var = 4/norm-abs(a[:,j])**2
            trial_var[:,j] = var/trial
            per[:,j] = var/float(b['n'])
            for i in range(draws):
                error = sample(trial,lo,hi,rs,a[:,j],norm)-a[:,j]
                errors[i] += A[:,:,j]*error[:,None]
        def propagate(var):
            return np.sqrt((A*A*var[:,None,:]).sum()/4)
        expected = propagate(trial_var)
        empirical = np.sqrt((abs(errors)**2).sum(axis=(1,2)).mean()/4)
        ratio = empirical/expected
        assert .8<ratio<1.2
        checks.append(dict(ml=ml,kind=kind,n=trial,draws=draws,expected=expected,empirical=empirical,
                           ratio=ratio,mean_error=np.linalg.norm(errors.mean(axis=0))/2))
        for level in (11,12,13,14):
            noise = propagate(per/8**(level-12))
            rows.append(dict(ml=ml,kind=kind,level=level,signal=signal,fitted=amp,remaining=left,
                             noise=noise,over_signal=noise/signal,over_fit=noise/amp,over_remaining=noise/left))
write_csv(Path('checks.csv'),checks)
write_csv(Path('noise.csv'),rows)
