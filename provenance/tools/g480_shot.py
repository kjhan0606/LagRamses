"""Shot covariance of two opposed acceleration bends for independent NFW particles."""
from pathlib import Path
import numpy as np
from scipy.special import eval_legendre, roots_legendre
from ngc2403_radial_contrast import contrast_weights
from rar_dwarf_rank import write
from lvhis_na import read

G = 4.30091e-6*1.e6/3.08567758149e19
R = np.arange(120,201,16)*9300*np.deg2rad(1/3600)
ids,w = contrast_weights(np.log10(R),2)
W = np.zeros((2,6))
W[np.arange(2)[:,None],ids] = w

def coefficients(r,s,e,l):
    # Legendre coefficients of d/dr of the negative softened Green function.
    a = r*r+s*s+e*e
    b = np.sqrt(((r-s)**2+e*e)*((r+s)**2+e*e))
    d = (a+b)/2
    slope = 2*r*(1-s*s/d)/b
    return (r*s/d)**l/np.sqrt(d)*((l+.5)*slope-l/r)

def check():
    mu,weights = roots_legendre(256)
    for r,s,e in [(6.,3.,0.),(7.,9.,0.),(7.,7.1,.5)]:
        direct = (r-s*mu)/(r*r+s*s+e*e-2*r*s*mu)**1.5
        for l in [0,1,2,3,15,31]:
            truth = (2*l+1)/2*np.sum(weights*eval_legendre(l,mu)*direct)
            np.testing.assert_allclose(coefficients(r,s,e,l),truth,atol=2e-11,rtol=1e-8)
    np.testing.assert_allclose(W@np.ones(6),0,atol=1e-14)

def gaussian_nodes(e,n,outer):
    # Resolve both tails beyond the last near-ring panel geometrically.
    offsets = e*2.**np.arange(0,11)
    edges = np.unique(np.clip(np.r_[0.,outer,R[0]-offsets,R[-1]+offsets,
                                    (R[:,None]+e*np.array([-8,-2,0,2,8])).ravel()],0,outer))
    t,a = roots_legendre(n)
    h = np.diff(edges)[:,None]/2
    return (edges[:-1,None]+h*(1+t)).ravel(),(h*a).ravel()

def covariance(e,n,limit,halos):
    l = np.arange(1,limit,2)
    k = np.arange(11)
    # 11 rays with a common orientation, and the opposite 11 rays.
    angular = 4*(eval_legendre(l[:,None],np.cos(k*np.pi/32)) @ np.r_[11,2*(11-k[1:])])/(121*(2*l+1))
    assert np.all(angular>0)
    out = {}
    for key,(mass,rv,c) in halos.items():
        s,ds = gaussian_nodes(e,n,rv)
        rs = rv/c
        dm = mass*s/(rs+s)**2/(np.log1p(c)-c/(1+c))*ds
        np.testing.assert_allclose(dm.sum(),mass,rtol=1e-8)
        cov = np.zeros((2,2))
        for j in range(0,len(l),64):
            block = slice(j,j+64)
            f = coefficients(R[None,:,None],s[None,None,:],e,l[block,None,None])
            # Combine signed ring coefficients before squaring.
            v = (W@f)*np.sqrt(angular[block,None,None]*dm)
            cov += (v@v.transpose(0,2,1)).sum(0)
        assert np.linalg.eigvalsh(cov).min()>0
        out[key] = cov*G**2
    return out

def main():
    base = Path('provenance/results')
    budget = read(base/'ngc1744_centres_1751479/products/budgets.csv')
    halos = {r['case']:tuple(float(r[k]) for k in ('m200','r200','c200')) for r in budget}
    assert halos['A']==halos['B']==halos['C']
    ref = read(base/'ngc1744_parent_1758264/products/mass.csv')[0]
    mp = float(ref['m200'])/float(ref['n256'])
    grids = read(base/'ngc1744_centre_grids_1751504/products/opposite_m_s2.csv')
    sky = read(base/'ngc1744_sky_1751511/products/opposite_m_s2.csv')
    targets = []
    for j,idx in enumerate(ids):
        for key in 'ABCD':
            def select(table):
                row, = [r for r in table if r['morphology']=='resolved' and r['term']==key and
                        r['statistic']=='excess_over_nfw_m_s2' and abs(float(r['middle_kpc'])-R[idx[1]])<1e-6]
                np.testing.assert_allclose([float(row[x+'_kpc']) for x in ('inner','middle','outer')],R[idx])
                return row
            g,b = select(grids),select(sky)
            np.testing.assert_allclose(float(g['base']),float(b['harmonic_zero']),atol=1e-23)
            assert int(b['n_valid'])==6
            for label,row in [('grid',g),('sky',b)]:
                variants = ['base','fine','wide'] if label=='grid' else ['harmonic_minus','harmonic_plus','mean_minus','mean_zero','mean_plus']
                for v in variants:
                    targets.append((j,key,v,float(row[v])))
    assert len(targets)==64
    rows = []
    for e in [.125,.25,.5,1.]:
        h = {k:halos[k] for k in 'AD'}
        low = covariance(e,24,1536,h)
        high = covariance(e,48,3072,h)
        for k in h:
            delta = np.linalg.norm(low[k]-high[k])/np.linalg.norm(high[k])
            assert delta<1e-5,delta
            print('quadrature',e,k,delta)
        for j,key,v,gap in targets:
            cov = high['D' if key=='D' else 'A']
            sigma = np.sqrt(cov[j,j]*mp/4096)
            mass = halos[key][0]
            rows.append(dict(epsilon_kpc=e,mid=152+16*j,case=key,variant=v,gap_si=gap,
                rho=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1]),sigma_million=np.sqrt(cov[j,j]*mass/1e6),
                sigma_l11=sigma*np.sqrt(8),sigma_l12=sigma,sigma_l13=sigma/np.sqrt(8),
                l12_noise_to_gap=sigma/abs(gap),count_equal_rms=mass*cov[j,j]/gap**2))
        for mid in (152,168):
            sub = [r for r in rows if r['epsilon_kpc']==e and r['mid']==mid]
            print(e,mid,*(f'{k}={min(r[k] for r in sub):.5g}..{max(r[k] for r in sub):.5g}'
                           for k in ('gap_si','sigma_l12','l12_noise_to_gap','count_equal_rms','rho')))
    write(Path('noise.csv'),rows)

if __name__=='__main__':
    check()
    main()
