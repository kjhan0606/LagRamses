"""Centred nonnegative halo counterexamples for two opposing bends."""
from itertools import product
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, eval_legendre
from scipy.optimize import linprog
from g480_shot import G,R,W,read,write

ROOT = Path('provenance/results')
JOINT = ROOT/'g480_pm_1760467/g480_joint_1760484'
RAD = np.arange(-5,6)*np.pi/32

def operators(grid,pars,n):
    m,rv,c = pars
    rs = rv/c
    # Split integration at every field point and every linear knot.
    edge = np.unique(np.r_[grid,R])
    t,w = roots_legendre(n)
    h = np.diff(edge)[:,None]/2
    s = (edge[:-1,None]+h*(1+t)).ravel()
    dm = (h*w).ravel()*m*s/(rs+s)**2/(np.log1p(c)-c/(1+c))
    basis = np.array([np.interp(s,grid,row) for row in np.eye(len(grid))[1:-1]])
    x = s[None,:]/R[:,None]
    ops = {}
    for l in (1,3):
        response = np.where(x<1,(l+1)*x**l,-l*x**(-l-1))
        angular = 2*eval_legendre(l,np.cos(RAD)).mean()/(2*l+1)
        radial = 1.e13*G*angular*((response*dm)@basis.T)/R[:,None]**2
        ops[l] = W@radial
    # First spatial moment and acceleration at the centre from the dipole.
    centre = np.array([basis@(dm*s),basis@(dm/s**2)])
    return np.column_stack([ops[1],ops[3]]),centre/centre.sum(1)[:,None]

def inequalities(grid,rs,decline):
    base = np.eye(len(grid))[:,1:-1]
    types = [(base,True)]
    if decline:
        slopes = np.diff(base,axis=0)/np.diff(grid)[:,None]
        # For each signed combination, f-f'/k is monotone on a segment.
        invk = grid*(rs+grid)/(rs+3*grid)
        for sub in (slice(None,-1),slice(1,None)):
            types.append((base[sub]-invk[sub,None]*slopes,False))
    mat,limits = [],[]
    for a,tied in types:
        for j,k in product((-1,1),repeat=2):
            mat.append(np.column_stack((j*a,k*a,np.full(len(a),-float(tied)))))
            limits.extend([0. if tied else 1.]*len(a))
    return np.vstack(mat),np.asarray(limits)

def solve(grid,pars,op,centre,model,decline,gap):
    n = len(grid)-2
    a,b = inequalities(grid,pars[1]/pars[2],decline)
    eq = np.vstack([op,np.pad(centre,((0,0),(0,n)))])
    rhs = np.r_[gap,0.,0.]
    free = (None,None)
    bounds = [(0.,0.) if model=='P3' else free]*n+[free]*n+[(0.,1.)]
    fit = linprog(np.r_[np.zeros(2*n),1.],A_ub=a,b_ub=b,A_eq=np.column_stack([eq,np.zeros(4)]),
                  b_eq=rhs,bounds=bounds,method='highs')
    assert fit.status in (0,2),fit.message
    if not fit.success:
        return None
    assert (a@fit.x-b).max()<1e-7
    np.testing.assert_allclose(eq@fit.x[:-1],rhs,atol=1e-7,rtol=0)
    coeff = np.pad(fit.x[:-1].reshape(2,n),((0,0),(1,1)))
    np.testing.assert_allclose(abs(coeff).sum(0).max(),fit.fun,atol=1e-7)
    return coeff

def main():
    row, = [r for r in read(ROOT/'ngc1744_centres_1751479/products/budgets.csv') if r['case']=='A']
    pars = [float(row[k]) for k in ('m200','r200','c200')]
    targets = [v for v in read(JOINT/'signals.csv') if v['case'] in ('A','C')]
    assert len(targets)==16
    rows,profiles = [],[]
    for step in (2.,1.,.5,.25):
        grid = np.arange(2,20+step/2,step)
        op,centre = operators(grid,pars,24)
        for x,y in zip((op,centre),operators(grid,pars,48)):
            np.testing.assert_allclose(x,y,rtol=1e-10,atol=1e-10)
        for model,decline in product(('P3','P1P3'),(False,True)):
            values = []
            for v in targets:
                gap = np.array([float(v['qumond'+r])-float(v['nfw'+r]) for r in ('152','168')])
                coeff = solve(grid,pars,op,centre,model,decline,gap)
                key = dict(step=step,model=model,decline=int(decline),case=v['case'],option=v['option'])
                peak = None
                if coeff is not None:
                    peak = abs(coeff).sum(0).max()
                    values.append(peak)
                    profiles.extend(dict(**key,r_kpc=r,a=a,b=b) for r,a,b in zip(grid,*coeff))
                rows.append(dict(**key,gap152=gap[0],gap168=gap[1],feasible=int(coeff is not None),peak_budget=peak))
            print(step,model,decline,len(values),min(values,default=None),max(values,default=None))
    write(Path('fits.csv'),rows)
    if profiles:
        write(Path('profiles.csv'),profiles)

if __name__=='__main__':
    main()
