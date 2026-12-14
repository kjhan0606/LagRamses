"""Static positive-EH rational BIMOND reference. Periodic cubic mesh, G=1."""
from dataclasses import dataclass
from itertools import product

import numpy as np

from analyze_qumond_spherical_reference import FOURPI, fourth_order_force, periodic_poisson


@dataclass
class Solution:
    ordinary: np.ndarray
    twin: np.ndarray
    difference_potential: np.ndarray
    iterations: int
    relative_residual: float


def divergence(phi, dx, a0):
    """Mean of eight negative-adjoint divergences of oriented nonlinear fluxes."""
    out = np.zeros_like(phi, dtype=float)
    edges = [(np.roll(phi,-1,i)-phi)/dx for i in range(3)]
    pairs = [(edge,np.roll(edge,1,i)) for i,edge in enumerate(edges)]
    for sides in product((0,1),repeat=3):
        g = [pair[side] for pair,side in zip(pairs,sides)]
        norm = np.sqrt(sum(x*x for x in g))
        mu = norm/(norm+4*a0)
        for i,side in enumerate(sides):
            flux = mu*g[i]
            out += np.roll(flux,-1,i)-flux if side else flux-np.roll(flux,1,i)
    return out/(8*dx)


def difference(rhs, dx, a0, tol, max_steps):
    norm = np.linalg.norm(rhs)
    phi = np.zeros_like(rhs)
    if norm == 0:
        if np.any(rhs):
            raise ArithmeticError("Unresolved difference norm")
        return phi,0,0.
    residual = rhs.copy()
    step = 1.
    for iteration in range(max_steps+1):
        relative = np.linalg.norm(residual)/norm
        if not np.isfinite(relative):
            raise ArithmeticError("Nonfinite flux residual")
        if relative <= tol:
            return phi,iteration,float(relative)
        if iteration==max_steps:
            break
        direction = periodic_poisson(residual/FOURPI,dx)
        # Along the descent direction the energy derivative increases
        # monotonically. Stop short of the minimum with at most one
        # quarter of the original directional derivative magnitude.
        slope = np.sum(direction*residual)
        if not np.isfinite(slope) or slope>=0:
            raise ArithmeticError("Invalid descent direction")
        if iteration==0:
            peak = max(np.max(abs(np.roll(direction,-1,i)-direction))/dx for i in range(3))
            step = .5+np.sqrt(.25+4*a0/peak)
        lo,hi = 0.,None
        for _ in range(64):
            trial = phi+step*direction
            trial -= trial.mean()
            next_residual = rhs-divergence(trial,dx,a0)
            ratio = np.sum(direction*next_residual)/slope
            if 0<=ratio<=.25:
                phi,residual = trial,next_residual
                break
            if ratio<0:
                hi = step
            else:
                lo = step
            step = 2*lo if hi is None else .5*(lo+hi)
        else:
            raise ArithmeticError("Could not bracket descent step")
    raise ArithmeticError(f"Unconverged difference field: relative residual {relative}")


def solve(ordinary, twin, dx, a0, *, tol=1.e-9, max_steps=500):
    """Solve for accelerations in both sectors, with separate density means removed."""
    a,b = (np.asarray(x,dtype=float) for x in (ordinary,twin))
    if (a.ndim!=3 or len(set(a.shape))!=1 or len(a)<4 or b.shape!=a.shape
            or not all(np.all(np.isfinite(x)&(x>=0)) for x in (a,b))
            or not np.isfinite([dx,a0,tol]).all() or min(dx,a0)<=0 or not 0<tol<1 or max_steps<1):
        raise ValueError("Invalid sector densities, spacing or solver settings")
    delta = a-b
    rhs = FOURPI*(delta-delta.mean())
    phi,count,err = difference(rhs,dx,a0,tol,max_steps)
    total = periodic_poisson(a+b,dx)
    return Solution(fourth_order_force(.5*(total+phi),dx),fourth_order_force(.5*(total-phi),dx),phi,count,err)
