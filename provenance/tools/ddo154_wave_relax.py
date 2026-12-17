"""Solve the fixed-source three-dimensional DDO 154 SP ground state."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy import fft

from ddo154_wave_disc import prepare
from ddo154_wave_equilibrium import HBAR_OVER_M
from ngc2403_fr02_periodic_boxes import KPC_CM, poisson, ring_speeds
from rar_ring_projection import G, KPC

MAX_ITERATIONS = 300
RESIDUAL_TOLERANCE = 1.e-5


def inner(a,b):
    return np.sum(a*b)


class Relaxation:
    def __init__(self, shape, ds, source, mass, workers):
        assert len(set(shape))==1
        n = shape[0]
        axis = 2.*(HBAR_OVER_M*np.sin(np.pi*np.arange(n)/(2*n))/ds)**2
        self.kinetic = axis[:,None,None]+axis[None,:,None]+axis[None,None,:]
        self.source = source
        self.dv = 8.*ds**3
        self.norm = mass/self.dv
        self.ds = ds
        self.workers = workers

    def forward(self,wave):
        return fft.dctn(wave,type=2,norm="ortho",workers=self.workers)

    def inverse(self,spectrum):
        return fft.idctn(spectrum,type=2,norm="ortho",overwrite_x=True,workers=self.workers)

    def normalize(self,psi):
        return psi*np.sqrt(self.norm/inner(psi,psi))

    def state(self,psi):
        rho = psi**2
        self_phi = poisson(4.*np.pi*G*rho,self.workers,dx=self.ds)
        potential = self.source+self_phi
        tpsi = self.inverse(self.kinetic*self.forward(psi))
        kinetic = inner(psi,tpsi)/self.norm
        energy = kinetic+inner(rho,self.source+.5*self_phi)/self.norm
        mu = kinetic+inner(rho,potential)/self.norm
        residual = tpsi+(potential-mu)*psi
        absolute = np.sqrt(inner(residual,residual)/self.norm)
        return energy,mu,kinetic,residual,absolute,potential

    def run(self,psi):
        psi = self.normalize(psi)
        state = self.state(psi)
        history = []
        alpha = 1.
        for iteration in range(MAX_ITERATIONS+1):
            energy,mu,kinetic,residual,absolute,potential = state
            relative = absolute/max(1.,kinetic)
            history.append(dict(iteration=iteration,energy_per_mass_kms2=float(energy),
                                chemical_potential_kms2=float(mu),kinetic_per_mass_kms2=float(kinetic),
                                residual_kms2=float(absolute),relative_residual=float(relative)))
            if iteration%10==0 or relative<RESIDUAL_TOLERANCE:
                print("Relax",iteration,"energy",energy,"residual",relative,flush=True)
            if relative<RESIDUAL_TOLERANCE or iteration==MAX_ITERATIONS:
                break
            # Precondition the projected gradient with the shifted inverse kinetic operator.
            direction = self.inverse(self.forward(residual)/(self.kinetic+max(1.,kinetic)))
            direction -= psi*(inner(psi,direction)/self.norm)
            descent = 2.*inner(residual,direction)/self.norm
            if descent<=0.:
                raise RuntimeError("Projected gradient does not descend")
            for _ in range(24):
                trial = self.normalize(psi-alpha*direction)
                candidate = self.state(trial)
                if candidate[0] <= energy-1.e-4*alpha*descent:
                    psi,state = trial,candidate
                    alpha = min(2.,1.3*alpha)
                    break
                alpha *= .5
            else:
                raise RuntimeError("Energy line search did not converge")
        if not np.isfinite(psi).all():
            raise RuntimeError("Nonfinite ground-state iterate")
        np.testing.assert_allclose(inner(psi,psi)/self.norm,1.,rtol=0.,atol=2.e-12)
        # The nodeless condition is tested in mass, since roundoff in the distant tail can change signs.
        negative_fraction = inner(psi[psi<0.],psi[psi<0.])/self.norm
        if negative_fraction>1.e-12:
            raise RuntimeError("Relaxed state has significant negative-amplitude mass")
        return psi,state,history


def check_stationary():
    # A constant wave in a constant periodic source has zero residual.
    psi = np.ones((8,8,8))
    solver = Relaxation(psi.shape,.25,np.full_like(psi,-17.),8.,1)
    psi = solver.normalize(psi)
    state = solver.state(psi)
    np.testing.assert_allclose(state[0:3],[-17.,-17.,0.],atol=1.e-11)
    assert state[4]<1.e-11


def main(index,workers):
    check_stationary()
    case = prepare(index,workers)
    ds,psi,mass,r = (case[k] for k in ("ds","psi","mass","r"))
    coords = case["coordinate"]
    core = r<=1.
    x2 = np.broadcast_to(coords[:,None,None]**2,r.shape)[core]
    z2 = np.broadcast_to(coords[None,None,:]**2,r.shape)[core]
    rings = []
    models = {}
    for name,phi in case["baryons"].items():
        solver = Relaxation(psi.shape,ds,phi+case["envelope"],mass,workers)
        initial = solver.state(psi)
        final,state,history = solver.run(psi)
        def measure(wave,potential):
            rho = wave**2
            return dict(axis_ratio_within_1kpc=float(np.sqrt(inner(rho[core],z2)/inner(rho[core],x2))),
                        mass_inside_join_msun=float(solver.dv*np.sum(rho[r<=case["join"]])),
                        outer_mass_fraction=float(solver.dv*np.sum(rho[r>len(coords)*ds*.8])/mass))
        fields = []
        for tag,wave,evaluation in (("seed",psi,initial),("relaxed",final,state)):
            speed = ring_speeds(evaluation[-1],case["ring_r"],KPC_CM,KPC/1.e3,dx=ds)
            fields.append(dict(name=tag,**measure(wave,evaluation[-1])))
            for radius,v,ref in zip(case["ring_r"],speed,case["nfw"],strict=True):
                rings.append(dict(model=name,state=tag,radius_kpc=float(radius),
                                  circular_speed_kms=float(v),nfw_speed_kms=float(ref)))
        models[name] = dict(history=history,fields=fields,
                            converged=history[-1]["relative_residual"]<RESIDUAL_TOLERANCE)
    with Path("relaxation.json").open("x") as f:
        json.dump(dict(box_kpc=case["box"],full_mesh=case["n_full"],cell_kpc=ds,
                       wave_mass_msun=mass,join_kpc=case["join"],models=models),f,indent=2,allow_nan=False)
        f.write("\n")
    with Path("rings.csv").open("x",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rings[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rings)
    if not all(model["converged"] for model in models.values()):
        raise RuntimeError("Ground-state residual tolerance not reached")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("grid",type=int,choices=(1,2,3))
    p.add_argument("--workers",type=int,default=1)
    args = p.parse_args()
    main(args.grid,args.workers)
