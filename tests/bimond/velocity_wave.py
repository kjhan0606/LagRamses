"""Ordinary and twin counterflow in a static background with evolving particles."""
import json
from pathlib import Path
import sys

import numpy as np

from analyze_qumond_spherical_reference import discrete_reference, fourth_order_force, periodic_poisson
from verify_bimond_evolution import evolution
from verify_bimond_two_sector import A0_CODE, prepare

N = 16
RHO = 1.e-3
SPEED = .01


def initial():
    x = (np.indices((N,)*3).reshape(3,-1).T+.5)/N
    records = np.zeros((2*N**3,8))
    for i,tag in enumerate((1,30)):
        records[i::2,:3] = x-.5
        records[i::2,3] = (-1)**i*SPEED*np.sin(2*np.pi*x[:,0])
        records[i::2,6] = RHO/N**3
        records[i::2,7] = tag
    return records


def stage(root):
    prepare(root, root/"tests/bimond/source_template.nml", cases=[("flow16",4,False,0)])
    case = root/"flow16"
    np.savetxt(case/"ic_part",initial(),fmt=["%.17e"]*7+["%d"])
    path = case/"effective.nml"
    text = path.read_text().replace("static=.true.","static=.false.").replace("nstepmax=1","nstepmax=2")
    path.write_text(text.replace("&MOND_PARAMS","&MOND_PARAMS\n courant_factor=0.05"))
    policy = root/"output_policy.json"
    info = json.loads(policy.read_text())
    info.update(purpose="two-step collisionless counterflow",nstepmax=2,expected_dumps=2,
                physics="noncosmological ordinary and twin particles only",
                estimated_maximum_bytes_per_dump=3000000,reserved_total_bytes=268435456)
    policy.write_text(json.dumps(info,indent=2)+"\n")


def check(step, dt, densities, forces):
    if step==0:
        np.testing.assert_allclose(densities,RHO,rtol=1e-12,atol=0.)
        np.testing.assert_allclose(forces,0.,rtol=0.,atol=1.e-14)
        return
    if step!=1 or not 0 < N*SPEED*dt < 1:
        raise ValueError("First drift must stay within one CIC cell")
    phase = 2*np.pi*(np.arange(N)+.5)/N
    # At each centre outgoing CIC mass cancels between the two signs.
    # The remaining signed inflow is proportional to v[j-1]-v[j+1].
    diff = -2*RHO*N*SPEED*dt*np.sin(2*np.pi/N)*np.cos(phase)
    diff = np.broadcast_to(diff[:,None,None],(N,)*3)
    np.testing.assert_allclose(densities[0]-densities[1],diff,rtol=1e-9,atol=1e-17)
    shift = N*SPEED*dt*np.sin(phase)
    for sector, delta in zip(densities,(shift,-shift)):
        expected = RHO*(1-np.abs(delta)+np.roll(np.maximum(delta,0.),1)
                        +np.roll(np.maximum(-delta,0.),-1))
        np.testing.assert_allclose(sector,np.broadcast_to(expected[:,None,None],diff.shape),
                                   rtol=1e-12,atol=0.)
    relative, boosted = discrete_reference(diff,1/N,A0_CODE)
    # The summed CIC density need not remain uniform after opposite drifts.
    common = boosted-relative+fourth_order_force(periodic_poisson(
        .5*(densities[0]+densities[1]),1/N),1/N)
    errors = {}
    for name,measured,target in (("relative",forces[0]-forces[1],relative),
                                 ("common",.5*(forces[0]+forces[1]),common)):
        error = float(np.linalg.norm(measured-target)/np.linalg.norm(target))
        if not np.isfinite(error) or error>1e-8:
            raise ValueError(f"Incorrect {name} force")
        errors[name+"_relative_rms"] = error
    return errors


def assess(root):
    case = root/"flow16"
    np.testing.assert_array_equal(np.loadtxt(case/"ic_part"),initial())
    report = {}
    def fields(step,dt,gravity,index,n):
        if n!=N:
            raise ValueError("Unexpected mesh")
        def cube(name):
            data = np.empty((N,)*3)
            data[tuple(index.transpose(2,0,1))] = gravity[name][:].reshape(-1,8)
            return data
        density = [cube("bimond_rho_"+name) for name in ("ordinary","twin")]
        force = [np.stack([cube(prefix+str(i)) for i in (1,2,3)]) for prefix in ("f_","bimond_f_twin_")]
        result = check(step,dt,density,force)
        if result:
            report.update(result)
    report["steps"] = evolution(case,steps=2,check_fields=fields)
    (root/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    {"prepare":stage,"assess":assess}[sys.argv[1]](Path.cwd())
