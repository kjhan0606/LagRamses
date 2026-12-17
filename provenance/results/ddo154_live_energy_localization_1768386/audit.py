"""Localize invalid gas states in a saved, failed live-disc output without repairing it."""
import argparse
import json
from pathlib import Path
import re

import h5py
import numpy as np


def summarize(snapshot, log, seed):
    box = float(seed['box_kpc'])
    smallr = 1.e-9
    minimum = {'density': np.inf, 'internal_energy': np.inf}
    count = dict(cells=0, nonpositive_density=0, nonpositive_internal=0, nonfinite=0,
                 invalid=0, invalid_at_or_above_floor=0, invalid_inside_observed_radius=0,
                 invalid_inside_disc_height_1kpc=0, invalid_inside_disc_height_2kpc=0)
    mass = dict(total=0., invalid=0., invalid_inside_observed_radius=0.)
    invalid_bounds = dict(min_radius=np.inf, max_radius=0., min_abs_height=np.inf, max_abs_height=0.,
                          max_speed_code=0., max_density=0.)
    thermal_absolute = 0.
    thermal_negative = 0.
    worst = None
    last_ring = 7.639
    with h5py.File(snapshot,'r') as h:
        attr = h['header'].attrs
        n = 2**int(attr['levelmin'].item())
        if n != seed['mesh'] or int(attr['nlevelmax'].item()) != int(attr['levelmin'].item()) or float(attr['boxlen'].item()) != 1.:
            raise ValueError('Expected the registered fixed uniform disc mesh')
        level = int(attr['levelmin'].item())
        geometry = h[f'amr/level_{level}']
        hydro = h[f'hydro/level_{level}']
        ng = len(geometry['xg_1'])
        if ng*8 != n**3:
            raise ValueError('Incomplete uniform grid')
        child = (np.arange(8)[:,None] >> np.arange(3)) & 1
        for begin in range(0, ng, 32768):
            stop = min(ng, begin+32768)
            offset = slice(8*begin,8*stop)
            if np.any(geometry['son_flag'][offset]):
                raise ValueError('Unexpected refined cells on the fixed grid')
            centres = np.column_stack([geometry[f'xg_{axis}'][begin:stop] for axis in (1,2,3)])
            xyz = ((centres[:,None,:]+(child[None,:,:]-.5)/n)%1.-.5).reshape(-1,3)*box
            radius = np.hypot(xyz[:,0],xyz[:,1])
            height = abs(xyz[:,2])
            gas = np.column_stack([hydro[f'uold_{i}'][offset] for i in range(1,6)])
            valid_finite = np.isfinite(gas).all(axis=1)
            rho = gas[:,0]
            valid_density = valid_finite & (rho>0.)
            internal = np.zeros(len(gas))
            velocity = np.zeros((len(gas),3))
            velocity[valid_density] = gas[valid_density,1:4]/rho[valid_density,None]
            internal[valid_density] = gas[valid_density,4]-.5*np.sum(gas[valid_density,1:4]**2,axis=1)/rho[valid_density]
            valid_internal = np.isfinite(internal) & (internal>0.)
            invalid = ~valid_density | ~valid_internal
            within = radius <= last_ring
            count['cells'] += len(gas)
            count['nonfinite'] += int(np.count_nonzero(~valid_finite | ~np.isfinite(internal)))
            count['nonpositive_density'] += int(np.count_nonzero(valid_finite & (rho<=0.)))
            count['nonpositive_internal'] += int(np.count_nonzero(valid_density & (internal<=0.)))
            count['invalid'] += int(invalid.sum())
            count['invalid_at_or_above_floor'] += int(np.count_nonzero(invalid & (rho>=smallr)))
            count['invalid_inside_observed_radius'] += int(np.count_nonzero(invalid & within))
            count['invalid_inside_disc_height_1kpc'] += int(np.count_nonzero(invalid & within & (height<=1.)))
            count['invalid_inside_disc_height_2kpc'] += int(np.count_nonzero(invalid & within & (height<=2.)))
            mass['total'] += float(rho[valid_density].sum())
            mass['invalid'] += float(rho[valid_density & invalid].sum())
            mass['invalid_inside_observed_radius'] += float(rho[valid_density & invalid & within].sum())
            thermal_absolute += float(abs(internal[valid_density]).sum())
            thermal_negative += float(-internal[valid_density & (internal<=0.)].sum())
            minimum['density'] = min(minimum['density'], float(rho[valid_finite].min()))
            if valid_density.any():
                index = np.flatnonzero(valid_density)[np.argmin(internal[valid_density])]
                value = float(internal[index])
                if value < minimum['internal_energy']:
                    minimum['internal_energy'] = value
                    worst = dict(xyz_kpc=xyz[index].tolist(), density_code=float(rho[index]),
                                 internal_energy_code=value, velocity_code=velocity[index].tolist())
            if invalid.any():
                invalid_bounds['min_radius'] = min(invalid_bounds['min_radius'],float(radius[invalid].min()))
                invalid_bounds['max_radius'] = max(invalid_bounds['max_radius'],float(radius[invalid].max()))
                invalid_bounds['min_abs_height'] = min(invalid_bounds['min_abs_height'],float(height[invalid].min()))
                invalid_bounds['max_abs_height'] = max(invalid_bounds['max_abs_height'],float(height[invalid].max()))
                invalid_bounds['max_speed_code'] = max(invalid_bounds['max_speed_code'],float(np.linalg.norm(velocity[invalid],axis=1).max()))
                invalid_bounds['max_density'] = max(invalid_bounds['max_density'],float(rho[invalid & valid_density].max(initial=0.)))
        time = float(attr['time'].item())
        step = int(attr['nstep_coarse'].item())
    if not count['invalid']:
        raise ValueError('The expected invalid state was not reproduced')
    history=[]
    current_step=None
    for line in log.read_text(errors='replace').splitlines():
        match=re.search(r'Fine step=\s*(\d+).*?t=\s*([-+0-9.Ee]+)',line)
        if match:
            current_step=(int(match[1]),float(match[2]))
        match=re.search(r'godunov\+sync.*?eint_min=\s*([-+0-9.Ee]+)\s+neg=\s*(\d+)',line)
        if match and int(match[2])>0:
            history.append(dict(step=current_step[0] if current_step else None,
                                time_code=current_step[1] if current_step else None,
                                minimum_internal_energy_code=float(match[1]),count=int(match[2])))
    return dict(mesh=n, step=step, time_code=time, time_myr=time*seed['time_unit_s']/(365.25*86400.*1.e6),
                counts=count, minima=minimum, invalid_bounds_kpc_and_code=invalid_bounds, worst=worst,
                invalid_gas_mass_fraction=mass['invalid']/mass['total'],
                invalid_mass_inside_observed_radius_fraction=mass['invalid_inside_observed_radius']/mass['total'],
                negative_over_absolute_internal_energy=thermal_negative/thermal_absolute,
                first_logged_negative=history[0] if history else None,
                last_logged_negative=history[-1] if history else None, negative_history_samples=len(history))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('snapshot','log','seed'):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    print(json.dumps(summarize(a.snapshot,a.log,json.loads(a.seed.read_text())),indent=2,allow_nan=False))
