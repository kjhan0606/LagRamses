"""Map rotation frames to exact AMR leaf addresses for a native force replay."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_ring_forces import leaf_forces, ring_directions, take_cells


def directions(axis, count):
    # The archived profile first normalizes j, then normalizes the supplied normal in measure().
    normal = np.array(axis, dtype=float)
    normal /= np.linalg.norm(normal)
    normal, radial = ring_directions(normal, count)
    return radial, np.cross(normal,radial)


def frame_directions(frame, count):
    if "spin_axis" not in frame:
        return directions(frame["j_kpc_kms"], count)
    normal, radial = ring_directions(np.array(frame["spin_axis"], dtype=float), count)
    return radial, np.cross(normal, radial)


def at_level(f, level, rows, *, potential=False):
    group = 'level_'+str(level)
    amr = f['amr'][group]
    assert np.all(take_cells(amr['son_flag'],rows)==0)
    xyz = np.column_stack([take_cells(amr[f'xg_{d}'],rows//8) for d in (1,2,3)])
    key = cell_keys(grid_parent_coordinates(xyz,level), 2**(level-1))*8 + rows%8
    fields = np.column_stack([take_cells(f[name][group][prefix+str(d)],rows)
                              for name,prefix,n in [('gravity','f_',3),('hydro','uold_',5)]
                              for d in range(1,n+1)])
    if potential:
        fields = np.column_stack((fields, take_cells(f["gravity"][group]["phi"], rows)))
    assert fields.shape == (len(rows), 8 + potential) and np.isfinite(fields).all() and np.all(fields[:, 3] > 0)
    return key, fields


def plan(snapshot, frames, model='l', *, native=None, ranks=None, potential=False):
    """Keep distinct AMR keys even when several rays sample the same leaf."""
    if native is None:
        writer, epoch, particles, leaf_count = {
            'l': (8, 572, 51043042, 52667756),
            'q': (16, 480, 0, 48499508)
        }[model]
        stars, sinks = 0, 0
    else:
        if native['model'] != model or ranks is None:
            raise ValueError('Mismatched force-clock input')
        writer, epoch, particles = ranks, native['step'], native['particles']
        stars, sinks = native['active_stars'], native['sinks']
    rng = np.random.default_rng(451572)
    with h5py.File(snapshot) as f:
        h = f['header'].attrs
        a, box, h0, om = [h[k].item() for k in ('aexp','boxlen_ini','h0','omega_m')]
        step = h['nstep_coarse'].item()
        assert h['boxlen'].item()==1 and h['ncpu'].item()==writer and step==epoch
        assert h['levelmin'].item()==8 and h['nlevelmax'].item()==20
        assert f['particles'].attrs['npart_total'].item()==particles
        if model=='q':
            assert h['qumond_source_generation'].item()==step and h['qumond_force_enabled'].item()==1
            np.testing.assert_allclose(om,h['omega_b'].item(),rtol=1.e-7,atol=0)
        assert f['sinks'].attrs['nsink'].item() == sinks
        assert f['particles'].attrs['nstar_tot'].item() == stars
        if native is not None:
            np.testing.assert_allclose(a, native['aexp'], rtol=1.e-11, atol=0)
        units = physical_units(snapshot,a,box,h0,om)
        meta = dict(step=step, a=a, time=h['time'].item(), box_kpc=units.box_kpc,
                    vel_kms=units.box_kpc*M_PER_KPC/units.time_seconds/1.e3,
                    force_si=units.box_kpc*M_PER_KPC/units.time_seconds**2, azimuths=64)
        points, selection, random = [], {}, {}
        for key,frame in frames.items():
            centre = np.array(frame['xyz_box'])
            radial, _ = frame_directions(frame, meta["azimuths"])
            r = np.array([row['r_kpc'] for row in frame['rings']])
            if not (r.size and np.isfinite(r).all() and 0 < r[0] and r[-1] < units.box_kpc / 2
                    and (np.diff(r) > 0).all()):
                raise ValueError("Expected increasing proper radii within the periodic box")
            rays = (centre+(r[:,None,None]*radial).reshape(-1,3)/units.box_kpc)%1
            rays = np.minimum(rays, np.nextafter(1., 0.))
            selection[key] = slice(len(points),len(points)+1+len(rays))
            points.extend(np.vstack((centre,rays)))
        points = np.array(points)
        levels,indices,old = leaf_forces(f,points,8,20)
        requests = list(zip(levels.tolist(),indices.tolist(),strict=True))
        if native is None or potential:
            all_leaves = 0
            for level in range(8,21):
                group = 'level_'+str(level)
                if group not in f['amr']:
                    continue
                leaves = np.flatnonzero(f['amr'][group]['son_flag'][:]==0)
                if not len(leaves):
                    continue
                all_leaves += len(leaves)
                draw = rng.choice(leaves,size=min(512,len(leaves)),replace=False)
                random[str(level)] = slice(len(requests),len(requests)+len(draw))
                requests.extend((level,int(i)) for i in draw)
            expected = leaf_count if native is None else native['leaves']
            assert all_leaves == expected
        rows, maps = [], {}
        for level in sorted(set(l for l,_ in requests)):
            ids = np.unique([i for l,i in requests if l==level])
            keys, data = at_level(f, level, ids, potential=potential)
            for j in np.argsort(keys):
                maps[level,ids[j]] = len(rows)
                rows.append((int(level),int(keys[j]),data[j]))
        ix = np.array([maps[pair] for pair in requests])
        values = np.stack([row[2] for row in rows])
        np.testing.assert_array_equal(values[ix[:len(points)],:3],old)
        meta['frames'] = {k:dict(v,index=ix[selection[k]].tolist()) for k,v in frames.items()}
        meta['samples'] = {k:ix[s].tolist() for k,s in random.items()}
    addr = [(level,k) for level,k,_ in rows]
    assert addr==sorted(set(addr)) and len(addr)<100000
    Path('clock_cells.txt').write_text(f'{step} {len(addr)}\n'+''.join(f'{l} {k}\n' for l,k in addr))
    # Only the cell addresses and scalar measurements are needed for the archive.
    np.save('checkpoint_sample.npy', values[:, :8], allow_pickle=False)
    if potential:
        np.save('checkpoint_phi.npy', values[:, 8], allow_pickle=False)
    Path('geometry.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
    print('Unique leaves',len(addr),'sampled levels',list(random),'frames',list(frames),file=sys.stderr)


if __name__=='__main__':
    assert not sys.flags.optimize
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("model", nargs="?", choices=("l", "q"), default="l")
    parser.add_argument("--potential", action="store_true")
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--ranks", type=int)
    args = parser.parse_args()
    model = args.model
    selection = json.loads(Path('measurements.json').read_text())['centre_rings'][model]
    profiles = selection['profiles']
    names = {'tag','full','intersection','partner_full'}
    assert set(selection['selections'])==names and set(selection['selections'].values())==set(profiles)
    assert set(profiles)==({'tag','partner_full'} if model=='l' else names)
    native = None if args.summary is None else json.loads(args.summary.read_text())
    plan(args.snapshot, profiles, model, native=native, ranks=args.ranks, potential=args.potential)
