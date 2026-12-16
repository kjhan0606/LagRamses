"""Conservative composite-grid free Schrödinger evolution on a periodic box."""

import argparse
import json
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import bicgstab

from analyze_qumond_spherical_reference import fourth_order_force, periodic_poisson


@dataclass
class Mesh:
    owner: np.ndarray
    coarse_ids: np.ndarray
    centres: np.ndarray
    volume: np.ndarray
    fine: np.ndarray
    lo: int
    hi: int

    @property
    def size(self):
        return len(self.owner)


def create_mesh(n):
    if n < 8 or n % 4:
        raise ValueError("The coarse cube needs a multiple of four cells per side")
    lo, hi = n//4, n//2
    covered = (slice(lo, hi),)*3
    fine_box = (slice(2*lo, 2*hi),)*3
    leaves = np.ones((n,)*3, dtype=bool)
    leaves[covered] = False
    coarse_ids = np.full((n,)*3, -1, dtype=int)
    nc = int(leaves.sum())
    coarse_ids[leaves] = np.arange(nc)
    owner = coarse_ids.repeat(2, 0).repeat(2, 1).repeat(2, 2)
    side = 2*(hi-lo)
    nf = side**3
    owner[fine_box] = np.arange(nc, nc+nf).reshape((side,)*3)
    assert np.min(owner) == 0
    coarse_centres = (np.column_stack(np.nonzero(leaves)) + .5)/n
    fine_centres = (np.indices((side,)*3).reshape(3, -1).T + 2*lo + .5)/(2*n)
    volume = np.r_[np.full(nc, n**-3), np.full(nf, (2*n)**-3)]
    fine = np.arange(nc+nf) >= nc
    np.testing.assert_allclose(np.bincount(owner.ravel())/(2*n)**3, volume, rtol=0, atol=0)
    return Mesh(owner, coarse_ids, np.vstack((coarse_centres, fine_centres)), volume, fine, lo, hi)


def incidence(mesh, transverse):
    """Return oriented face jumps and conductances for the shared kinetic matrix."""
    width = 1/mesh.size
    row_parts, col_parts, data_parts = [], [], []
    conductance, crossed, groups = [], [], []
    rows = 0
    for direction in range(3):
        neighbor = np.roll(mesh.owner, -1, axis=direction)
        boundary = mesh.owner != neighbor
        left, right = mesh.owner[boundary], neighbor[boundary]
        cross = mesh.fine[left] != mesh.fine[right]
        index = np.arange(rows, rows+len(left))
        rows += len(left)
        row_parts.extend((index, index))
        col_parts.extend((left, right))
        data_parts.extend((-np.ones(len(index)), np.ones(len(index))))
        distance = width*(2.0 - 0.5*(mesh.fine[left].astype(int)+mesh.fine[right]))
        conductance.append(width**2/distance)
        crossed.append(cross)

        # A cubical fixed patch exposes four small faces per adjoining big face.
        if transverse:
            left_is_coarse = ~mesh.fine[left[cross]]
            coarse = np.where(left_is_coarse, left[cross], right[cross])
            fine = np.where(left_is_coarse, right[cross], left[cross])
            n = len(mesh.coarse_ids)
            xyz = np.floor(mesh.centres[coarse]*n).astype(int)
            group = 6*coarse+2*direction+left_is_coarse.astype(int)
            groups.append((group, coarse))
            for dim in range(3):
                if dim == direction:
                    continue
                offset = (mesh.centres[fine, dim]-mesh.centres[coarse, dim])*n/2
                orient = np.where(left_is_coarse, -1., 1.)
                for sign in (-1, 1):
                    position = xyz.copy()
                    position[:, dim] = (position[:, dim]+sign) % n
                    cell = mesh.coarse_ids[tuple(position.T)]
                    if np.any(cell < 0):
                        raise ValueError("Transverse stencil leaves the registered cubical interface")
                    row_parts.append(index[cross])
                    col_parts.append(cell)
                    data_parts.append(orient*offset*sign)
    jump = coo_matrix((np.concatenate(data_parts), (np.concatenate(row_parts), np.concatenate(col_parts))),
                      shape=(rows, len(mesh.volume))).tocsr()
    weight = np.concatenate(conductance)
    cross = np.concatenate(crossed)
    if transverse:
        group = np.concatenate([g for g, _ in groups])
        coarse = np.concatenate([p for _, p in groups])
        unique, inverse, counts = np.unique(group, return_inverse=True, return_counts=True)
        if np.any(counts != 4):
            raise ValueError("Incomplete coarse-face partition")
        # Isolate the interpolation row by removing its fine coefficient.
        coarse_rows = jump[cross].multiply(~mesh.fine).tocsr()
        orientation = np.asarray(coarse_rows.sum(axis=1)).ravel()
        accumulate = coo_matrix((orientation, (inverse, np.arange(len(inverse)))),
                                shape=(len(unique), len(inverse))).tocsr()
        check = accumulate@coarse_rows
        selector = coo_matrix((np.full(len(unique), 4.), (np.arange(len(unique)), unique//6)),
                              shape=check.shape).tocsr()
        assert np.all(unique[inverse]//6 == coarse)
        np.testing.assert_allclose((check-selector).data, 0, atol=1.e-14, rtol=0)
    return jump, weight, cross


def exact_state(centres, time, mode, amplitude):
    phase = 2*np.pi*(centres @ mode.T) - 2*np.pi**2*time*np.sum(mode**2, axis=1)
    return np.exp(1j*phase) @ amplitude


def uniform_cn(n, timestep, steps, mode, amplitude):
    x = (np.arange(n)+.5)/n
    centres = np.stack(np.meshgrid(x,x,x,indexing="ij"), axis=-1).reshape(-1,3)
    initial = exact_state(centres, 0, mode, amplitude).reshape((n,)*3)
    k = np.fft.fftfreq(n, d=1/n)*2*np.pi
    energy = 0.5*(k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2)
    factor = (1-0.5j*timestep*energy)/(1+0.5j*timestep*energy)
    return initial, np.fft.ifftn(np.fft.fftn(initial)*factor**steps)


def evolve(operator, jump, weight, cross, mesh, initial, time, steps):
    root_volume = np.sqrt(mesh.volume)
    dt = time/steps
    ident = eye(len(mesh.volume), format="csr", dtype=complex)
    lhs, rhs = ident+0.5j*dt*operator, ident-0.5j*dt*operator
    q = root_volume*initial
    initial_mass = np.vdot(q,q).real
    defect = drift = residual = signed = unsigned = 0.
    crossing_jump = jump[cross]
    for _ in range(steps):
        b = rhs@q
        new, info = bicgstab(lhs, b, x0=q, rtol=1.e-13, atol=0)
        if info != 0:
            raise ValueError(f"Composite CN solve did not converge: {info}")
        residual = max(residual, np.linalg.norm(lhs@new-b)/np.linalg.norm(b))
        midpoint = (q+new)/(2*root_volume)
        jump_midpoint = crossing_jump@midpoint
        patch_jump = crossing_jump@(midpoint*mesh.fine)
        exchange = dt*weight[cross]*np.imag(np.conj(patch_jump)*jump_midpoint)
        fine_mass_change = np.sum((abs(new[mesh.fine])-abs(q[mesh.fine]))*
                                  (abs(new[mesh.fine])+abs(q[mesh.fine])))
        defect = max(defect, abs(fine_mass_change-exchange.sum()))
        signed += float(exchange.sum())
        unsigned += float(abs(exchange).sum())
        drift = max(drift, abs(np.vdot(new,new).real-initial_mass)/initial_mass)
        q = new
    if residual > 1.e-11 or drift > 1.e-10 or defect > 1.e-11*initial_mass:
        raise ValueError("Composite CN failed residual, mass or interface-current accounting")
    return q/root_volume, dict(relative_solve_residual=float(residual), relative_mass_drift=float(drift),
                               interface_balance_error=float(defect), signed_patch_gain=signed,
                               unsigned_interface_exchange=unsigned)


def force(rho, size):
    dx = 1/size
    return fourth_order_force(periodic_poisson(rho, dx), dx)


def compare(reference, candidate, masks, *, normalizer=None):
    norm = reference if normalizer is None else normalizer
    error = candidate-reference
    if error.ndim == 4:
        error, norm = (np.sqrt(np.sum(abs(field)**2, axis=0)) for field in (error, norm))
    values = {}
    for region, mask in masks.items():
        denom = np.linalg.norm(norm[mask])
        values[region] = float(np.linalg.norm(error[mask])/denom) if denom > 0 else None
    return values


def test_mesh(n, report_size, time, steps):
    mesh = create_mesh(n)
    repeat = report_size//mesh.size
    if repeat < 1 or report_size % mesh.size:
        raise ValueError("The analysis grid must be an integer refinement of every finest grid")
    owner = mesh.owner.repeat(repeat, 0).repeat(repeat, 1).repeat(repeat, 2)
    mask = mesh.fine[owner]
    lo, hi = mesh.lo*2*repeat, mesh.hi*2*repeat
    x, y, z = np.ogrid[:report_size, :report_size, :report_size]
    # Fix the analysis-region thickness in physical units across spatial tests.
    depth = max(1, report_size//32)
    edge = (np.minimum(np.minimum(np.minimum(x-lo, hi-1-x), np.minimum(y-lo, hi-1-y)),
                       np.minimum(z-lo, hi-1-z)) < depth)
    outer = ((x >= lo-depth) & (x < hi+depth) & (y >= lo-depth) & (y < hi+depth)
             & (z >= lo-depth) & (z < hi+depth) & ~mask)
    masks = dict(box=np.ones_like(mask), fine_interface=mask & edge, fine_interior=mask & ~edge,
                 coarse_interface=outer, coarse_exterior=~mask & ~outer)
    mode = np.array([[0,0,0], [1,2,0], [-2,1,1], [1,0,-2]])
    amplitude = np.array([1., .23+.08j, -.11+.14j, .07-.06j])
    plane = np.array([[1,2,1]])
    one = np.array([1.])
    x = (np.arange(report_size)+.5)/report_size
    centres = np.stack(np.meshgrid(x,x,x,indexing="ij"), axis=-1).reshape(-1,3)
    ref0, ref1 = [abs(exact_state(centres, t, mode, amplitude).reshape((report_size,)*3))**2
                  for t in (0,time)]
    exact_force = force(ref1, report_size)
    exact_change = exact_force-force(ref0, report_size)
    u0, u1 = uniform_cn(report_size, time/steps, steps, mode, amplitude)
    uniform_force = force(abs(u1)**2, report_size)
    uniform_change = uniform_force-force(abs(u0)**2, report_size)
    exact_patch_gain = float(np.sum((ref1-ref0)[mask])/report_size**3)
    uniform_patch_gain = float(np.sum((abs(u1)**2-abs(u0)**2)[mask])/report_size**3)
    if abs(uniform_patch_gain-exact_patch_gain) > 0.01*abs(exact_patch_gain):
        raise ValueError("Uniform CN failed the analytic packet transfer comparison")
    output = {"exact_sampled_patch_gain": exact_patch_gain,
              "uniform_cn": dict(patch_gain=uniform_patch_gain, force=compare(exact_force,uniform_force,masks),
                                  force_change_over_final=compare(exact_change,uniform_change,masks,
                                                                    normalizer=exact_force))}
    q0 = exact_state(mesh.centres, 0, mode, amplitude)
    p0 = exact_state(mesh.centres, 0, plane, one)
    p1 = exact_state(mesh.centres, time, plane, one)
    root_vol = np.sqrt(mesh.volume)
    for title, use_transverse in (("two_point",False), ("transverse",True)):
        jump, weight, cross = incidence(mesh, use_transverse)
        physical = 0.5*(jump.T @ jump.multiply(weight[:,None])).tocsr()
        inv = 1/root_vol
        op = physical.multiply(inv[:,None]).multiply(inv[None,:]).tocsr()
        np.testing.assert_allclose((op-op.T).data, 0, rtol=0, atol=1.e-10)
        np.testing.assert_allclose(op@root_vol, 0, rtol=0, atol=1.e-10)
        affine = (physical @ mesh.centres)/mesh.volume[:,None]
        away = ((mesh.centres >= 2/n) & (mesh.centres <= 1-2/n)).all(axis=1)
        if not np.any(away):
            raise ValueError("No locally affine region away from periodic seam")
        affine_max = float(np.max(abs(affine[away])))
        if use_transverse and affine_max > 1.e-8:
            raise ValueError("Transverse coupling is not locally affine-exact")

        p, plane_audit = evolve(op, jump, weight, cross, mesh, p0, time, steps)
        q, packet_audit = evolve(op, jump, weight, cross, mesh, q0, time, steps)
        q_half, half_audit = evolve(op, jump, weight, cross, mesh, q0, time, 2*steps)
        f0 = force(abs(q0[owner])**2, report_size)
        f = force(abs(q[owner])**2, report_size)
        f_half = force(abs(q_half[owner])**2, report_size)
        output[title] = dict(affine_residual_max=affine_max, exposed_small_faces=int(cross.sum()),
                             plane_complex_error=float(np.linalg.norm((p-p1)*root_vol)),
                             plane_density_error=compare(np.ones_like(mask), abs(p[owner])**2, masks),
                             force=compare(exact_force, f_half, masks),
                             force_change_over_final=compare(exact_change, f_half-f0, masks,
                                                             normalizer=exact_force),
                             temporal_difference_over_final=compare(f, f_half, masks, normalizer=exact_force),
                             signed_patch_gain_error=half_audit["signed_patch_gain"]-exact_patch_gain,
                             plane_audit=plane_audit, packet_audit=packet_audit, half_step_packet_audit=half_audit)
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--meshes", nargs="+", type=int, default=[8, 16, 32])
    cli.add_argument("--report-size", type=int, default=64)
    cli.add_argument("--time", type=float, default=.003)
    cli.add_argument("--steps", type=int, default=12)
    args = cli.parse_args()
    result = {n: test_mesh(n, args.report_size, args.time, args.steps) for n in args.meshes}
    print(json.dumps(dict(time=args.time, steps=args.steps, report_size=args.report_size, tests=result),
                     indent=2, allow_nan=False))
