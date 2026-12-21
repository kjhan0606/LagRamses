"""Private CPU replay of 1805007. No change to the evolving flux or to the abort."""
from pathlib import Path
import json
import shlex
import subprocess
import sys

SOURCE = "godunov_fine.kjhan.f90"
OBJ = "godunov_fine.kjhan.o"
FIELDS = """  integer :: trace_unit
  logical :: trace_faces
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:nvar,1:ndim)::low
"""
EXTRA = """  trace_faces = myid==2 .and. ilevel==6 .and. nstep_coarse==25
  if(trace_faces)then
     if(slope_type/=1.or.pressure_fix)error stop 'unexpected reconstruction'
     slope_type=0
     call unsplit(uloc,gloc,low,tmp,dx,dx,dx,dtnew(ilevel),ngrid,uouter)
     slope_type=1
  end if
"""
TRACE = """        if(trace_faces)then
           open(newunit=trace_unit,file='faces.tsv',status='unknown',position='append',action='write')
           do i=1,ngrid
              write(trace_unit,'(2(I0,1X),30(ES26.17E3,1X))') ind_cell(i),idim, &
                 uold(ind_cell(i),1:5),unew(ind_cell(i),1:5), &
                 flux(i,i3,j3,k3,1:5,idim),flux(i,i3+i0,j3+j0,k3+k0,1:5,idim), &
                 low(i,i3,j3,k3,1:5,idim),low(i,i3+i0,j3+j0,k3+k0,1:5,idim)
           end do
           close(trace_unit)
        end if
"""


def build(base, delta, oct_trial=False):
    path = Path(SOURCE)
    before, start, rest = path.read_text().partition("\nsubroutine godfine1(")
    body, end, after = rest.partition("\nend subroutine godfine1")
    assert start and end
    fields, extra, trace = FIELDS, EXTRA, TRACE
    if oct_trial:
        fields += """  integer :: pass
  logical :: flagged(2,2,2)
  real(dp) :: trial(nvar),first_state(nvar,8),heat,first_heat(8)
"""
        extra = EXTRA.replace("myid==2 .and. ilevel==6 .and. nstep_coarse==25", "ilevel==6")
        trace = ""
        anchor = "  ! Conservative update at level ilevel\n"
        assert body.count(anchor) == 1
        body = body.replace(anchor, Path("zoom_dense_oct.inc").read_text() + anchor)
    for anchor, addition in [
        ("  logical::outer_complete", fields),
        ("  call unsplit(uloc,gloc,flux,tmp,dx,dx,dx,dtnew(ilevel),ngrid,uouter)\n#endif", extra),
        ("        ! Update conservative variables new state vector", trace),
    ]:
        assert body.count("\n" + anchor) == 1
        body = body.replace("\n" + anchor, "\n" + addition + anchor)
    path.write_text(before + start + body + end + after)

    def command(log, target):
        line, = [s for s in log.read_text().splitlines()
                 if s.startswith("mpiifx ") and " -o " + target + " " in s + " "]
        return shlex.split(line)

    def run(args):
        print(shlex.join(args), flush=True)
        subprocess.run(args, check=True)

    b = base / "source/bin"
    args = command(base / "make.log", OBJ)
    args[args.index("../patch/cuRamses/" + SOURCE)] = SOURCE
    args[args.index("-I../patch/lagRamses")] = "-I."
    run(args + ["-I" + str(b)])
    link = command(delta / "commands.txt", "ramses_final3d")
    link[link.index(str(b / OBJ))] = OBJ
    link[link.index("qumond_composite_runtime.o")] = str(delta / "qumond_composite_runtime.o")
    run(link)


def analyse():
    import numpy as np
    run = Path("run")
    faces = np.loadtxt(run / "faces.tsv")
    kicks = np.loadtxt(run / "gravity_kicks_00025_rank00002.tsv")
    reference = np.loadtxt("reference.tsv")
    np.testing.assert_array_equal(kicks[:, :3], reference[:, :3])
    np.testing.assert_array_equal(kicks[np.isin(kicks[:, 1], [1046, 1241, 1306, 1501])],
                                  reference[np.isin(reference[:, 1], [1046, 1241, 1306, 1501])])
    # Compiling with the additional write changed one momentum by 1.2e-18.
    np.testing.assert_allclose(kicks, reference, rtol=0, atol=2e-17)
    delta = np.abs(kicks-reference)
    leaves = np.loadtxt(run / "composite_epoch_00051_rank00002_leaf.tsv")
    assert faces.shape == (192, 32) and np.isfinite(faces).all()
    faces = faces[np.lexsort((faces[:, 1], faces[:, 0]))].reshape(64, 3, 32)
    ids = faces[:, 0, 0].astype(int)
    assert len(set(ids)) == 64 and (faces[:, :, 0] == ids[:, None]).all()
    assert (faces[:, :, 1] == [1, 2, 3]).all()
    leaves = leaves[leaves[:, 1] == 6]
    kicks = kicks[(kicks[:, 2] == 6) & (kicks[:, 0] == 0)]
    leaves = leaves[leaves[:, 0].argsort()]
    kicks = kicks[kicks[:, 1].argsort()]
    np.testing.assert_array_equal(ids, kicks[:, 1])
    np.testing.assert_array_equal(ids, leaves[:, 0])
    assert (leaves[:, 5] == 1/64).all()
    xyz = np.floor(64 * leaves[:, 2:5]).astype(int)
    index = {tuple(x): i for i, x in enumerate(xyz)}
    assert len(index) == 64
    initial = faces[:, 0, 7:12].copy()
    np.testing.assert_allclose(initial[:, 0], leaves[:, 6], rtol=1e-13)
    np.testing.assert_allclose(initial[:, 0], kicks[:, 3], rtol=1e-13)
    original = faces[:, :, 12:22].reshape(64, 6, 5).copy()
    low = faces[:, :, 22:].reshape(64, 6, 5).copy()
    for f in (original, low):
        f[:, 1::2] *= -1
    final = initial.copy()
    for axis in range(3):
        np.testing.assert_allclose(final, faces[:, axis, 7:12], atol=1e-16, rtol=1e-13)
        final += original[:, 2*axis] + original[:, 2*axis+1]
    target = kicks[:, [4, 9, 10, 11, 12]]
    np.testing.assert_allclose(final, target, atol=1e-16, rtol=1e-13)

    def thermal(u):
        assert (u[:, 0] > 0).all()
        return u[:, 4] - 0.5 * (u[:, 1:4]**2).sum(axis=1) / u[:, 0]

    e0, e1 = thermal(initial), thermal(final)
    bad = e1 <= 0
    assert list(ids[bad]) == [1046, 1241, 1306, 1501] and min(e0) > 0
    # Project signed increments on the initial cell velocity. The negative
    # quadratic remainder includes the change of velocity from all six faces.
    v = initial[:, 1:4] / initial[:, :1]
    linear = original[:, :, 4] - (v[:, None] * original[:, :, 1:4]).sum(axis=2)
    linear += 0.5 * (v*v).sum(axis=1)[:, None] * original[:, :, 0]
    recoil = -0.5 * ((final[:, 1:4] - v * final[:, :1])**2).sum(axis=1) / final[:, 0]
    np.testing.assert_allclose(e0 + linear.sum(axis=1) + recoil, e1, rtol=0, atol=1e-16)
    # Test paired replacement only on internal faces, in post-processing.
    # An exterior flux would also have to update the next coarser level.
    neighbor = np.full((64, 6), -1, dtype=int)
    for i, x in enumerate(xyz):
        for j in range(6):
            y = x.copy()
            y[j//2] += 2*(j % 2)-1
            k = index.get(tuple(y % 64), -1)
            neighbor[i, j] = k
            if k >= 0:
                for f in (original, low):
                    np.testing.assert_allclose(f[i, j], -f[k, j^1], atol=1e-16, rtol=1e-12)
    internal = neighbor >= 0
    near = internal & (bad[:, None] | bad[neighbor])
    results = {}
    for key, mask in (("all_local", near), ("local_x", near), ("local_y", near), ("local_z", near)):
        if key != "all_local":
            mask = mask & (np.arange(6)//2 == "xyz".index(key[-1]))
        diff = ((low - original)*mask[:, :, None]).sum(axis=1)
        np.testing.assert_allclose(diff.sum(axis=0), 0, atol=1e-13)
        e = thermal(final + diff)
        results[key] = dict(nfaces=int(mask.sum()//2), minimum=float(e.min()),
                            nonpositive=int((e <= 0).sum()), affected=e[bad].tolist())
    all_low = thermal(initial + low.sum(axis=1))
    print(json.dumps(dict(changed_entries=int((delta != 0).sum()), max_kick_change=float(delta.max()), cells=len(ids), bad=ids[bad].tolist(), coordinates=xyz[bad].tolist(),
                          internal_neighbors=np.where(internal, ids[neighbor], -1)[bad].tolist(),
                          initial=e0[bad].tolist(), final=e1[bad].tolist(),
                          face_linear=linear[bad].tolist(), velocity_remainder=recoil[bad].tolist(),
                          all_low_min=float(all_low.min()), all_low_bad=all_low[bad].tolist(),
                          paired=results, max_abs_closure=np.abs(final-target).max(),
                          old_to_initial_max=np.abs(initial-faces[:, 0, 2:7]).max()),
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    if sys.argv[1] in ("build", "oct"):
        build(*map(Path, sys.argv[2:]), oct_trial=sys.argv[1] == "oct")
    elif sys.argv[1] == "analyse":
        analyse()
    else:
        raise SystemExit("expected build, oct or analyse")
