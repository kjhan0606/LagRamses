"""Matched planar inflow and translating shear. The only body force is zero."""
from pathlib import Path
import hashlib
import struct
import sys
import numpy as np
from scipy.io import FortranFile

STEPS = 120
SPEED = 1.5
BOXES = (2, 32)  # comoving kpc/h
SLUGS = ("collision", "shear")
PIN = {16: "677e0a2cff2e54b585329d6c0540d09fa2f120434efbf2b1c0b0d8bc4f195e9e",
       32: "1e7b2c1fdd159edefd420778d65d7305657cb84429400bd026bb9b5bf7aadfd0"}


def speed(x, kind):
    if kind == "collision":
        return np.array([np.where(x < .5, SPEED, -SPEED), 0.*x, 0.*x])
    if kind != "shear":
        raise ValueError(kind)
    return SPEED*np.array([np.ones_like(x), np.cos(4*np.pi*x), np.sin(4*np.pi*x)])


def make_fields(path, n, box, kind, base):
    path.mkdir(parents=True)
    v = speed((np.arange(n)+.5)/n, kind)
    shape = (n,)*3
    refine = np.zeros(shape, "<f4")
    if n == base:
        k = slice(3*n//8, 5*n//8)
        refine[k, k, k] = 1.
    fields = dict(deltab=np.zeros_like(refine), refmap=refine)
    for i, key in enumerate("xyz"):
        fields["velb"+key] = np.broadcast_to(v[i].astype("<f4"), shape)
    head = struct.pack("<3i9f", n, n, n, box/1000/.6736/n, 0, 0, 0, .02, .315, .685, 67.36, .0493017)
    for key, field in fields.items():
        file = path/("ic_"+key)
        with file.open("xb") as fd:
            stream = FortranFile(fd, "w", header_dtype="<u4")
            stream.write_record(np.frombuffer(head, dtype="u1"))
            for slab in field:
                stream.write_record(slab)
        with FortranFile(file, "r") as f:
            assert f.read_record("u1").tobytes() == head
            np.testing.assert_array_equal(np.array([f.read_reals("<f4") for _ in range(n)]),
                                          field.reshape(n, n*n))
        assert file.stat().st_size == 56 + n*(8+4*n*n)


def settings(template, n, beta, updates):
    if hashlib.sha256(template.read_bytes()).hexdigest() != PIN[n]:
        raise ValueError("Incorrect zero-force template")
    s = template.read_text()
    for old, new in ((" nstepmax=28", f" nstepmax={updates}"),
                     (" pressure_fix=.false.", " pressure_fix=.true.\n beta_fix="+str(beta)+".0d0"),
                     ("&REFINE_PARAMS", "&REFINE_PARAMS\n interpol_var=1")):
        assert s.count(old) == 1
        s = s.replace(old+"\n", new+"\n")
    b = n.bit_length()-1
    for key in ("noutput=1", "aout=1.1", "tout=1.0d100", "foutput=1000000000", "fbackup=1000000000",
                "pic=.false.", "nparttot=0", "poisson=.true.", "gravity_type=1", "gravity_params=3*0.0d0",
                "use_mond=.false.", "cosmo=.true.", "ic_refmap_fixed=.true.", "hydro=.true.",
                "slope_type=1", "riemann='llf'", "pressure_fix=.true.", f"beta_fix={beta}.0d0",
                "interpol_var=1", f"levelmin={b}", f"levelmax={b+1}", f"nstepmax={updates}",
                "gamma=1.6666666666666667", "aexp_step_limit=0.00075", "courant_factor=0.4",
                "t_star=0.", "sink=.false.", "eps_star=0.", "cooling=.false.", "metal=.false.",
                "rt=.false.", "dust_mass_enabled=.false.", "jeans_ncells=0.", "isothermal=.false.",
                "abort_on_mg_nonconvergence=.true."):
        assert s.splitlines().count(" "+key) == 1, key
    return s


def main(repo):
    root = Path.cwd()
    table = []
    paths = []
    for i, n in enumerate((16, 32)):
        level = n.bit_length()-1
        ref = repo/f"min{n}_advected/run/effective.nml"
        for j, box in enumerate(BOXES):
            for kind in SLUGS:
                inputs = root/"fields"/f"{kind}_{n}_{box}"
                for l in (level, level+1):
                    make_fields(inputs/f"ic{l}", 2**l, box, kind, n)
                for beta in (0, 1):
                    name = f"{kind}_{n}_{box}_b{beta}"
                    table.append(f"{2*i+j} {name} {level} {box} {kind} {beta}")
                    for steps in (2, STEPS):
                        dst = root/name/f"n{steps}"
                        (dst/"run").mkdir(parents=True)
                        for l in (level, level+1):
                            (dst/f"ic{l}").symlink_to(inputs/f"ic{l}")
                        p = dst/"run/effective.nml"
                        p.write_text(settings(ref, n, beta, steps))
                        paths.append(str(p.resolve()))
    assert len(set(table)) == 16 and len(set(paths)) == 32
    Path("cases.txt").write_text("\n".join(table)+"\n")
    Path("paths.txt").write_text("\n".join(paths)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
