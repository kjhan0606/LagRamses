"""Stage exactly matched hydro tests with a common step cap and the same gas physics."""
from pathlib import Path
import hashlib
import sys
from paired_shock_ic import make_fields

NSTEP = 240
METHODS = (("llf", "llf", 1, "1d-4"), ("hllc", "hllc", 1, "1d-4"),
           ("mc", "hllc", 2, "1d-4"), ("strong", "llf", 1, "1.0d0"))


def generate(template):
    assert hashlib.sha256(template.read_bytes()).hexdigest() == (
        "c926df199f99d7c689e232a2bf322e863d1076a6689271a84e8b28a4147753e5")
    raw = template.read_text()
    table, paths = [], []
    for size in (64, 32):
        lev = size.bit_length()-1
        for kind in ("collision", "shear"):
            fields = Path.cwd()/"fields"/f"{kind}_{size}_2"
            for l in (lev, lev+1):
                make_fields(fields/f"ic{l}", 2**l, 2, kind, size)
            for tag, solver, mode, beta in METHODS:
                if tag == "strong" and kind == "shear":
                    continue
                name = f"{kind}_{size}_{tag}"
                table.append(f"{len(table)} {name} {lev} 2 {kind} {beta}")
                for steps in (2, NSTEP):
                    case = Path(name)/f"n{steps}"
                    (case/"run").mkdir(parents=True)
                    for l in (lev, lev+1):
                        (case/f"ic{l}").symlink_to(fields/f"ic{l}")
                    # Always replace from the original lines, including the two IC labels.
                    change = {"nstepmax":str(steps), "aexp_step_limit":"0.000375",
                              "nsubcycle":f"{lev+1}*1", "nexpand":f"{lev+1}*0",
                              "initfile(1)":f"'../ic{lev}'", "initfile(2)":f"'../ic{lev+1}'",
                              "levelmin":str(lev), "levelmax":str(lev+1),
                              "ngridtot":str(240000 if size==64 else 60000),
                              "m_refine":f"{lev+1}*-1.", "slope_type":str(mode),
                              "riemann":f"'{solver}'", "beta_fix":beta}
                    lines = raw.splitlines()
                    for k, v in change.items():
                        i, = [i for i,s in enumerate(lines) if s.startswith(" "+k+"=")]
                        lines[i] = f" {k}={v}"
                    path = case/"run/effective.nml"
                    path.write_text("\n".join(lines)+"\n")
                    final = path.read_text().splitlines()
                    assert final == lines
                    for key in ("noutput=1", "aout=1.1", "tout=1.0d100", "foutput=1000000000",
                                "fbackup=1000000000", "cosmo=.true.", "pic=.false.", "nparttot=0",
                                "poisson=.true.", "gravity_type=1", "gravity_params=3*0.0d0",
                                "use_mond=.false.", "ic_refmap_fixed=.true.", "hydro=.true.",
                                "pressure_fix=.true.", "interpol_var=1", "gamma=1.6666666666666667",
                                "courant_factor=0.4", "t_star=0.", "sink=.false.", "eps_star=0.",
                                "cooling=.false.", "metal=.false.", "rt=.false.", "jeans_ncells=0.",
                                "dust_mass_enabled=.false.", "isothermal=.false.", "abort_on_mg_nonconvergence=.true."):
                        assert final.count(" "+key) == 1
                    paths.append(str(path.resolve()))
    assert len(set(table)) == 14 and len(set(paths)) == 28
    Path("cases.txt").write_text("\n".join(table)+"\n")
    Path("paths.txt").write_text("\n".join(paths)+"\n")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
