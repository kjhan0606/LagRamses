"""Matched Group 434 adiabatic startup decks and initial particle census only."""
import hashlib
import json
from pathlib import Path
import re

from lcdm_g434_metal_layout import FIELDS, scalar_layout, stage, uniform_files, verify
from lcdm_g434_metal_pair import initial_particles

ARCHIVE = Path(__file__).resolve().parents[1]/"results/lcdm_g434_enclosing_z99_1746560/reader_1746923"
TEMPLATE = "afaa2458a64bcebdbeef98b53c252971568db1e6d64cb8e8f0d06677eff48089"
LEVELS = range(8,13)
DM = 1.-0.04930169880390167/0.3149999976158142
CUT = 2*DM/8**12


NO_TABLE = "unused_adiabatic_yields.dat"


def decks():
    raw = (ARCHIVE/"effective.nml").read_bytes()
    if hashlib.sha256(raw).hexdigest()!=TEMPLATE:
        raise ValueError("Unexpected Group 434 reference")
    # Replace the obsolete parent comment, keep the archived no-dump schedule.
    base = "! Group 434, z=99, L8-12 GRAFIC, L13 startup only.\n"+raw.decode().split("\n",2)[2]
    base = base.replace("levelmax=12","levelmax=13").replace("metal=.false.","metal=.true.")
    # Job 1751229 reached OPEN(34) with an unset filename. The primordial
    # H/He fields are supplied by GRAFIC, with no stellar or sink sources.
    if base.count("&PHYSICS_PARAMS\n")!=1 or "yieldtablefilename" in base.lower():
        raise ValueError("Unexpected physics block")
    base = base.replace("&PHYSICS_PARAMS\n",f"&PHYSICS_PARAMS\n  yieldtablefilename='{NO_TABLE}'\n")
    layout = scalar_layout(base,primordial=True)
    if layout["mask_slot"]!=18 or not DM/8**12 < CUT < DM/8**11:
        raise ValueError("Unsafe mask or particle mass cut")
    old = "  ivar_refine=0\n  ic_refmap_fixed=.true.\n  m_refine=100*-1."
    new = ("  ivar_refine=18\n  var_cut_refine=0.5d0\n  ic_refmap_fixed=.false.\n"
           "  m_refine=100*8.0d0\n  mass_cut_refine="+format(CUT,".17e").replace("e","d"))
    if base.count(old)!=1:
        raise ValueError("Unexpected refinement block")
    return {"fixed":base, "adaptive":base.replace(old,new)}


def prepare(root, source, *, adaptive_only=False):
    """Create both views in new directories only after checking the original input hashes."""
    raw = (ARCHIVE/"selected_inputs.sha256").read_bytes()
    if any((root/m).exists() for m in decks()):
        raise FileExistsError("Startup directory already present")
    for line in raw.decode().splitlines():
        digest, name = line.split()
        h = hashlib.sha256()
        with (source/name).open("rb") as f:
            for block in iter(lambda:f.read(1<<20),b""):
                h.update(block)
        if h.hexdigest()!=digest:
            raise ValueError("Changed Group 434 input "+name)
    for mode, body in decks().items():
        if adaptive_only and mode!="adaptive":
            continue
        folder = root/mode
        folder.mkdir()
        (folder/"selected_inputs.sha256").write_bytes(raw)
        (folder/"effective.nml").write_text(body)
        stage(folder,source,primordial=True)
        check_stage(folder,mode,source)


def check_stage(root, mode, source):
    """Require the same verified primordial IC view for both cases."""
    if (root/NO_TABLE).exists() or (root/NO_TABLE).is_symlink():
        raise ValueError("Unexpected legacy yield table")
    if (root/"effective.nml").read_text()!=decks()[mode]:
        raise ValueError("Unexpected startup deck")
    # Check the passive files independently of the fixed-only layout validator.
    for level in LEVELS:
        folder = root/f"ic{level}"
        if {p.name for p in folder.glob("ic_pvar_*")}!={"ic_pvar_00002","ic_pvar_00003","ic_pvar_00013"}:
            raise ValueError("Unexpected passive file set")
        for field in FIELDS:
            target = "pvar_00013" if field=="pvar_00001" else field
            if not (folder/("ic_"+target)).samefile(source/f"ics/level_{level:03d}"/("ic_"+field)):
                raise ValueError("Changed input link")
        mask = (folder/"ic_refmap").resolve(strict=True).with_name("ic_pvar_00001")
        if not (folder/"ic_pvar_00013").samefile(mask):
            raise ValueError("Wrong mask in slot 18")
        uniform_files(folder,{2:.76,3:.24},check=True)


def census(log):
    """Only interpret the initial grid before time integration."""
    if log.count("Initial mesh structure")!=1 or log.count("Starting time integration")!=1:
        raise ValueError("Missing or duplicated mesh section")
    before, mesh = log.split("Initial mesh structure")
    mesh = mesh.split("Starting time integration")[0]
    rows = [(int(l),int(n)) for l,n in re.findall(
        r"^\s*Level\s+(\d+) has\s+(\d+) grids",mesh,re.M) if int(l)>=8]
    if [l for l,n in rows]!=list(LEVELS) or min(n for l,n in rows)<=0:
        raise ValueError("Expected exactly L8 through L12 at particle seeding")
    grid = dict(rows)
    counts = {l:8*grid[l]-grid.get(l+1,0) for l in LEVELS}
    expected = {r["level"]:r["leaves"] for r in json.loads(
        (ARCHIVE/"reader_density_check.json").read_text())["levels"]}
    if counts!=expected or sum(n*8**(12-l) for l,n in counts.items())!=8**12:
        raise ValueError("Initial mass classes differ from the z99 reference")
    ranks = initial_particles(before,sum(counts.values()))
    return dict(particles_by_rank=ranks, particles_by_ic_level=counts,
                total_particles=sum(counts.values()), expected_cdm_mass_code=DM,
                expected_particle_mass_code={l:DM/8**l for l in LEVELS})


def compare_start(fixed,adaptive):
    for mode,log in (("fixed",fixed),("adaptive",adaptive)):
        verify(log,primordial=True)
        if log.count("IC refinement map fixed:") != int(mode=="fixed"):
            raise ValueError("Unexpected refinement mode")
        if "Some grid are outside initial conditions" in log or "RAR_BIRTH_MASK" in log:
            raise ValueError("IC overrun or unexpected birth selection")
    density = "[RAR_AMR_MAP] source=density "
    if density in fixed or density not in adaptive.partition("Starting time integration")[2]:
        raise ValueError("Missing or unexpected adaptive density map")
    return {"fixed":census(fixed),"adaptive":census(adaptive)}
