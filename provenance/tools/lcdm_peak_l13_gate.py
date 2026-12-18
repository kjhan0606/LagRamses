"""Prepare and audit the first step of the peak-centred LCDM control."""
import json
import math
from pathlib import Path
import re
import sys

from lcdm_g434_metal_layout import stage, uniform_files
from lcdm_g434_metal_pair import initial_particles

LEVELS = range(8, 14)
FB = 0.04930169880390167 / 0.3149999976158142


def prepare(source):
    root = Path.cwd()
    rows = (source/"artifacts.sha256").read_text().splitlines()
    selected = [row.replace("  zoom/", "  ") for row in rows if "  zoom/ics/level_" in row]
    Path("selected_inputs.sha256").write_text("\n".join(selected)+"\n")
    stage(root, source/"zoom", primordial=True, levels=LEVELS)
    for level in LEVELS:
        folder = root/f"ic{level}"
        uniform_files(folder, {1: 0.})
        uniform_files(folder, {1: 0., 2: .76, 3: .24}, check=True)
    deck = Path("donor.nml").read_text()
    mass_cut = format(2*(1-FB)/8**13, ".17e").replace("e", "d")
    changes = {
        "! Group 434, z=99, L8-12 GRAFIC, L13 startup only.": "! Peak control, z=99 L8-13 ICs, L14 allowed.",
        "  initfile(5)='ic12'": "  initfile(5)='ic12'\n  initfile(6)='ic13'",
        "  levelmax=13": "  levelmax=14",
        "  rar_birth_level=12": "  rar_birth_level=13",
        "  mass_cut_refine=2.45486930152162461d-11": "  mass_cut_refine="+mass_cut,
    }
    for old, new in changes.items():
        if deck.count(old+"\n") != 1:
            raise ValueError("Unexpected reference deck: "+old)
        deck = deck.replace(old+"\n", new+"\n")
    Path("effective.nml").write_text(deck)


def audit():
    log = Path("run.log").read_text()
    before, rest = log.split("Initial mesh structure")
    mesh = rest.split("Starting time integration")[0]
    grids = {int(l):int(n) for l,n in re.findall(r"Level\s+(\d+) has\s+(\d+) grids",mesh) if int(l)>=8}
    if grids.get(14)==0:
        del grids[14]
    if set(grids)!=set(LEVELS) or grids[8]!=128**3:
        raise ValueError(f"Unexpected seeding hierarchy {grids}")
    particles = {l:8*grids[l]-grids.get(l+1,0) for l in LEVELS}
    marked = json.loads(Path("matched.json").read_text())["13"]["marked_cells"]
    if min(particles.values())<=0 or particles[13]!=marked or sum(n*8**(13-l) for l,n in particles.items())!=8**13:
        raise ValueError("Unexpected initial mass classes")
    total = sum(particles.values())
    ranks = initial_particles(before,total)
    if log.count("IC/namelist omega_b consistent:")<6 or log.count("ic_pvar_00013")<6:
        raise ValueError("Missing IC levels or mask")
    blocks = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+",log)
    phases = ["before_agn","after_agn","before_stellar_transport","after_stellar_transport",
              "before_cooling","after_cooling","before_agn","after_agn"]
    if blocks[1::2] != phases:
        raise ValueError("Unexpected source sequence")
    for i, chunk in enumerate(blocks[2::2]):
        r = [float(x) for x in chunk.split()[:33]]
        if len(r)!=33 or not all(map(math.isfinite,r)) or r[0]!=int(i>=6) or r[2]!=18:
            raise ValueError("Invalid source record")
        if r[22]!=total or any(r[24:29]+r[30:]) or not math.isclose(r[23],1-FB,rel_tol=1e-8):
            raise ValueError("Invalid CDM mass or particle inventory")
        if not math.isclose(r[3],FB,rel_tol=1e-5) or r[7]<=0 or r[8]!=0 or not 0<r[20]<r[3]:
            raise ValueError("Unexpected gas mass, energy, metallicity or tag")
        if not all(math.isclose(x/r[3],y,rel_tol=1e-5) for x,y in zip(r[9:11],(.76,.24))):
            raise ValueError("Primordial fractions changed")
    report = dict(particles_by_initial_level=particles,particles_by_rank=ranks,total_cdm=total,
                  gas_mass=r[3],cdm_mass=r[23],final_a=r[1],tag_mass=r[20],
                  level14_grid_reports=list(map(int,re.findall(r"Level\s+14 has\s+(\d+) grids",log))))
    Path("summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(total)


if __name__ == "__main__":
    if sys.argv[1]=="prepare":
        prepare(Path(sys.argv[2]))
    else:
        audit()
