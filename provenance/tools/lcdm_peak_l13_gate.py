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


def buffered_grids():
    """Replay flag_fine for this isolated, binary ivar_refine mask with nexpand=1."""
    import numpy as np
    from scipy.ndimage import convolve, generate_binary_structure
    from lcdm_g434_trace_density import grid

    stencil = generate_binary_structure(3, 1).astype("u1")
    stencil[1, 1, 1] = 0

    def smooth(flags):
        # smooth_fine uses three simultaneous face counts, not a box filter.
        for threshold in (1, 2, 2):
            flags |= convolve(flags, stencil, output="u1", mode="constant") >= threshold
        return flags

    marked = json.loads(Path("matched.json").read_text())
    box = marked.get("box_mpc_h", 25.)
    if box not in (25., 100.):
        raise ValueError("Unexpected registered box")
    last = marked.get("finest_ic",13)
    if last not in (11,13,14) or (last==11 and box!=100.) or {int(k) for k in marked if k.isdigit()} != set(range(8,last+1)):
        raise ValueError("Unexpected mask hierarchy")
    expected = {8: 128**3}
    child = None
    for level in range(last-1, 7, -1):
        folder = Path(f"ic{level}")
        mask, origin = grid(folder/"ic_pvar_00013", 99, level, box_mpc_h=box)
        ref, offset = grid(folder/"ic_refmap", 99, level, box_mpc_h=box)
        if not np.array_equal(mask, ref) or not np.array_equal(origin, offset):
            raise ValueError(f"Refinement tag mismatch at L{level}")
        if not np.all((mask == 0) | (mask == 1)) or np.count_nonzero(mask) != marked[str(level)]["marked_cells"]:
            raise ValueError(f"Invalid raw mask at L{level}")
        flags = np.zeros_like(mask, dtype=bool)
        if child is not None:
            parent = (np.argwhere(child) + previous[::-1]) // 2 - origin[::-1]
            if np.any(parent < 0) or np.any(parent >= flags.shape):
                raise ValueError("Parent outside IC rectangle")
            flags[tuple(parent.T)] = True
        # test_flag and first buffer enforce nesting before the user criterion.
        combined = smooth(flags) | (mask > 0.5)
        child = smooth(combined)
        if any(np.take(child, [0, -1], axis=i).any() for i in range(3)):
            raise ValueError("Buffer reaches rectangle boundary")
        expected[level+1] = int(child.sum())
        previous = origin
    if marked.get("truncated_from")==14 and last==13:
        # The original L13 mask may occupy only part of the L12 region.
        # Require each marked L13 cell to have a marked parent and the
        # L14 source to contain exactly eight children per marked L13 cell.
        tag,off=grid(Path("ic13/ic_pvar_00013"),99,13,box_mpc_h=box)
        fine,f0=grid(Path("ic13/ic_refmap"),99,13,box_mpc_h=box)
        coarse,c0=grid(Path("ic12/ic_refmap"),99,12,box_mpc_h=box)
        if not np.array_equal(tag,fine) or not np.array_equal(f0,off):
            raise ValueError("Truncated mask mismatch")
        pos=np.argwhere(fine==1)
        parent=(pos+f0[::-1])//2-c0[::-1]
        if (not np.all((fine==0)|(fine==1)) or len(pos)!=marked["13"]["marked_cells"]
                or len(pos)*8!=marked["l14_children"] or (parent<0).any()
                or (parent>=coarse.shape).any() or not coarse[tuple(parent.T)].all()):
            raise ValueError("Truncated initial mask is not nested")
    elif marked[str(last)]["marked_cells"] != 8*marked[str(last-1)]["marked_cells"]:
        raise ValueError("Inconsistent raw finest mask")
    return expected


def audit():
    log = Path("run.log").read_text()
    before, rest = log.split("Initial mesh structure")
    mesh = rest.split("Starting time integration")[0]
    grids = {int(l):int(n) for l,n in re.findall(r"Level\s+(\d+) has\s+(\d+) grids",mesh) if int(l)>=8}
    expected = buffered_grids()
    last = max(expected)
    if grids.get(last+1)==0:
        del grids[last+1]
    if sys.argv[1:]==["audit-deep"]:
        if any(level>22 or count!=0 for level,count in grids.items() if level>last):
            raise ValueError("Unexpected occupied level above the initial hierarchy")
        grids={level:count for level,count in grids.items() if level<=last}
    if grids != expected:
        raise ValueError(f"Unexpected seeding hierarchy {grids}")
    particles = {l:8*grids[l]-grids.get(l+1,0) for l in sorted(expected)}
    marked = json.loads(Path("matched.json").read_text())[str(last)]["marked_cells"]
    if min(particles.values())<=0 or particles[last]<marked or sum(n*8**(last-l) for l,n in particles.items())!=8**last:
        raise ValueError("Unexpected initial mass classes")
    total = sum(particles.values())
    ranks = initial_particles(before,total)
    if log.count("IC/namelist omega_b consistent:")<len(expected) or log.count("ic_pvar_00013")<len(expected):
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
    report = {f"raw_l{last}":marked, f"buffered_l{last}_extra":particles[last]-marked}
    report.update(initial_grids=grids,
                  particles_by_initial_level=particles,particles_by_rank=ranks,total_cdm=total,
                  gas_mass=r[3],cdm_mass=r[23],final_a=r[1],tag_mass=r[20])
    report[f"level{last+1}_grid_reports"] = list(map(int,re.findall(rf"Level\s+{last+1} has\s+(\d+) grids",log)))
    Path("summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(total)


if __name__ == "__main__":
    if sys.argv[1]=="prepare":
        prepare(Path(sys.argv[2]))
    else:
        audit()
