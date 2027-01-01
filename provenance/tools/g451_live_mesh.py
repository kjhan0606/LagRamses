"""Read mesh and particle counts at a common expansion factor within each G451 log."""
import math
import re

from zoom_checkpoint_outlook import CLOCK

MESH = re.compile(rb"Mesh structure\s*\n((?:[ \t]*Level[^\n]*\n)+)[ \t]*Main step=\s*(\d+)[^\n]*\n")
LEVEL = re.compile(rb"Level\s+(\d+) has\s+(\d+) grids")
MERGED = re.compile(rb"RAR_MERGED_AGN_INVENTORY_V1 before_agn\s+(\d+)")
BASE = 8
MAXIMUM = 20


def counts(data, model, step, a):
    """LCDM inventories precede AGN. QUMOND counts follow the previous birth call."""
    if model == "l":
        tag, nvar, label = b"before_agn", 18, step
        if MERGED.findall(data) != [str(step).encode()]:
            raise ValueError("Missing merged LCDM list at the mesh epoch")
    elif model == "q":
        tag, nvar, label = b"after_native_birth", 19, step-1
    else:
        raise ValueError("Unexpected gravity model")
    key = b"RAR_GLOBAL_INVENTORY_V1" + tag
    if data.count(key) != 1:
        raise ValueError("Missing or repeated G451 particle census")
    fields = data.partition(key)[2].split(None, nvar+15)[:nvar+15]
    if (len(fields) != nvar+15 or int(fields[0]) != label or int(fields[2]) != nvar
            or not math.isclose(float(fields[1]), a, rel_tol=1.e-12)):
        raise ValueError("Particle census and mesh steps disagree")
    totals = [float(fields[nvar+2+i]) for i in (1, 2, 4, 9, 10, 12)]
    if not all(v.is_integer() and v >= 0 for v in totals):
        raise ValueError("Invalid G451 census count")
    leaves, dm, stars, duplicate, invalid, sinks = map(int, totals)
    if invalid or duplicate or (model == "q" and dm):
        raise ValueError("Unreliable G451 particle list")
    return dict(leaves=leaves, dm=dm, stars=stars, sinks=sinks)


def mesh_history(log, model, rows):
    """Join completed expansion clocks to the next Main step, leaving a partial tail out."""
    if not rows:
        return []
    clocks = list(CLOCK.finditer(log))
    if len(clocks) != len(rows) or len(set(r["step"] for r in rows)) != len(rows):
        raise ValueError("Expected one clock per completed update")
    output = []
    for i, (clock, row) in enumerate(zip(clocks, rows, strict=True)):
        end = clocks[i+1].start() if i+1 < len(clocks) else len(log)
        block = log[clock.end():end]
        prints = MESH.findall(block)
        if not prints and i+1 == len(clocks) and not re.search(rb"Main step=[^\n]*\n", block):
            break
        if len(prints) != 1 or int(prints[0][1]) != row["step"]:
            raise ValueError("Mesh and completed update disagree")
        levels = [(int(l), int(n)) for l, n in LEVEL.findall(prints[0][0])]
        grids = dict(levels)
        finest = max(grids, default=0)
        if (not BASE <= finest <= MAXIMUM or [l for l, _ in levels] != list(range(1, finest+1))
                or any(grids[l] != 8**(l-1) for l in range(1, BASE+1)) or any(n <= 0 for _, n in levels)):
            raise ValueError("Incomplete G451 refinement hierarchy")
        # Each oct on the next finer level replaces one leaf here.
        leaves = {l: 8*grids[l]-grids.get(l+1, 0) for l in range(BASE, finest+1)}
        if any(n < 0 for n in leaves.values()):
            raise ValueError("Too many refined children")
        previous = clocks[i-1].end() if i else 0
        source = block if model == "l" else log[previous:clock.start()]
        population = counts(source, model, row["step"], row["a"])
        if population["leaves"] != sum(leaves.values()):
            raise ValueError("Mesh and inventory leaf totals disagree")
        output.append(dict(step=row["step"], a=row["a"], z=1/row["a"]-1,
                           finest_level=finest, finest_leaves=leaves[finest],
                           birth_level_leaves=leaves.get(MAXIMUM, 0), **population))
    return output


def summarize(log, model, rows):
    history = mesh_history(log, model, rows)
    if not history:
        return dict(status="awaiting_mesh")
    first_levels = {}
    for row in history:
        first_levels.setdefault(str(row["finest_level"]), row["step"])
    return dict(status="measured", first_step_at_finest_level_in_sample=first_levels, sampled_steps=len(history), first_step=history[0]["step"],
                latest=history[-1], maximum_level=max(r["finest_level"] for r in history),
                first_in_sample={k: next((r["step"] for r in history if r[k] > 0), None)
                                 for k in ("birth_level_leaves", "stars", "sinks")},
                scope=("Whole box at printed mesh epochs in the sampled log. Level 20 is necessary "
                       "for stellar births here. It does not establish dense tagged gas or a galaxy."))
