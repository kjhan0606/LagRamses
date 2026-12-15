"""Compare the adiabatic birth-capable binary with the z99 Group 434 reader."""
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys

from lcdm_g434_metal_pair import initial_particles


def rank_one_history(log):
    """Associate existing-child counts with the following fine clock on rank one."""
    maps = {}
    clocks = []
    visited = []
    for line in log.splitlines():
        if "source=ic_refmap_preserved" in line:
            match = re.fullmatch(r"\s*\[RAR_AMR_MAP\] source=ic_refmap_preserved level=(\d+) "
                                 r"step=(\d+) active=(\d+) flagged=(\d+)\s*",line)
            if not match:
                raise ValueError("Malformed rank-one support")
            level,step,active,children = map(int,match.groups())
            if (level not in range(8,13) or step!=len(clocks)//8 or active%8 or children>active
                    or (level==12 and children) or (visited and level<=visited[-1])):
                raise ValueError("Invalid rank-one refinement visit")
            maps[level] = (active,children)
            visited.append(level)
        elif line.lstrip().startswith("Fine step="):
            fine = int(line.split("=")[1].split()[0])
            first = 8 if fine in (0,8) else 10 if fine==4 else 11 if fine%2==0 else 12
            if fine!=len(clocks) or visited!=list(range(first,13)):
                raise ValueError("Unexpected refinement subcycle")
            # Only compare levels revisited together. Coarser counts can be stale.
            # Cross-rank child grids can invalidate local equality. Preserve
            # the discrepancy without imposing a global identity on one rank.
            differences = {str(l):maps[l+1][0]-8*maps[l][1] for l in visited[:-1]}
            active = maps[12][0]
            delta = active-clocks[-1]["active_l12"] if clocks else None
            clocks.append(dict(fine_step=fine,visited_levels=visited,active_l12=active,
                               active_change_l12=delta,child_cell_discrepancy=differences,
                               existing_children={str(l):maps[l][1] for l in visited[:-1]}))
            visited = []
    if len(clocks)!=9 or visited:
        raise ValueError("Incomplete rank-one mesh history")
    return clocks


def trace(log, leaves):
    fields = re.findall(r"Reading file (ic\d+/ic_(?:vel[bc]|posc)[xyz])\s*$", log, re.M)
    expected = [f"ic{level}/ic_velb{axis}" for top in range(8,13)
                for level in range(top,7,-1) for axis in "xyz"]
    expected += [f"ic{level}/ic_{field}{axis}" for level in range(8,13)
                 for field in ("posc","velc") for axis in "xyz"]
    if fields != expected:
        raise ValueError("Unexpected gas velocity or CDM displacement/velocity reads")
    grids = [(int(level),int(count)) for level,count in
             re.findall(r"Level\s+(\d+) has\s+(\d+) grids",log) if int(level)>=8]
    if [level for level,_ in grids] != list(range(8,13))*2:
        raise ValueError("Expected initial and first-step AMR counts")
    time = re.findall(r"Fine step=\s*(\d+) t=\s*(\S+) dt=\s*(\S+) a=\s*(\S+)",log)
    main = re.findall(r"Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+) eint=\s*(\S+)",log)
    if [int(t[0]) for t in time]!=list(range(9)) or len(main)!=1 or main[0][0]!="1":
        raise ValueError("Expected one coarse step and nine clock records")
    if any(k in log for k in ("RAR_BIRTH_MASK", "RAR_COOLING_LEVEL", "Some grid are outside initial conditions")):
        raise ValueError("Unexpected source selection, thermal activity or IC overrun")
    def entries(prefix):
        return [" ".join(line.split()) for line in log.splitlines() if line.lstrip().startswith(prefix)]
    density = entries("[RAR_IC_DENSITY]")
    details = entries("[RAR_IC_DENSITY_DETAIL]")
    maps = entries("[RAR_AMR_MAP]")
    if len(density)!=15 or len(details)!=15 or not maps:
        raise ValueError("Missing density passes or AMR history")
    return dict(initial_grids=grids[:5], final_grids=grids[5:],
                density_passes=density, density_details=details, refinement_history=maps,
                particles_by_rank=initial_particles(log,leaves),
                fine_step_t_dt_a=time, coarse_step_mcons_econs_epot_ekin_eint=main[0],
                gas_velocity_reads=45, cdm_field_reads=30)


def refinement_bounds(initial_grids, final_grids, initial_leaves):
    """Count minimum newly covered volume and missing particle centres at each resolution."""
    levels = list(range(8,13))
    def census(rows):
        if [l for l,n in rows]!=levels or any(type(n)!=int or n<=0 for l,n in rows):
            raise ValueError("Missing or invalid grid counts")
        grids = dict(rows)
        leaves = {l:8*grids[l]-grids.get(l+1,0) for l in levels}
        if min(leaves.values())<0 or sum(n*8**(12-l) for l,n in leaves.items())!=8**12:
            raise ValueError("Invalid octree volume")
        return leaves

    before,after = census(initial_grids),census(final_grids)
    if before!=initial_leaves:
        raise ValueError("Initial grid and particle seeding counts differ")
    results = []
    for level in levels:
        # Aggregate all finer leaves in units of a level-12 cell volume.
        old,new = [sum(n*8**(12-l) for l,n in rows.items() if l>=level) for rows in (before,after)]
        leaves = sum(n for l,n in after.items() if l>=level)
        particles = sum(n for l,n in before.items() if l>=level)
        results.append(dict(minimum_level=level,initial_particles=particles,final_leaves=leaves,
                            initial_volume_l12=old,final_volume_l12=new,
                            minimum_new_volume_l12=max(0,new-old),
                            minimum_new_volume_fraction=max(0,new-old)/new,
                            minimum_leaves_without_matching_centre=max(0,leaves-particles)))
    return results


def compare(root):
    reference = gzip.decompress((root/"reference_1746923.log.gz").read_bytes())
    if hashlib.sha256(reference).hexdigest()!="34e135b8d38d04886335e7ba52d4a96fc28e3c274877cef4e9576aec49a477f3":
        raise ValueError("Unexpected reference log")
    prior = json.loads((root/"reference_density.json").read_text())
    now = json.loads((root/"reader_density_check.json").read_text())
    def leaves(report):
        return sum(row["leaves"] for row in report["levels"])
    control_log = reference.decode()
    run_log = (root/"run.log").read_text()
    before = trace(control_log,leaves(prior))
    after = trace(run_log,leaves(now))
    changed = [name for name in before if before[name]!=after[name]]
    if prior["levels"]!=now["levels"]:
        changed.append("density_and_leaves")
    bounds = refinement_bounds(after["initial_grids"],after["final_grids"],
                               {r["level"]:r["leaves"] for r in now["levels"]})
    return dict(reference_job=1746923,reference=before,current=after,changed=changed,
                rank_one_support=dict(reference=rank_one_history(control_log),current=rank_one_history(run_log)),
                refinement_bounds=bounds,
                matches_printed_diagnostics=not changed,
                scope="Aggregate diagnostics at log precision. No pointwise phase-space comparison.")


def fixed_control(result):
    """Require matched input passes and report the response without assuming stability."""
    before, after = result["reference"], result["current"]
    allowed = {"final_grids", "refinement_history", "fine_step_t_dt_a",
               "coarse_step_mcons_econs_epot_ekin_eint"}
    if set(result["changed"]) - allowed:
        raise ValueError("Initial conditions changed in the fixed-map control")
    def split(trace):
        maps = trace["refinement_history"]
        key = "source=ic_refmap_preserved "
        first = next((i for i, row in enumerate(maps) if key in row), len(maps))
        visits = []
        for row in maps[first:]:
            match = re.fullmatch(r"\[RAR_AMR_MAP\] source=ic_refmap_preserved level=(\d+) step=(\d+) "
                                 r"active=(\d+) flagged=(\d+)", row)
            if not match:
                raise ValueError("Unexpected support record")
            level, step, active, flagged = map(int, match.groups())
            visits.append((level, step))
        return maps[:first], visits
    if split(before) != split(after):
        raise ValueError("IC flags or refinement traversal changed")
    for row in after["fine_step_t_dt_a"] + [after["coarse_step_mcons_econs_epot_ekin_eint"]]:
        if not all(math.isfinite(float(x)) for x in row):
            raise ValueError("Nonfinite clock or conservation diagnostic")
    result["counts_unchanged"] = after["initial_grids"] == after["final_grids"]
    result["l12_leaf_change_vs_baseline_end"] = 8*(after["final_grids"][-1][1]-before["final_grids"][-1][1])
    local = result["rank_one_support"]
    result["rank_one_first_visit_matches"] = local["reference"][0]==local["current"][0]
    result["rank_one_child_counts_close"] = all(
        not any(row["child_cell_discrepancy"].values()) for row in local["current"])
    result["rank_one_changed_steps"] = [row["fine_step"] for row in local["current"][1:]
                                         if row["active_change_l12"]]
    result["rank_one_l12_difference_vs_reference"] = [
        a["active_l12"]-b["active_l12"] for a,b in zip(local["current"],local["reference"])]
    result["scope"] += " Rank-one active counts can reflect ownership changes. Equal endpoint counts cannot establish identical cell locations."
    return result


if __name__=="__main__":
    result=compare(Path(sys.argv[1]))
    fixed = sys.argv[2:] == ["--fixed"]
    if fixed:
        fixed_control(result)
    print(json.dumps(result,indent=2,allow_nan=False))
    if not fixed and result["changed"]:
        raise SystemExit("Investigate changes relative to 1746923 before enabling sources")
