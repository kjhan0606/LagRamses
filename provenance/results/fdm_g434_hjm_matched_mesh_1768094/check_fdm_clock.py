"""Audit recursive FDM and gas driver intervals from rank-one RAR_FDM_CLOCK logs."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path


def audit(lines, levelmin, steps, start=0):
    if levelmin < 1 or steps < 1 or start < 0:
        raise ValueError("Invalid expected run extent")
    stack = []
    levels = defaultdict(list)
    previous = None
    completed = 0
    mismatches = []
    for line in lines:
        if "RAR_FDM_CLOCK_V1" not in line:
            continue
        fields = line.split("RAR_FDM_CLOCK_V1",1)[1].split()
        if len(fields)!=10:
            raise ValueError("Incomplete clock record")
        step,level,cycle,count,hjm = map(int,fields[:5])
        begin,end,used,cfl,gas = map(float,fields[5:])
        if (step!=start+completed or level<levelmin or cycle not in (1,2)
                or count not in (0,1,2) or hjm not in (0,1)
                or not all(map(math.isfinite,(begin,end,used,cfl,gas)))
                or end<=begin or min(cfl,gas)<=0 or used<0):
            raise ValueError("Invalid clock record or step order")
        children = stack[-count:] if count else []
        if count:
            del stack[-count:]
            if (len(children)!=count or any(child[:2]!=(level+1,j) for j,child in enumerate(children,1))
                    or children[0][2]!=begin or children[-1][3]!=end
                    or (count==2 and children[0][3]!=children[1][2])
                    or not math.isclose(math.fsum(child[4] for child in children),gas,rel_tol=1.e-13)):
                raise ValueError("Child intervals do not tile the parent")
        elif begin+gas!=end:
            raise ValueError("Finest active level did not advance by the hydro interval")
        if level==levelmin:
            if cycle!=1 or stack or (previous is not None and begin!=previous):
                raise ValueError("Broken coarse sequence or orphaned children")
            previous = end
            completed += 1
        else:
            stack.append((level,cycle,begin,end,gas))
        if levels[level] and hjm!=levels[level][0][0]:
            raise ValueError("Changed FDM representation")
        levels[level].append((hjm,used,cfl,gas))
        if not math.isclose(used,gas,rel_tol=1.e-13):
            mismatches.append(dict(step=step,level=level,cycle=cycle,begin=begin,
                                   fdm_dt=used,selected_dt=cfl,gas_dt=gas))
    if completed!=steps or stack:
        raise ValueError("Missing or extra coarse steps or unfinished subtree")
    summary = {}
    for level,rows in sorted(levels.items()):
        summary[level] = dict(representation="hjm" if rows[0][0] else "wave",calls=len(rows),
                              fdm_elapsed=math.fsum(x[1] for x in rows),
                              gas_elapsed=math.fsum(x[3] for x in rows),
                              zero_fdm_calls=sum(x[1]==0 for x in rows),
                              changed_after_selection=sum(x[2]!=x[3] for x in rows),
                              maximum_fractional_difference=max(abs(x[1]-x[3])/x[3] for x in rows))
    return dict(completed_coarse_steps=completed,levels=summary,matched=not mismatches,
                mismatch_count=len(mismatches),first_mismatch=mismatches[0] if mismatches else None)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("log",type=Path)
    cli.add_argument("--levelmin",type=int,required=True)
    cli.add_argument("--steps",type=int,required=True)
    cli.add_argument("--start",type=int,default=0)
    args = cli.parse_args()
    with args.log.open() as stream:
        result = audit(stream,args.levelmin,args.steps,args.start)
    print(json.dumps(result,indent=2,allow_nan=False))
    if not result["matched"]:
        raise SystemExit(1)
