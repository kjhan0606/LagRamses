"""Summarise actual CIC evaluations. Counts are calls, not unique particle IDs."""
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
import sys

CHILDREN = 8994816


def summarize(log, ranks=8):
    if re.findall(r"RAR_TRACE_IDS_V1\s+(\d+)",log)!=[str(CHILDREN)]:
        raise ValueError("Missing ID census")
    groups = defaultdict(dict)
    for line in log.splitlines():
        if "RAR_TRACE_CIC_V1" not in line:
            continue
        if not re.fullmatch(r"RAR_TRACE_CIC_V1(?: +[0-9]+){8}",line.strip()):
            raise ValueError("Malformed CIC diagnostic")
        stage,serial,level,rank,total,down,traced,miss = map(int,line.split()[1:])
        group = groups[stage,serial]
        if (stage not in (1,2) or not 8<=level<=13 or rank in group or not 1<=rank<=ranks
            or not miss<=traced<=total or not miss<=down<=total or down-miss>total-traced):
            raise ValueError("Invalid CIC census")
        group[rank] = (level,total,down,traced,miss)
    output = {}
    for stage,name in ((1,"move"),(2,"sync")):
        seq = sorted(k for s,k in groups if s==stage)
        if not seq or seq!=list(range(1,len(seq)+1)):
            raise ValueError("Missing CIC invocation")
        calls = []
        levels = Counter()
        for serial in seq:
            group = groups[stage,serial]
            if len(group)!=ranks or len({row[0] for row in group.values()})!=1:
                raise ValueError("Inconsistent MPI records")
            level = group[1][0]
            total,down,traced,miss = map(sum,list(zip(*group.values()))[1:])
            if traced>CHILDREN:
                raise ValueError("Repeated trace within a level call")
            calls.append(dict(serial=serial,level=level,all_visits=total,all_fallback=down,
                              traced_visits=traced,traced_fallback=miss))
            levels[level] += traced-miss
            levels[level-1] += miss
        if not set(range(8,13)).issubset(x["level"] for x in calls) or sum(levels.values())<CHILDREN:
            raise ValueError("Missing level or incomplete trace exposure")
        output[name] = dict(calls=calls,traced_force_levels=dict(sorted(levels.items())),
                            traced_below_L12=sum(v for k,v in levels.items() if k<12),
                            all_fallback=sum(x["all_fallback"] for x in calls),
                            traced_fallback=sum(x["traced_fallback"] for x in calls))
    return output


if __name__=="__main__":
    prior = json.loads(Path(sys.argv[1]).read_text())
    actual = json.loads(Path("audit.json").read_text())
    if actual!=prior:
        raise ValueError("Instrumented startup differs from saved census, clocks or diagnostics")
    print(json.dumps(summarize(Path("run.log").read_text()),indent=2))
