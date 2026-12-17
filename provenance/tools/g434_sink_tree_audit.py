"""Compare per-rank particle-tree audit records from a small MPI fixture."""
from collections import Counter, defaultdict
from pathlib import Path
import json
import math
import re
import struct
import sys

root=Path(sys.argv[1])
allcases={}
after_records={}
comparisons={}
for case in ('r1_old','r1_new','r8_old','r8_new'):
    expected_ranks=int(case[1:case.index('_')])
    files=sorted((root/case).glob('sink_tree_audit_rank*.txt'))
    if len(files)!=expected_ranks:
        raise ValueError(f'{case}: expected {expected_ranks} per-rank files, got {len(files)}')
    records=defaultdict(list)
    summaries=defaultdict(dict)
    misplaced=Counter()
    deck=(root/case/'effective.nml').read_text()
    matches=re.findall(r"(?im)^\s*levelmin\s*=\s*(\d+)\s*$",deck)
    if len(matches)!=1: raise ValueError(f"{case}: missing unique levelmin")
    levelmin=int(matches[0])
    for path in files:
        rank_from_name=int(path.stem[-8:])
        for line in path.read_text().splitlines():
            fields=line.split()
            if not fields: continue
            if fields[0]=='P':
                if len(fields)!=22: raise ValueError(f'{path}: malformed particle record')
                seq=int(fields[1]); stage=fields[2]
                lev,owner,slot,ident,kind=map(int,fields[3:8])
                bits=tuple(map(int,fields[8:22]))
                records[seq,stage].append((ident,kind,*bits))
                if stage=='after' and (lev<levelmin or owner!=rank_from_name):
                    misplaced[seq]+=1
            elif fields[0]=='S':
                if len(fields)!=12: raise ValueError(f'{path}: malformed summary')
                seq=int(fields[1]);stage=fields[2]
                rank,capacity,nfree,listed,free_seen,errors,dupgrid,duppart,free_errors=map(int,fields[3:])
                if rank in summaries[seq,stage]: raise ValueError('Repeated rank summary')
                if errors or dupgrid or duppart or free_errors:
                    raise ValueError(f'{case} {seq} {stage} rank {rank}: list errors {errors,dupgrid,duppart,free_errors}')
                if free_seen!=nfree or listed+nfree!=capacity:
                    raise ValueError(f'{case} {seq} {stage} rank {rank}: free/reachable mismatch')
                summaries[seq,stage][rank]=listed
            else:
                raise ValueError(f'{path}: unknown record')
    seqs=sorted({seq for seq,stage in summaries})
    if not seqs: raise ValueError(f'{case}: no rebuild records')
    cases=[]
    for seq in seqs:
        for stage in ('before','after'):
            if set(summaries[seq,stage])!=set(range(1,expected_ranks+1)):
                raise ValueError(f'{case} {seq} {stage}: incomplete ranks')
            if len(records[seq,stage])!=sum(summaries[seq,stage].values()):
                raise ValueError(f'{case} {seq} {stage}: particle record count mismatch')
        if misplaced[seq]: raise ValueError(f"{case} {seq}: {misplaced[seq]} particles below levelmin or in reception")
        before=Counter(records[seq,'before']);after=Counter(records[seq,'after'])
        after_records[case,seq]=after
        if before!=after:
            raise ValueError(f'{case} {seq}: lost={sum((before-after).values())}, added={sum((after-before).values())}')
        counts=Counter(record[1] for record in records[seq,'after'])
        for kind in (0,1):
            ids=[record[0] for record in records[seq,'after'] if record[1]==kind]
            if len(ids)!=len(set(ids)): raise ValueError(f'{case} {seq}: duplicate type-{kind} IDs')
        cases.append({'sequence':seq,'particles_by_type':dict(sorted(counts.items())),'exact_before_after':True,'below_levelmin_or_reception':misplaced[seq]})
    allcases[case]=cases
for nr in (1,8):
    for seq in sorted({s for case,s in after_records if case==f'r{nr}_old'}):
        old=after_records[f'r{nr}_old',seq];new=after_records[f'r{nr}_new',seq]
        def particles(counter):
            return {(rec[1],rec[0]):tuple(struct.unpack('=d',struct.pack('=q',b))[0] for b in rec[2:9])
                    for rec,count in counter.items() if rec[1] in (0,1) and count==1}
        a,b=particles(old),particles(new)
        if not a or any(not all(map(math.isfinite,v)) for v in (*a.values(),*b.values())):
            raise ValueError(f'r{nr} sequence {seq}: empty or non-finite DM/star values')
        if set(a)!=set(b): raise ValueError(f'r{nr} sequence {seq}: DM/star IDs differ across modes')
        diffs=[max((abs(a[k][i]-b[k][i]) for k in a),default=0.) for i in range(7)]
        comparisons[f'r{nr}_sequence{seq}']={'dm_star_count':len(a),'max_abs_position_code':max(diffs[:3]),
                                            'max_abs_velocity_code':max(diffs[3:6]),'max_abs_mass_code':diffs[6],
                                            'exact_multiset_match_all_types':old==new}
print(json.dumps({'cases':allcases,'old_new_comparisons':comparisons,'limitations':['Exact equality across each rebuild is within a run; later full-step old/new values need not be bitwise equal.', 'The fixture has one loaded sink; no fresh seeding, merging, periodic-boundary case or restart.']},indent=2))
