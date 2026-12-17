"""Compare per-rank particle-tree audit records from a small MPI fixture."""
from collections import Counter, defaultdict
from pathlib import Path
import json
import sys

root=Path(sys.argv[1])
allcases={}
for case in ('r1_old','r1_new','r8_old','r8_new'):
    expected_ranks=int(case[1:case.index('_')])
    files=sorted((root/case).glob('sink_tree_audit_rank*.txt'))
    if len(files)!=expected_ranks:
        raise ValueError(f'{case}: expected {expected_ranks} per-rank files, got {len(files)}')
    records=defaultdict(list)
    summaries=defaultdict(dict)
    for path in files:
        for line in path.read_text().splitlines():
            fields=line.split()
            if not fields: continue
            if fields[0]=='P':
                if len(fields)!=15: raise ValueError(f'{path}: malformed particle record')
                seq=int(fields[1]); stage=fields[2]
                lev,owner,slot,ident,kind=map(int,fields[3:8])
                bits=tuple(map(int,fields[8:15]))
                records[seq,stage].append((ident,kind,*bits))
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
        before=Counter(records[seq,'before']);after=Counter(records[seq,'after'])
        if before!=after:
            raise ValueError(f'{case} {seq}: lost={sum((before-after).values())}, added={sum((after-before).values())}')
        counts=Counter(record[1] for record in records[seq,'after'])
        for kind in (0,1):
            ids=[record[0] for record in records[seq,'after'] if record[1]==kind]
            if len(ids)!=len(set(ids)): raise ValueError(f'{case} {seq}: duplicate type-{kind} IDs')
        cases.append({'sequence':seq,'particles_by_type':dict(sorted(counts.items())),'exact_before_after':True})
    allcases[case]=cases
print(json.dumps({'cases':allcases,'limitations':['No assertion yet on minimum residence level or reception ownership.', 'Exact equality is only across a rebuild within each run.', 'The fixture has one loaded sink; no fresh seeding, merging, periodic-boundary case or restart.']},indent=2))
