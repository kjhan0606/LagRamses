"""Compare bounded sink-tree summaries before and after each native rebuild."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

MODULI = (2147483647, 2147483629)


def exact_hash(values, index):
    modulus = MODULI[index]
    h = index + 1
    for number,value in enumerate(values,1):
        h = (h+value%modulus+number)%modulus
        h = (h*h+65599*h+17)%modulus
    return h


def read_files(root, ranks, exact=False):
    records = defaultdict(dict)
    for rank in range(1,ranks+1):
        path = root/f'sink_tree_audit_rank{rank:08d}.txt'
        for line in path.read_text().splitlines():
            fields = line.split()
            kind, sequence, stage = fields[:3]
            key = (int(sequence), stage)
            slot = records[key].setdefault(rank, {'exact_hash':[0,0],'exact_count':0})
            if kind=='P' and exact:
                if len(fields)!=22:
                    raise ValueError('Malformed exact particle record')
                selected = list(map(int,fields[6:8]+fields[11:22]))
                for axis,modulus in enumerate(MODULI):
                    slot['exact_hash'][axis] = (slot['exact_hash'][axis]+exact_hash(selected,axis))%modulus
                slot['exact_count'] += 1
            elif kind=='S':
                if len(fields)!=12 or int(fields[3])!=rank or 'list' in slot:
                    raise ValueError('Malformed or duplicate linked-list record')
                slot['list'] = list(map(int,fields[4:]))
            elif kind=='A' and not exact:
                if len(fields) not in (21,23,24) or int(fields[3])!=rank or 'summary' in slot:
                    raise ValueError('Malformed or duplicate aggregate record')
                slot['summary'] = list(map(int,fields[4:-7]))
                slot['inventory'] = list(map(float,fields[-7:]))
            elif kind=='M' and not exact:
                if len(fields) not in (15,16) or int(fields[3])!=rank:
                    raise ValueError('Malformed leaf-domain mismatch record')
                coordinates=fields[-6:]
                detail=dict(rank=rank,particle_id=int(fields[4]),level=int(fields[5]),
                            point_owner=int(fields[6]),cell_map=int(fields[7]),cell_centre_owner=int(fields[8]),
                            position=list(map(float,coordinates[:3])),centre=list(map(float,coordinates[3:])))
                if len(fields)==16:
                    detail['grid_map']=int(fields[9])
                slot.setdefault('mismatches',[]).append(detail)
            else:
                raise ValueError(f'Unexpected record {kind}')
    return records


def summarize(records, ranks, exact=False):
    results = {}
    failures = []
    for (sequence,stage), slots in sorted(records.items()):
        if set(slots)!=set(range(1,ranks+1)):
            raise ValueError('Incomplete rank coverage')
        counts = []
        for rank,slot in slots.items():
            capacity,nfree,listed,free_seen,errors,dupgrid,duppart,free_errors = slot['list']
            counts.append(listed)
            if listed+nfree!=capacity or free_seen!=nfree or any((errors,dupgrid,duppart,free_errors)):
                failures.append(dict(sequence=sequence,stage=stage,rank=rank,list=slot['list']))
            if exact and slot['exact_count']!=listed:
                failures.append(dict(sequence=sequence,stage=stage,rank=rank,exact_count=slot['exact_count'],listed=listed))
        if exact:
            fingerprint = [sum(s['exact_hash'][i] for s in slots.values())%MODULI[i] for i in range(2)]
        else:
            fingerprint = [sum(s['summary'][i] for s in slots.values())%MODULI[i] for i in range(2)]
        result = dict(sequence=sequence,stage=stage,count=sum(counts),fingerprint=fingerprint,
                      minimum_rank_count=min(counts),maximum_rank_count=max(counts))
        if not exact:
            categories = [sum(s['summary'][i] for s in slots.values()) for i in range(2,5)]
            widths = {len(s['summary']) for s in slots.values()}
            if len(widths)!=1:
                raise ValueError('Mixed aggregate versions')
            width, = widths
            placement = [sum(s['summary'][i] for s in slots.values()) for i in range(5,width)]
            inventory = [math.fsum(s['inventory'][i] for s in slots.values()) for i in range(7)]
            if sum(categories)!=sum(counts) or not all(map(math.isfinite,inventory)):
                failures.append(dict(sequence=sequence,stage=stage,category_counts=categories,listed=sum(counts)))
            names = ('below_levelmin','remote_list','outside_grid','refined_cell','wrong_domain')
            if width in (12,13):
                names += ('wrong_leaf_map','wrong_leaf_centre')
            if width==13:
                names += ('wrong_grid_map',)
            result.update(categories=dict(zip(('cdm','star','sink_cloud'),categories,strict=True)),
                          placement=dict(zip(names,placement,strict=True)),
                          mass=inventory[0],momentum=inventory[1:4],periodic_position_moment=inventory[4:])
            if stage=='after':
                if width==13:
                    details=[record for slot in slots.values() for record in slot.get('mismatches',[])]
                    result['domain_mismatch_details']=details
                    # Grid ownership is determined by the father-cell map and
                    # the current linked-list domain. An unrefined cell may
                    # map to another rank if it is subsequently refined.
                    expected_detail=sum(min(128,max(s['summary'][9:13])) for s in slots.values())
                    if len(details)<expected_detail or any(placement[:4]+placement[6:]):
                        failures.append(dict(sequence=sequence,stage=stage,placement=result['placement']))
                    if any(m.get('grid_map')!=m['rank'] or m['cell_map']!=m['cell_centre_owner'] for m in details):
                        failures.append(dict(sequence=sequence,stage=stage,grid_domain_mismatch=True))
                elif width==12:
                    details=[record for slot in slots.values() for record in slot.get('mismatches',[])]
                    result['domain_mismatch_details']=details
                    # Require the native leaf-cell map and centre owner to agree.
                    # Point-coordinate differences across a Hilbert boundary are
                    # recorded separately, with the concrete particle and cell.
                    expected_detail=sum(min(128,s['summary'][9]) for s in slots.values())
                    if len(details)<expected_detail or any(placement[:4]+placement[5:]):
                        failures.append(dict(sequence=sequence,stage=stage,placement=result['placement']))
                    if any(m['cell_map']!=m['rank'] or m['cell_centre_owner']!=m['rank'] for m in details):
                        failures.append(dict(sequence=sequence,stage=stage,leaf_domain_mismatch=True))
                elif any(placement):
                    failures.append(dict(sequence=sequence,stage=stage,placement=result['placement']))
        results[sequence,stage] = result
    if not results:
        raise ValueError('No native tree rebuild receipts')
    for sequence in sorted({s for s,_ in results}):
        before,after = (results[sequence,stage] for stage in ('before','after'))
        if before['count']!=after['count'] or before['fingerprint']!=after['fingerprint']:
            failures.append(dict(sequence=sequence,identity_mismatch=True))
        if not exact:
            if before['categories']!=after['categories']:
                failures.append(dict(sequence=sequence,category_mismatch=True))
            mass_tolerance = 1.e-9*max(abs(before['mass']),1.e-30)
            differences = [abs(a-b) for a,b in zip([before['mass'],*before['momentum'],*before['periodic_position_moment']],
                                                     [after['mass'],*after['momentum'],*after['periodic_position_moment']],strict=True)]
            if max(differences)>mass_tolerance:
                failures.append(dict(sequence=sequence,inventory_change=differences,tolerance=mass_tolerance))
    return results,failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--ranks',type=int,required=True)
    parser.add_argument('--exact-reference',type=Path)
    parser.add_argument('--expected-cdm',type=int)
    args = parser.parse_args()
    results,failures = summarize(read_files(args.root,args.ranks),args.ranks)
    if args.expected_cdm is not None:
        for key,r in results.items():
            if r['categories']['cdm']!=args.expected_cdm:
                failures.append(dict(sequence=key[0],stage=key[1],cdm=r['categories']['cdm']))
    if args.exact_reference:
        reference, exact_failures = summarize(read_files(args.exact_reference,args.ranks,exact=True),args.ranks,exact=True)
        failures.extend(exact_failures)
        if set(reference)!=set(results):
            failures.append(dict(exact_reference_key_mismatch=True))
        else:
            for key,r in results.items():
                if any(r[name]!=reference[key][name] for name in ('count','fingerprint')):
                    failures.append(dict(sequence=key[0],stage=key[1],exact_fingerprint_mismatch=True))
    report = dict(records=list(results.values()),failures=failures,passed=not failures,
                  exact_reference_checked=bool(args.exact_reference),
                  fingerprint_scope='Two modular nonlinear aggregate hashes of non-position particle state; not an exact global identity enumeration')
    print(json.dumps(report,indent=2,allow_nan=False))
    if failures:
        raise SystemExit(1)


if __name__=='__main__':
    main()
