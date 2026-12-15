"""Require exact active-list ancestry and validate inferred reception counts."""
import re


def census(log, particles, ranks=8):
    rows={}
    moves={}
    for line in log.splitlines():
        if "RAR_G434_TREE_V1" in line:
            tokens=line.split()
            if (len(tokens)!=14 or tokens[0]!="RAR_G434_TREE_V1" or
                    tokens[1] not in ("before_cooling","after_cooling") or
                    not all(x.isdecimal() for x in tokens[2:])):
                raise ValueError("Malformed ancestry line")
            rank,level,*values=map(int,tokens[2:])
            key=tokens[1],rank,level
            if key in rows or any(values[3:]):
                raise ValueError(f"Repeated census, tree link or ownership failure {key} {values}")
            rows[key]=values[:3]
        if re.match(r"^\s*RAR_TRACE_CIC_V1\s+1\s+",line):
            stage,serial,level,rank,count,*_=map(int,line.split()[1:])
            key=rank,level
            if serial>moves.get(key,(0,0))[0]:
                moves[key]=serial,count
    if len(rows)!=2*ranks*6 or len(moves)!=5*ranks:
        raise ValueError("Incomplete tree or move census")
    totals={}
    for rank in range(1,ranks+1):
        expected=0
        for level in range(13,7,-1):
            row=rows.get(("before_cooling",rank,level))
            if row is None or row!=rows.get(("after_cooling",rank,level)):
                raise ValueError("Missing or changing ancestry")
            own,active,remote=row
            if level==13:
                if any(row):
                    raise ValueError("Unexpected L13 population")
            elif moves.get((rank,level),(None,None))[1]!=own:
                raise ValueError(f"Final move count mismatch on rank {rank}, level {level}")
            if active+remote!=expected:
                raise ValueError("Unreconciled ancestor count")
            expected=expected+own if level>9 else 0
            t=totals.setdefault(level,[0,0,0])
            for i,x in enumerate(row):
                t[i]+=x
    unique,shared,remote=map(sum,zip(*totals.values()))
    if unique!=particles or shared+remote!=sum(max(l-9,0)*v[0] for l,v in totals.items()):
        raise ValueError("Inconsistent particle totals")
    return dict(unique_slots=unique,active_revisits=shared,reception_gaps=remote,
                by_level_own_active_remote=totals)


def replay(log,source):
    """Confirm the added census reproduces the relevant measurements in 1751862."""
    import hashlib
    import gzip
    from lcdm_g434_startup_audit import step
    from lcdm_g434_cic_audit import summarize
    from lcdm_g434_metal_pair import clocks

    raw=gzip.decompress(source.read_bytes())
    digest=hashlib.sha256(raw).hexdigest()
    if digest!="d63107c07004a8c8847e859535d1123a1ec6966ec40d7b6ff6fd599eba199f28":
        raise ValueError("Changed thermal reference")
    prior=raw.decode()
    checks=dict(step=lambda s:step(s,cooling=True),force_visits=summarize,clocks=clocks)
    for key,read in checks.items():
        if read(log)!=read(prior):
            raise ValueError("Thermal replay differs in "+key)
    def inventories(s):
        sections=re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(before_cooling|after_cooling)\s+",s)
        if sections[1::2]!=["before_cooling","after_cooling"]:
            raise ValueError("Incomplete thermal census")
        return [[float(x) for x in part.split()[:33]] for part in sections[2::2]]
    if inventories(prior)!=inventories(log):
        raise ValueError("Thermal inventory differs from 1751862")
    return dict(job=1751862,log_sha256=digest,matched=list(checks)+["inventories"])
