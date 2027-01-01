from pathlib import Path
from datetime import datetime
import csv, json, re, shlex
def rows(name):
    return list(csv.reader(Path(name).read_text().splitlines(),delimiter='|'))
replacement=list(csv.DictReader(open('replacement.psv'),delimiter='|'))
old={r['old'] for r in replacement}
new={r['new'] for r in replacement}
pinned={'1915476','1915477','1914121','1914122','1915730','1919092','1919094','1919096'}
live={r[0]:r[1:] for r in rows('active.psv')}
archived={r[0]:r[1:] for r in rows('retired.psv')}
records={r[0]:r[1:] for r in rows('binding.psv')}
assert len(new)==len(old)==7 and not old & new
assert live.keys()==pinned|new and archived.keys()==old
assert new == records.keys()
for j, row in archived.items():
    assert row[1].startswith("CANCELLED") and row[2]=="00:00:00",row
for j in pinned:
    assert live[j][1] in ('PENDING','RUNNING'),(j,live[j])
for r in replacement:
    j=r['new']
    name,state,reason,deps,start=live[j]
    assert name==r['name'] and state=='PENDING' and reason in ('Dependency','None')
    ref=set(r['dependency'].split(':')[1:])
    assert set(deps.split(','))=={'afterok:'+k+'(unfulfilled)' for k in ref},(deps,ref)
    assert ref <= new|pinned
    account_name,status,submit=records[j]
    assert account_name==name and status==state
    args=shlex.split(submit)
    v=Path('revision.txt').read_text().strip()
    assert args[args.index(v)+1:]==[r['mode']]+r['arguments'].split()
    assert '--dependency='+r['dependency'] in args and not old.intersection(args)
assert new=={r[0] for r in rows('scripts.psv')[1:] if r[-1]=='True'}
data=dict(verified_at=datetime.now().astimezone().isoformat(),retired_before_running=len(old),
          replaced_controllers=len(new),unchanged_jobs=sorted(pinned),arguments_and_dependencies_checked=True,
          l13_writers={j:live[j][1:] for j in ['1915476','1915477']},revision=v)
jobs = {r["mode"]: r["new"] for r in replacement}
registrars = [jobs["register-"+tag] for tag in ("first-rar", "z49", "z39", "z29")]
observer = next(x for x in replacement if x["mode"]=="wait")
assert observer["arguments"].split() == [registrars[0], *registrars]
assert observer["dependency"] == "afterok:" + registrars[0]
assert json.loads(Path("observer.json").read_text()) == dict(status="waiting",job=registrars[0],mode="register-first-rar")
assert all(r["ok"] and r["verdict"]=="accepted" for r in json.loads(Path("cac.json").read_text()))
print(json.dumps(dict(data, joint_observer=jobs["wait"], registrars=registrars),indent=2))
