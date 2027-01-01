"""Transfer the nine waiting G451 controllers without changing their five prerequisite jobs."""
from pathlib import Path
import csv
import hashlib
import json
import os
import re
import shlex
import subprocess

root = Path.cwd()
repo = Path('/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107')
v = Path('revision.txt').read_text().strip()
assert v == '6e324afb401ed4a88f10a6263cab8aca415416f5'
assert root == Path('/gpfs/kjhan/RAR_QUMOND/analysis/g451_restart_integrity_skmMl1KF')
assert os.environ["USER"] == "kjhan"
past = list(csv.DictReader(open("prior.tsv"), delimiter="|"))
old = {r["new"] for r in past}
assert old == {"1918485", "1918487", "1918489", "1918618", "1918620", "1918622", "1918624", "1918626", "1918628"} and len(past)==9
names = {r["name"] for r in past}
records = {r[0]: r[1:] for r in csv.reader(open('parents.psv'),delimiter='|')}
checks = {r['old']:r for r in json.load(open("cac.json"))}
assert set(checks) == set(records) == old
assert 'Ran 52 tests' in Path('tests.log').read_text() and Path('tests.log').read_text().strip().endswith('OK')

def cmd(args, record=None):
    proc = subprocess.run(args, text=True, capture_output=True, timeout=30)
    if record:
        Path(record).write_text(proc.stdout + proc.stderr)
    if proc.returncode:
        raise RuntimeError((args,proc.stderr,proc.stdout))
    return proc.stdout.strip()

def props(job, key):
    raw = cmd(['scontrol','show','job','-o',job],f'{key}-{job}.txt')
    d = dict(s.split('=',1) for s in raw.split() if '=' in s)
    assert d['JobId']==job and d['JobState']=='PENDING' and d['UserId'].startswith('kjhan(')
    return d

def dependencies(value):
    return re.findall(r'(?<=:)[0-9]+',value)

def compare(d, r, deps, hold):
    assert d['JobName']==r['name'] and d['RunTime']=='00:00:00'
    assert set(d["Dependency"].split(','))=={f"afterok:{i}(unfulfilled)" for i in deps}, d["Dependency"]
    assert d['Partition']=='normal,normal1,normal2' and d['Account']=='kias' and d['QOS']=='normal'
    assert d['NumTasks']==d['NumCPUs']==d['CPUs/Task']=='1' and d['Requeue']=='0'
    assert int(d['Priority']) == 0 if hold else int(d['Priority']) > 0
    if not hold:
        assert d['Reason'] in {'None','Dependency'}
    if r["mode"] in {'plan','plan-l12-z71','register-l12-z49'}:
        assert d['TimeLimit']=='00:20:00' and d['MinMemoryCPU']=='4G'
    else:
        assert d['TimeLimit']=='00:10:00' and d['MinMemoryNode']=='2G'

queue=cmd(["squeue", "-h", "-u", "kjhan", "-o", "%i|%j|%T|%E"])
pinned={'1915476','1915477','1914121','1914122','1915730'}
have=set()
with open('protected.psv','x') as f:
    for line in queue.splitlines():
        job,name,state,dep=line.split('|')
        if job in pinned or job in old or name in names or old.intersection(dependencies(dep)):
            assert job in pinned|old and state=='PENDING',line
            if job in pinned: assert not old.intersection(dependencies(dep))
            have.add(job)
            print(line,file=f)
assert have == old|pinned
plans = []
for r in past:
    i = r['new']
    deps = r['dependency'].split(':')[1:]
    d=props(i,'before')
    compare(d,r,deps,False)
    name,state,submit=records[i]
    assert name == r["name"] and state=="PENDING"
    original=shlex.split(submit)
    s=Path(d['Command'])
    index=original.index(str(s))
    source_v=original[index+1]
    assert source_v in ['2f09de6e94d47e195c66291db6eeae4f0dfea2c4','c956459bf7d929834f93cb3fa938127a22165177']
    assert original[index+2:]==[r["mode"],*r["arguments"].split()]
    assert s.name in {'g451_l13_restart.sbatch','g451_ic_resolution.sbatch'}
    assert hashlib.sha256(s.read_bytes()).hexdigest()==r['script_sha256']
    newscript=root/s.name
    assert newscript.read_bytes()==subprocess.check_output(['git','-C',str(repo),'show',v+':provenance/tools/'+s.name])
    sha=hashlib.sha256(newscript.read_bytes()).hexdigest()
    assert checks[i]['ok'] and sha.startswith(checks[i]['sha']) and checks[i]['name']==name
    opts=[arg for arg in original[1:index] if not arg.startswith(('--dependency=','--chdir=')) and arg not in ('--hold','--parsable')]
    assert all(arg.startswith(('--no-requeue','--kill-on-invalid-dep=yes','--partition=','--ntasks=','--cpus-per-task=','--mem-per-cpu=','--mem=','--account=','--qos=','--time=','--nice=','--job-name=')) for arg in opts)
    assert '--job-name='+name in opts and '--nice='+d['Nice'] in opts
    plans.append((r,deps,opts,newscript,sha,d['Nice']))

mapping={}
held=[]
committed=False
try:
    with open('replacement.psv','x',buffering=1) as log:
        print('old|new|name|dependency|mode|arguments|script_sha256',file=log)
        for r,deps,opts,script,sha,nice in plans:
            before=r['new']
            args=[mapping.get(a,a) for a in r['arguments'].split()]
            after=[mapping.get(i,i) for i in deps]
            assert not old.intersection(after+args)
            dep="afterok:"+":".join(after)
            options=['--hold','--chdir='+str(root),'--dependency='+dep,*opts,str(script),v,r["mode"],*args]
            cmd(['sbatch','--test-only',*options],f'test-{before}.txt')
            receipt=cmd(['sbatch','--parsable',*options],f'submit-{before}.txt')
            job=receipt.split(';')[0]
            assert re.fullmatch("[1-9][0-9]*",job) and job not in old|pinned|set(mapping.values())
            mapping[before]=job
            print('|'.join([before,job,r['name'],dep,r['mode'],' '.join(args),sha]), file=log)
            spool=root/f'job-{job}.sbatch'
            cmd(['scontrol','write','batch_script',job,str(spool)])
            assert spool.read_bytes()==script.read_bytes()
            cmd(['scontrol','hold',job])
            d=props(job,'held-new')
            compare(d,r,after,True)
            assert d['Nice']==nice
    for r,deps,*_ in plans:
        job=r['new']
        cmd(['scontrol','hold',job])
        held.append(job)
        compare(props(job,'held-old'),r,deps,True)
    for r,deps,_,_,_,nice in reversed(plans):
        job=mapping[r['new']]
        cmd(['scontrol','release',job])
        d=props(job,'released')
        compare(d,r,[mapping.get(i,i) for i in deps],False)
        assert d['Nice']==nice
    committed=True
    cmd(['scancel','--state=PENDING','--user=kjhan',*reversed(held)],'retired.txt')
    print(Path("replacement.psv").read_text())
except BaseException:
    if not committed:
        if mapping:
            subprocess.run(['scancel','--state=PENDING','--user=kjhan',*mapping.values()],check=False)
        for job in reversed(held):
            subprocess.run(['scontrol','release',job],check=False)
    raise
