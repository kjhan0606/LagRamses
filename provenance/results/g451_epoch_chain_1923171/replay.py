"""Replay the two active G451 clocks and the conditional LCDM continuation."""
import csv
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from g451_l12_restart_status import JOBS, progress


def records(file):
    return [json.loads(line) for line in (HERE/file).read_text().splitlines()]


def paired_clock():
    status = json.loads((HERE/"status.json").read_text())
    clocks = json.loads((HERE/"clocks.json").read_text())
    revision = (HERE/"revision.txt").read_text().strip()
    now = datetime.fromisoformat(status["as_of"])
    queue = {s[0]:s for s in csv.reader((HERE/"latest.psv").read_text().splitlines(), delimiter="|")}
    accounting = {s[0]:s for s in csv.reader((HERE/"accounting.psv").read_text().splitlines(), delimiter="|")}
    with (HERE/"slurm.psv").open() as stream:
        billing = {s["JobIDRaw"]:s for s in csv.DictReader(stream, delimiter="|")}
    original = records("original.jsonl")
    updated = records("jobs.jsonl")
    links = dict(zip((r["id"] for r in original), (r["id"] for r in updated), strict=True))
    assert len(links) == len(set(links.values())) == 6 and not set(links).intersection(links.values())
    assert links["1922515"] == "1923171"
    for old, new, trial in zip(original,updated,records("preflight.jsonl"),strict=True):
        x, y = old["id"], new["id"]
        assert old["role"] == new["role"] and x not in queue and links[x] == y
        assert accounting[x][2].startswith("CANCELLED") and accounting[x][3] == "0"
        assert queue[y][2] == "PENDING" and queue[y][5] == "(Dependency)"
        parent = old["command"][5].split(":")[-1]
        assert queue[y][-1] == f"afterok:{links.get(parent,parent)}(unfulfilled)"
        assert new["command"][5] == "--dependency="+queue[y][-1].split("(")[0]
        script = "g451_"+new["role"]+".sbatch"
        offset = new["command"].index(script)
        assert new["command"][offset+1] == revision and not trial["code"]
        assert trial["command"] == ["sbatch","--test-only",*new["command"][3:]]
        assert trial["sha256"]+"  "+script in (HERE/"deployment.sha256").read_text().splitlines()
    assert updated[0]["command"][-1] == JOBS["q"][0]
    estimates = {}
    for m,(job,name,target,ranks,step,initial,deck) in JOBS.items():
        row = status[m]
        bill = billing[job]
        assert row["job"] == job and queue[job][1] == bill["JobName"] == name
        assert row["state"] == queue[job][2] == bill["State"] == "RUNNING"
        assert row["deck_sha256"] == deck and int(bill["AllocCPUS"]) == ranks
        assert [r["step"] for r in clocks[m]] == list(range(step+1, row["latest"]["step"]+1))
        elapsed = int(bill["ElapsedRaw"])
        left = int(bill["TimelimitRaw"])*60-elapsed
        actual = progress(m,clocks[m],left,now,elapsed)
        assert json.loads(json.dumps(actual["windows"])) == row["windows"]
        # Use the longest complete window of up to 12 updates, excluding initialization.
        n = max(actual["windows"])
        window = actual["windows"][n]
        estimates[m] = dict(z=row["z"], target=target, n=n, **window)
    def future(n):
        series = clocks["l"]
        cost = status["l"]["windows"][str(n)]["seconds_per_update"]
        da = math.log(series[-1]["a"]/series[-1-n]["a"])/n
        count = math.ceil(math.log(40/30)/da)
        # Include one measured first step in the new allocation, as in the earlier forecast.
        seconds = series[0]["run_s"] + (count-1)*cost
        first = status["l"]["windows"][str(n)]["projected_epoch_kst"]
        q = estimates["q"]["projected_epoch_kst"]
        def joint(hours):
            times = [max(datetime.fromisoformat(lcdm)+timedelta(seconds=seconds,hours=hours),
                         datetime.fromisoformat(qumond)) for lcdm,qumond in zip(first,q,strict=True)]
            return [t.isoformat(timespec="seconds") for t in times]
        return dict(steps=count, hours=seconds/3600, zero_delay=joint(0), one_hour_delay=joint(1))
    return dict(as_of=status["as_of"], active=estimates,
                conditional_z29={n:future(n) for n in (4,12)})


if __name__ == "__main__":
    assert __debug__
    print(json.dumps(paired_clock(),indent=2,allow_nan=False))
