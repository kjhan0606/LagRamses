"""Regression checks on copies of completed MPI logs, without new evolution."""
import json
from pathlib import Path
import sys
from peak_l_replay import logs, summarize


def run(new, old, n):
    a,b = logs(Path(new)/"trial",n),logs(Path(old),n)
    width = 18 if n==8 else 19
    expected = json.loads((Path(new)/"summary.json").read_text())
    actual = summarize(a,b,width)
    assert json.loads(json.dumps(actual,allow_nan=False)) == expected
    src = next(i for i,text in enumerate(a) if "RAR_REPLAY_SEND " in text)
    msg = next(l for l in a[src].splitlines() if l.startswith("RAR_REPLAY_SEND "))
    result = {}
    for label in ("omit","repeat","wrong_mass","wrong_cell","wrong_rank","missing_owner"):
        fields = msg.split()
        lines = [*a]
        if label == "omit":
            fields = []
        elif label == "repeat":
            fields += ["\n"+msg]
        elif label == "wrong_mass":
            fields[10] = "0000000000000000"
            assert fields[10] != msg.split()[10]
        elif label == "wrong_cell":
            fields[9] = str(1+int(fields[9])%8)
        elif label == "wrong_rank":
            fields[5] = fields[4]
        if label == "missing_owner":
            j = int(fields[4])-1
            pattern = " ".join([fields[0].replace("SEND","OWNER"), *fields[1:5], "0", *fields[6:10]])
            row = next(l for l in a[j].splitlines() if l.startswith(pattern+" "))
            lines[j] = a[j].replace(row+"\n","",1)
        else:
            lines[src] = a[src].replace(msg, " ".join(fields),1)
        try:
            summarize(lines,b,width)
        except AssertionError:
            result[label] = "rejected"
        else:
            raise RuntimeError("accepted damaged record: "+label)
    return result


assert sys.flags.optimize==0
print(json.dumps(dict(l=run(*sys.argv[1:3],8), q=run(*sys.argv[3:5],4)),indent=2))
