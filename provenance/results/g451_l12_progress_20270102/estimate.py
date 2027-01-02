"""Estimate time to the first L12 output from fixed portions of the logs."""
from datetime import datetime, timedelta
from pathlib import Path
import json
import math
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "g451_l12_pair_1914122"))
import replay

if not __debug__:
    raise SystemExit("Run without -O")
root = Path("/gpfs/kjhan/RAR_QUMOND/runs")
pair = json.loads((here / "pair.json").read_text())
assert replay.matched(root, pair) == pair
starts = {j: datetime.fromisoformat(s) for j, s, *_ in
          (line.split("|") for line in (here / "start.psv").read_text().splitlines())}
report = {}
for model, job in (("l", "1914121"), ("q", "1914122")):
    sample = pair[model]
    path = root / f"g451_l12_epoch_{model}_{job}" / "rank_0.log"
    with path.open("rb") as stream:
        text = stream.read(sample["prefixes"]["rank_0.log"]["bytes"]).decode()
    clocks = list(replay.CLOCK.finditer(text))
    rows = replay.inventory(text[:clocks[-1].end()], model)
    times = sample["solver_seconds" if model == "l" else "seconds"]
    assert len(times) == len(rows) == sample["completed"]
    assert rows[-1] == sample["last"] and pair["target"] > rows[-1]["a"]
    item = report[job] = dict(a=rows[-1]["a"], redshift=1 / rows[-1]["a"] - 1,
                             census_a=rows[-2 if model == "l" else -1]["a"], windows={})
    for n in (5, 10, 20):
        da = (rows[-1]["a"] - rows[-1-n]["a"]) / n
        seconds = (times[-1] - times[-1-n]) / n
        assert da > 0 and seconds > 0
        steps = math.ceil((pair["target"] - rows[-1]["a"]) / da)
        finish = starts[job] + timedelta(seconds=times[-1] + steps * seconds)
        item["windows"][n] = dict(seconds_per_step=seconds, delta_a=da, steps=steps,
                                  estimated_kst=finish.isoformat(timespec="seconds"))
print(json.dumps(report, indent=2))
