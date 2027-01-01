"""Check scheduling estimates on the completed LLF update clocks."""
from datetime import datetime
import hashlib
import re
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"tools"))
from g451_l12_restart_status import JOBS, native_rows, projection


def replay(folder):
    now = datetime.fromisoformat("2027-01-02T00:00:00+09:00")
    report = {}
    for model, run in (("l","g451_z39_l32_llf_check_1913181"),("q","g451_z39_q_1910324")):
        path = folder/run
        log = path/"rank_0.log"
        digest = hashlib.sha256(log.read_bytes()).hexdigest()
        assert digest+"  rank_0.log" in (path/"logs.sha256").read_text().splitlines()
        rows = native_rows(log,model)
        assert len(rows) == (2 if model=="l" else 158)
        assert rows[0]["step"] == (773 if model=="l" else 622)
        report[model] = dict(run=run, log_sha256=digest, completed=len(rows), estimates=[])
        for count in ([2] if model=="l" else [2,5,13,40,80,120]):
            spent = rows[count-1]["run_s"]
            p = projection(model,rows[:count],36000-spent,now,rows[0]["step"]-1,
                           .020007157295233967,.025,spent)
            row = dict(updates=count, solver_elapsed_s=spent, windows={})
            if model=="q":
                assert abs(rows[-1]["a"]-.025)<1e-12
                actual = rows[-1]["run_s"]-spent
                row["measured_remaining_s"] = actual
            for n,w in p["windows"].items():
                secs = w["remaining_hours"][1]*3600
                rec = dict(seconds_per_step=w["seconds_per_update"], remaining_s=secs,
                           remaining_steps=w["updates_left"])
                if model=="q":
                    rec["relative_error"] = secs/actual-1
                row["windows"][n] = rec
            report[model]["estimates"].append(row)
    for model, run in (("l","g451_z39_l32_llf_check_1913181"),("q","g451_z29_check_q_1913486")):
        job, _, z, _, start, initial, expected = JOBS[model]
        directory = folder/run
        deck = (directory/"effective.nml").read_bytes()
        assert hashlib.sha256(deck).hexdigest()+"  effective.nml" in (directory/"inputs.sha256").read_text().splitlines()
        text = deck.decode()
        for key, old, new in (("aout","1.1",format(1/(z+1),".17g")),("nstepmax",str(start+2),str(start+512))):
            text, n = re.subn(r"(?m)^([ \\t]*"+key+"=)"+re.escape(old)+"$",lambda m:m[1]+new,text)
            assert n == 1
        assert hashlib.sha256(text.encode()).hexdigest() == expected
        log = directory/"rank_0.log"
        digest = hashlib.sha256(log.read_bytes()).hexdigest()
        assert digest+"  rank_0.log" in (directory/"logs.sha256").read_text().splitlines()
        rows = native_rows(log,model)
        assert len(rows)==2 and rows[0]["step"]==start+1
        w = projection(model,rows,36000,now,start,initial,1/(1+z),0.)["windows"][1]
        report[model]["two_step_probe"] = dict(job=job,trial=run,production_input_sha256=expected,
            rank_log_sha256=digest, second_step_s=w["seconds_per_update"], target_z=z,
            remaining_steps=w["updates_left"], projected_solver_h=rows[-1]["run_s"]/3600+w["remaining_hours"][1])
    return report


if __name__ == "__main__":
    print(json.dumps(replay(Path("/gpfs/kjhan/RAR_QUMOND/runs")), indent=2,allow_nan=False))
