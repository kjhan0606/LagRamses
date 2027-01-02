"""Check the two continued writers, the four pending registrations, and the test evidence."""
from pathlib import Path
import csv
import hashlib
import json
import re

here = Path(__file__).resolve().parent


def read(name):
    return json.loads((here/(name+".json")).read_text())


def verify():
    transfer = read("transfer")
    proj = read("cost")
    deployment = read("jobs")
    parent, rotation, watch, disc = (transfer["jobs"][j] for j in ("1923829","1923830","1923832","1923924"))
    assert [parent, rotation, watch, disc] == ["1924292","1924294","1924299","1924301"]
    assert transfer["afterok"] == {parent:["1923828","1913546"], rotation:[parent], watch:[parent], disc:[watch]}
    with (here/"accounting.psv").open() as stream:
        states = {row["JobIDRaw"]: row for row in csv.DictReader(stream, delimiter="|")}
    for job in ("1923442","1923478","1923872","1923456"):
        assert states[job]["State"]=="COMPLETED" and states[job]["ExitCode"]=="0:0"
    for old, new in transfer["jobs"].items():
        assert states[old]["State"].startswith("CANCELLED") and states[old]["Elapsed"]=="00:00:00"
        assert states[new]["State"]=="PENDING" and states[new]["JobName"]==states[old]["JobName"]
        before, after = deployment[old], deployment[new]
        for k in ("JobName","TimeLimit","ReqTRES","Partition","Requeue","KillOInInvalidDependent"):
            assert before[k] == after[k]
        assert sorted(re.findall(r"[0-9]+",after["Dependency"])) == sorted(transfer["afterok"][new])
        if new in (rotation,disc):
            assert before["Priority"]==after["Priority"]=="1"
        assert after["Reason"]=="Dependency"
        cmd = read("registrations")[new]
        assert ("--dependency=afterok:"+":".join(transfer["afterok"][new])) in cmd
        assert (transfer["controller"] if new in (parent,rotation) else transfer["observer"]) in cmd
    assert read("registrations")[parent][-6:] == [transfer["controller"],"z29","1923299",
        "e7331a8325078fe6eef3141507d146ec789888ad","1923828","1913546"]
    assert read("registrations")[rotation][-4:] == [transfer["controller"],parent,transfer["controller"],"z29"]
    assert read("registrations")[watch][-6:] == [transfer["observer"],"z29",parent,"1923828","1913546","1923742"]
    assert read("registrations")[disc][-4:] == [transfer["observer"],"1923742",watch,"z29"]
    for job in ("1913546","1923828","1923278","1924009"):
        assert deployment["protected_before"][job]==deployment["protected_after"][job]
    assert proj["paired_controller"]==parent and proj["controller_revision"]==transfer["controller"]
    assert proj["storage"]["enough_space_at_current_sizes"]
    fixed = read("staging")["fixed"]
    assert fixed["synthetic_population"] and fixed["synthetic_clocks"] and fixed["paired_decks_verified"]
    assert fixed["excess_memory_rejected"] and len(fixed["intervals"])==20
    for m in "lq":
        series=[r for r in fixed["intervals"] if r["model"]==m]
        assert [r["z"] for r in series]==[24,19,14,9,7,4,3,2,1,0]
        assert all(r["after"]["sinks"]==9 for r in series)
        assert "nsinkmax=2000" in series[0]["changes"]
        if m=="q":
            assert "nparttot=67108864" in series[0]["changes"]
        replay=read("second")[m]
        assert replay["full_equality"] and replay["parent"]["exact"] and replay["child"]["exact"]
        assert replay["parent"]["step"]==read("first")[m]["step"]
        assert replay["parent"]["stars"]==read("first")[m]["stars"]
        p=proj["z24"][m]
        extra=((2000-8)*8192+(1048576-65536)*256*(m=="q"))/1024**3
        assert p["workspace_gib_per_rank"]==extra
        assert p["estimated_task_gib"]==p["peak_task_gib"]*1.25+extra<=p["requested_task_gib"]
        assert p["projected_memory_ok"] and p["projected_time_and_step_limits_ok"]
    measurements=read("first")["l"]["events"]["RAR_NATIVE_SINK_ACCRETION_V1"]
    differences=measurements["differing_columns_after_tag"]
    assert len(differences)==6 and all(r["changes"]==2109 and r["max_relative"]<4e-13
                                       for r in differences.values())
    assert hashlib.sha256((here/"transfer.json").read_bytes()).hexdigest()==(
        "4f376b2c7510a21cde486a18b396248b045773af6d7fd5f795a2bb89d0ba62df")
    print("Verified both writers, four downstream links, 20 synthetic intervals and both restart comparisons.")


if __name__ == "__main__":
    assert __debug__
    verify()
