"""Exercise the pending G451 L13 resource planner with the archived launch inputs.

This is an allocation rehearsal, not a simulation. It never runs sbatch or
reads simulation data. Run with -IsB and a fresh output directory.
"""
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch


HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent
REPO = RESULTS.parents[1]
REV = (RESULTS/"g451_sink_population_1919917/revision.txt").read_text().strip()
FIRST = RESULTS/"g451_l13_first_pair_1915476_1915477/plan.json"
DECKS = RESULTS/"g451_l13_launch_replay_1915476_1915477"
BASE = Path("/gpfs/kjhan/RAR_QUMOND")
JOBS = {"l": "1915476", "q": "1915477"}


def stage(folder):
    script = subprocess.check_output(
        ["git", "-C", REPO, "show", REV+":provenance/tools/g451_l13_restart.sbatch"])
    with (RESULTS/"g451_sink_population_1919917/replacements.psv").open() as handle:
        row, = [e for e in csv.DictReader(handle, delimiter="|") if e["new"] == "1919917"]
    assert row["arguments"].split() == ["1914681", *JOBS.values()]
    assert hashlib.sha256(script).hexdigest() == row["script_sha256"]
    # Use the job's own file list, without executing any scheduler commands.
    body = script.decode().split("modules(){\n", 1)[1].split("\n}", 1)[0]
    import re
    names, = re.findall(r'for f in ([\w\s]+); do', body.replace("\\\n", " "))
    for name in names.split():
        (folder/(name+".py")).write_bytes(subprocess.check_output(
            ["git", "-C", REPO, "show", REV+":provenance/tools/"+name+".py"]))
    sys.path.insert(0, str(folder))


def slow_case(root, planner, control):
    """Feed the actual timing reader uniform synthetic steps and a slow QUMOND job."""
    def logs(directory, model, number, start, count, a0, a1, record):
        # Only a length check is needed here. Never allocate a simulation-size file.
        dest = directory/f"output_{number:05}"
        dest.mkdir()
        marker = dest/f"data_{number:05}.h5"
        marker.write_bytes(b"fixture")
        summary = dict(model=model, step=start+count, aexp=a1, active_stars=0,
                       sinks=0, checkpoint_bytes=marker.stat().st_size)
        (directory/"summary.json").write_text(json.dumps(summary))
        deck = (directory/"effective.nml").read_text()
        head = dict(ncpu=record["NTasks"], aexp=a1, nstep_coarse=start+count, omega_k=0,
                    omega_m=planner.setting(deck, "omega_m"), omega_l=planner.setting(deck, "omega_l"))
        (dest/f"info_{number:05}.txt").write_text("".join(f"{k} = {v}\n" for k,v in head.items()))
        phase = "after_cooling" if model == "l" else "after_native_birth"
        with (directory/"rank_0.log").open("w") as log:
            for j in range(1, count+1):
                a = a0+(a1-a0)*j/count
                wall = (record["ElapsedRaw"]-120)*j/count
                print(f" RAR_GLOBAL_INVENTORY_V1{phase} {start+j-1} {a:.17g}", file=log)
                print(f"Total running time: {wall:.5f} s", file=log)

    control[JOBS["q"]]["ElapsedRaw"] = 35*3600
    for model, job in JOBS.items():
        parent = root/f"runs/g451_l13_epoch_{model}_{job}"
        state = planner.read(parent/"summary.json")
        logs(parent, model, 1, 0, state["step"], .01, state["aexp"], control[job])
    with (patch.object(planner, "check_snapshot", return_value={"max_particles_per_rank": 0}),
          patch.object(planner.shutil, "disk_usage", return_value=type("Disk", (), {"free": 2**50}))):
        cut = planner.plan(root, "1914681", *JOBS.values(), control, root)
        assert cut["ready"] and cut["output_label"] == "z71-part"
        a = cut["models"]["q"]["scheduled_aout"]
        assert planner.EPOCHS["epoch"] < a < planner.EPOCHS["z71"]
        for model, job in zip("lq", ("3001", "3002")):
            arm = cut["models"][model]
            assert arm["scheduled_aout"] == a and arm["requested_hours"] <= 46
            assert arm["output_number"] == 2 and arm["dumps"] == 1 and not arm["backups"]
            parent = root/f"runs/g451_l13_z71-part_{model}_{job}"
            parent.mkdir()
            (parent/"policy.json").write_text(json.dumps(arm))
            shutil.copyfile(root/f"{model}.nml", parent/"effective.nml")
            control[job] = control[job+".0"] = dict(control[JOBS[model]],
                                                      ElapsedRaw=math.ceil(arm["estimated_hours"]*3600))
            logs(parent, model, 2, arm["start_step"], arm["estimated_steps"], arm["start_aexp"],
                 a, control[job])
        tail = planner.fixed_epoch(root, "1914681", "3001", "3002", control, root, destination="z71-continue")
        assert tail["ready"] and tail["output_label"] == "z71"
        for model, arm in tail["models"].items():
            assert arm["scheduled_aout"] == planner.EPOCHS["z71"] and arm["start_aexp"] == a
            assert arm["input_number"] == 2 and arm["output_number"] == 3
            assert arm["dumps"] == 1 and not arm["backups"] and arm["requested_hours"] <= 46
            deck = (root/f"{model}.nml").read_text()
            assert planner.setting(deck, "nrestart") == "2"
            assert float(planner.setting(deck, "aout")) == planner.EPOCHS["z71"]
    return dict(synthetic_first_qumond_hours=35, intermediate_a=a, final_a=planner.EPOCHS["z71"],
                request_hours_by_leg=[{m:p["requested_hours"] for m,p in leg["models"].items()}
                                      for leg in (cut, tail)])


def main(out):
    assert __debug__ and not out.exists()
    assert json.loads((BASE/"project_identity.json").read_text())["source_root"] == str(REPO.parents[1])
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        stage(root)
        import g451_l13_restart as planner
        control = planner.read_accounting(HERE/"l12.psv")
        estimates = json.loads(FIRST.read_text())["models"]
        capacity = BASE/"initial_conditions/g451_reader_inputs_1914681/capacity.json"
        (root/capacity.relative_to(BASE)).parent.mkdir(parents=True)
        shutil.copyfile(capacity, root/capacity.relative_to(BASE))
        source = {}
        for model, job in JOBS.items():
            m = estimates[model]
            for phase, number in (("epoch", planner.L12[model][1]), ("resume", planner.L12_NEXT[model])):
                name = f"runs/g451_{phase}_{model}_{number}/summary.json"
                (root/name).parent.mkdir(parents=True)
                shutil.copyfile(BASE/name, root/name)
                source[name] = hashlib.sha256((root/name).read_bytes()).hexdigest()
            parent = root/f"runs/g451_l13_epoch_{model}_{job}"
            parent.mkdir()
            shutil.copyfile(capacity, parent/"capacity.json")
            shutil.copyfile(DECKS/f"{model}.preview.nml", parent/"effective.nml")
            (parent/"summary.json").write_text(json.dumps(dict(
                model=model, step=m["estimated_steps"], checkpoint_bytes=m["estimated_dump_bytes"],
                aexp=m["aout"])))
            peak = m["first_step"]["peak_rank_gib"]
            record = dict(State="COMPLETED", ExitCode="0:0", AllocCPUS=m["requested_ranks"],
                          ElapsedRaw=math.ceil(3600*m["estimated_hours"]), NTasks=str(m["requested_ranks"]),
                          MaxRSS=str(math.ceil(peak*2**20))+"K")
            control[job] = control[job+".0"] = record

        # No future HDF5 file exists. Assume no stars, hence zero QUMOND
        # particles, and ample disk. Native writer checks run on the real pair.
        def run(free):
            with (patch.object(planner, "check_snapshot", return_value={"max_particles_per_rank": 0}),
                  patch.object(planner.shutil, "disk_usage", return_value=type("Disk", (), {"free": free}))):
                return planner.plan(root, "1914681", *JOBS.values(), control, root)

        result = run(2**50)
        assert result["ready"] and result["output_label"] == "z71"
        required = result["required_free_bytes"]
        rows = {}
        for model, entry in result["models"].items():
            actual = (root/f"{model}.nml").read_text()
            original = (DECKS/f"{model}.preview.nml").read_text()
            def exclude_changes(text):
                keys = {"nrestart", "nstepmax", "aout", "nsinkmax", "informat"}
                if model == "q":
                    keys.add("nparttot")
                return [s for s in text.splitlines() if s.split("=")[0].strip() not in keys]
            assert exclude_changes(actual) == exclude_changes(original)
            assert entry["input_number"] == 1 and entry["output_number"] == 2
            assert entry["scheduled_aout"] == planner.EPOCHS["z71"]
            assert entry["noutput"] == entry["dumps"] == 1 and not entry["backups"]
            assert planner.setting(actual, "nrestart") == "1"
            assert planner.setting(actual, "informat") == '"hdf5"'
            assert float(planner.setting(actual, "aout")) == entry["scheduled_aout"]
            assert int(planner.setting(actual, "nsinkmax")) == entry["sink_capacity"] == 2000
            if model == "q":
                assert int(planner.setting(actual, "nparttot")) == entry["nparttot"] == 64*2**20
            rows[model] = {k:entry[k] for k in (
                "parent_job", "scheduled_aout", "estimated_dump_bytes", "estimated_steps", "estimated_hours",
                "requested_hours", "nstepmax", "rank_gib", "ranks", "expected_cdm", "sink_capacity",
                "particle_extra_gib_per_rank", "sink_extra_gib_per_rank")}
            available = entry["rank_gib"]-entry["particle_extra_gib_per_rank"]-entry["sink_extra_gib_per_rank"]
            limit = math.floor(available*2**20/1.25)
            rows[model]["first_output_max_rss_KiB"] = limit
            rec = control[JOBS[model]+".0"]
            with patch.dict(rec, MaxRSS=f"{limit}K"):
                assert run(required+1)["ready"]
            with patch.dict(rec, MaxRSS=f"{limit+1}K"):
                assert not run(required+1)["ready"]
        assert not run(required)["ready"]
        assert run(required+1)["ready"]
        stress = slow_case(root, planner, control)
        out.mkdir()
        data = dict(pinned_planner=REV, estimated_only=True, stress_test=stress, required_free_bytes=required, models=rows,
                    capacity_sha256=hashlib.sha256(capacity.read_bytes()).hexdigest(), summaries=source)
        (out/"rehearsal.json").write_text(json.dumps(data, indent=2)+"\n")
        print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
