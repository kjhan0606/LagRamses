"""Exercise both G451 restart configurations with the actual z=29 job metadata.

No gravity or evolution. The endpoint header, star inventory and source-table
reader use test doubles because the two output files do not yet exist.
"""
from contextlib import chdir
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import h5py

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
RECORD = HERE.parent / "g451_pair_update_1923299" / "forward"
BASE = Path("/gpfs/kjhan/RAR_QUMOND")
PINS = {"queued": "e7331a8325078fe6eef3141507d146ec789888ad",
        "candidate": "48e2835b924ede894546460f39ebb601c5faa7b2"}


def read(path):
    return json.loads(path.read_text())


def save(path, record):
    path.write_text(json.dumps(record, allow_nan=False))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixture(work, model, policy, job, step):
    run = work / f"g451_z29_{model}_{job}"
    output = run / "output_00006"
    output.mkdir(parents=True)
    shutil.copyfile(RECORD / model / "effective.nml", run / "effective.nml")
    source = BASE / "analysis/g451_forward_1923299" / model
    for name in ("ramses_final3d", "zoom_hydro_runtime.sh"):
        (run/name).symlink_to(source/name)
    policy = dict(policy, namelist=str(run/"effective.nml"))
    save(run/"policy.json", policy)
    ranks = policy["reader_ranks"]
    save(run/"overlap.json", dict(model=model, step=policy["start_step"], saved_aexp=1/40,
                                  writer_ranks=ranks, reader_ranks=ranks))
    data = output / "data_00006.h5"
    dm = 51043042 if model == "l" else 0
    with h5py.File(data, "x") as f:
        f.create_group("header").attrs.update(ncpu=ranks, nstep_coarse=step, levelmin=8, nlevelmax=20,
            aexp=1/30, qumond_source_generation=step, qumond_source_mode=127)
        f.create_group("particles").attrs.update(npart_total=dm)
        f.create_group("sinks").attrs.update(nsink=0)
    (output/"COMPLETE").write_text("00006\n")
    save(run/"summary.json", dict(model=model, step=step, checkpoint_bytes=data.stat().st_size,
         particles=dm, active_stars=0, sinks=0, cumulative_births=0, nonzero_particle_epochs=0, aexp=1/30))
    return run


def bind_jobs():
    """Tie the archived decks to the actual writer and pair submissions."""
    def manifest(path):
        rows = [line.split(maxsplit=1) for line in path.read_text().splitlines()]
        result = {name: value for value, name in rows}
        assert len(result) == len(rows)
        return result
    hashes = manifest(RECORD/"artifacts.sha256")
    for name in ("children.jsonl", "revision.txt", "plan.json", "jobs.json", "l/effective.nml", "q/effective.nml"):
        assert hashes[name] == digest(RECORD/name)
    assert (RECORD/"revision.txt").read_text().strip() == PINS["queued"]
    ledger = [json.loads(line) for line in (RECORD/"children.jsonl").read_text().splitlines()]
    jobs = read(RECORD/"jobs.json")
    assert len(ledger) == 3 and {row["role"]:row["id"] for row in ledger} == jobs
    reuse, left, pair = ledger
    assert reuse == {"role":"q", "id":"1913546", "status":"reused"}
    assert left["argv"][-7:] == [PINS["queued"], "g451", "--same-z39", "1913267", "l", "1910324",
                                 hashes["l/effective.nml"]]
    assert pair["argv"][-6:] == [PINS["queued"], "z29", "1923299", PINS["queued"], jobs["l"], jobs["q"]]
    assert "--dependency=afterok:1923299:1923828:1913546" in pair["argv"]
    q = manifest(HERE/"q_inputs.sha256")
    assert q["effective.nml"] == hashes["q/effective.nml"] == read(HERE/"progress.json")["q"]["deck_sha256"]
    assert q["policy.json"] == digest(HERE/"q_policy.json")
    assert q["ramses_final3d"] == read(HERE/"q_policy.json")["binary_sha256"]
    prior = BASE / "runs/g451_z39_q_1910324"
    for name in ("checkpoint.sha256", "artifacts.sha256"):
        assert q[str(prior/name)] == digest(prior/name)


def exercise(kind, work):
    bind_jobs()
    pin = PINS[kind]
    modules = ("g451_rank_epoch", "g451_writer", "g451_population", "g451_live_header", "peak_qpp_p3_epoch")
    for name in modules:
        filename = name + ".py"
        blob = subprocess.check_output(["git", "show", f"{pin}:provenance/tools/{filename}"], cwd=REPO)
        if kind == "queued":
            assert blob == (BASE/"analysis/g451_forward_1923299/tools"/filename).read_bytes()
        (work/filename).write_bytes(blob)
    sys.path.insert(0, str(work))
    import g451_rank_epoch as restart
    import g451_population as population
    plan = read(RECORD/"plan.json")["models"]
    jobs = read(RECORD/"jobs.json")
    assert jobs == dict(l="1923828", q="1913546", pair="1923829")
    q = read(HERE/"q_policy.json")
    assert q["namelist"] == str(BASE/"runs/g451_z29_q_1913546/effective.nml")
    assert q["route"] == "qfirst39" and plan["l"]["policy"]["route"] == "same39"
    assert q["population"] == {"q": plan["q"]["policy"]["population"]["q"]}
    for k in ("reader_ranks", "writer_ranks", "source_record", "binary_sha256", "scheduled_aout",
              "start_step", "input_number", "output_number", "hydro_transport"):
        assert q[k] == plan["q"]["policy"][k], k
    parents, result = {}, {}
    for m, policy, end in (("l", plan["l"]["policy"], 1220), ("q", q, 960)):
        assert digest(RECORD/m/"effective.nml") == plan[m]["effective_sha256"]
        parents[m] = fixture(work, m, policy, jobs[m], end)

    def inventory(path, dm, ranks, state, **kw):
        assert path.parent.parent == parents[state["model"]]
        return dict(step=state["step"], ranks=ranks, aexp=state["aexp"]), None

    def source(handle, model, ranks):
        return dict(writer=ranks, step=int(handle["header"].attrs["nstep_coarse"]))

    with patch.object(population, "snapshot", inventory), patch.object(restart, "check_writer", source):
        for m, other in (("l", "q"), ("q", "l")):
            parent, peer = parents[m], parents[other]
            previous = read(parent/"policy.json")
            ranks = previous["reader_ranks"]
            child = work/m
            child.mkdir()
            with chdir(child):
                shutil.copyfile(parent/"zoom_hydro_runtime.sh", "zoom_hydro_runtime.sh")
                def prepare():
                    return restart.prepare(m, parent, read(peer/"summary.json"), 6, ranks,
                                           BASE/"builds", "same29", peer=peer)
                original = (parent/"effective.nml").read_text()
                rejected = []
                for label, old, bad in (("physics", "eps_star=0.01", "eps_star=0.02"),
                                        ("capacity", "nsinkmax=8", "nsinkmax=64")):
                    assert original.count(old) == 1
                    (parent/"effective.nml").write_text(original.replace(old, bad))
                    try:
                        prepare()
                    except AssertionError:
                        rejected.append(label)
                    finally:
                        (parent/"effective.nml").write_text(original)
                    assert not Path("effective.nml").exists()
                assert rejected == ["physics", "capacity"]
                staged = prepare()
                assert set(staged["population"]) == {"l", "q"}
                assert staged["reader_ranks"] == staged["writer_ranks"] == ranks
                assert staged["preserve_hilbert"] and staged["scheduled_aout"] == 1/25
                assert staged["input_number"] == 6 and staged["output_number"] == 7
                assert staged["expected_new_dumps"] == staged["noutput"] == 1
                assert staged["expected_backups"] == 0 and staged["periodic_steps"] == staged["fbackup"] == 10**9
                deck = Path("effective.nml").read_text()
                edits = sorted(b.strip() for a, b in zip(original.splitlines(), deck.splitlines(), strict=True) if a != b)
                expected = ["aout="+format(1/25, ".17g"), "nrestart=6", "nstepmax="+str(staged["start_step"]+512)]
                if kind == "candidate":
                    expected.append("nsinkmax=2000")
                    if m == "q":
                        expected.append("nparttot=67108864")
                assert edits == sorted(expected), edits
                result[m] = dict(parent_route=previous["route"], ranks=ranks, synthetic_end=staged["start_step"],
                    edits=edits, rejected=rejected, source_deck_sha256=digest(parent/"effective.nml"),
                    reader_sha256=staged["binary_sha256"], slots=staged.get("sink_capacity", 8),
                    particles_per_rank=staged.get("particle_total", 4194304 if m=="q" else 256000000)//ranks)
    return dict(revision=pin, cases=result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    if len(sys.argv) == 2:
        with TemporaryDirectory() as tmp:
            print(json.dumps(exercise(sys.argv[1], Path(tmp))))
    else:
        print(json.dumps({kind: json.loads(subprocess.check_output([sys.executable, "-IsB", __file__, kind]))
                          for kind in PINS}, indent=2))
