"""Compare the first completed gas inventories within each G451 gravity branch."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "g451_step621_1804829"))
from check_qumond_cosmo_step import records

JOBS = {"l": ("g451_epoch_l_1801900", "g451_capped_reader_1914115", "g451_first_l_1914693"),
        "q": ("g451_epoch_q_1801899", "g451_capped_reader_1914116", "g451_first_q_1914869")}
CLOCK = re.compile(r"Total running time:\s*([.\d]+)\s*s[ \t]*\n")
FAIL = re.compile(rb"ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|"
                  rb"nonpositive raw evolving|godunov[+]sync lev=|Too many iterations in solve_cooling|"
                  rb"NaN_CHK.*= *[1-9]|neg_cells= *[1-9]", re.I)


def sealed(folder, name, manifest="artifacts.sha256"):
    data = (folder / name).read_bytes()
    line = f"{hashlib.sha256(data).hexdigest()}  {name}"
    if line not in (folder / manifest).read_text().splitlines():
        raise ValueError("Unverified file " + str(folder / name))
    return data


def inventory(text, model):
    # Tag is gas scalar 18 for LCDM and 19 for QUMOND, after the extra AMR scalar.
    tag = 18 if model == "l" else 19
    stage = "after_cooling" if model == "l" else "after_native_birth"
    rows = records(text, "RAR_GLOBAL_INVENTORY_V1"+stage, tag + 15)
    assert len(rows) and list(rows[:, 0]) == list(range(len(rows)))
    assert all(rows[:, 2] == tag)
    result = []
    for row in rows:
        a, gas, traced, leaves = map(float, row[[1, 3, tag+2, tag+3]])
        assert .01 < a < .012 and 0 < traced < gas and leaves > 0 and leaves.is_integer()
        result.append(dict(a=a, gas=gas, tracer_mass=traced, fraction=traced/gas, leaves=int(leaves)))
    return result


def reference(folder, model, index):
    marker = ("G451_EPOCH_VERIFIED ", "G451_CAPPED_READER_VERIFIED g451 ", "G451_INITIAL_STEP_VERIFIED ")[index]
    assert (folder / "COMPLETE").read_text().strip() == marker + model
    sealed(folder, "logs.sha256")
    data = sealed(folder, "rank_0.log", "logs.sha256")
    first = inventory(data.decode().split('Total running time:', 1)[0], model)[0]
    state = json.loads(sealed(folder, "reader.json" if index == 1 else "summary.json"))
    if index == 0:
        tracer = state["tagged_mass_box"]
    elif index == 1:
        tracer = state["inventory_tagged_gas_mass_box"]
    else:
        tracer = state["tagged_gas"]["measured_mass_box"]
    # The three external checks are at different times. Only the log values
    # at the first completed update enter the resolution comparison.
    assert math.isclose(first["tracer_mass"], tracer, rel_tol=1e-10)
    return dict(run=folder.name, log_sha256=hashlib.sha256(data).hexdigest(), **first)


def live(run, control, previous):
    assert not (run/"FAILED").exists()
    data = {name: sealed(run, name, "inputs.sha256") for name in
            ("effective.nml", "policy.json", "reader_fields.sha256", "ramses_final3d", "runtime.sh")}
    policy = json.loads(data["policy.json"])
    assert policy["reader_gate"] == "1914115" and policy["ranks"] == 8
    assert policy["expected_dumps"] == 1 and policy["expected_backups"] == 0
    deck = sealed(control, "effective.nml").replace(b" nstepmax=1\n", b" nstepmax=1024\n")
    assert data["effective.nml"] == deck.replace(b" aout=1.1\n", b" aout=0.011699877790578905\n")
    for name in ("reader_fields.sha256", "ramses_final3d", "runtime.sh"):
        assert data[name] == (control / name).read_bytes()
    for link in ("ssp", *(f"ic{i}" for i in range(8, 13))):
        assert (run/link).resolve(strict=True) == (control/link).resolve(strict=True)
    logs, total = {}, 0
    assert len(list(run.glob("rank_*.log"))) == 8
    for i in range(8):
        name = f"rank_{i}.log"
        with (run/name).open("rb") as stream:
            size = previous[name]["bytes"] if previous else stream.seek(0, 2)
            assert 0 < size < 32*1024**2
            stream.seek(0)
            block = stream.read(size)
        block = block[:block.rfind(b"\n")+1]
        if FAIL.search(block):
            raise ValueError("Hydro warning in " + name)
        logs[name] = dict(bytes=len(block), sha256=hashlib.sha256(block).hexdigest())
        local = re.search(rb"npart=\s*(\d+)\s*/\s*\d+\s+for PE=\s*(\d+)", block)
        assert int(local[2]) == i+1
        total += int(local[1])
        if i == 0:
            text = block.decode()
    if previous:
        assert previous == logs
    pilot = json.loads(sealed(control, "reader.json"))
    assert total == pilot["inventory_cdm_count"]
    clocks = list(CLOCK.finditer(text))
    text = text[:clocks[-1].end()]
    gas = inventory(text, "l")
    assert len(gas) == len(clocks)
    assert all(x["a"] < y["a"] for x, y in zip(gas, gas[1:]))
    levels = [dict(re.findall(r"(\w+)=\s*(\S+)", line)) for line in text.splitlines()
              if "[RAR_COOLING_LEVEL]" in line]
    assert [(int(c["step"]), int(c["level"])) for c in levels] == [
        (i, l) for i in range(len(gas)) for l in range(12, 7, -1)]
    for i, row in enumerate(gas):
        group = levels[5*i:5*i+5]
        assert sum(int(c["leaf_updates"]) for c in group) == row["leaves"]
        assert all(int(c["nonfinite_cells"]) == 0 and math.isclose(float(c["aexp"]),row["a"],rel_tol=1e-12)
                   for c in group)
    # Particle lists are merged at the next AGN boundary. Exclude step 0.
    merged = records(text, "RAR_GLOBAL_INVENTORY_V1before_agn", 33)[1:]
    labels = list(range(1, len(gas)))
    assert labels and list(merged[:, 0]) == labels
    assert list(map(int, re.findall(r"RAR_MERGED_AGN_INVENTORY_V1 before_agn\s+(\d+)", text))) == labels
    assert all(merged[:, 22] == total) and (merged[:, 29:31] == 0).all()
    assert all(math.isclose(m[1], row["a"], rel_tol=1e-12) for m, row in zip(merged, gas[:-1], strict=True))
    return dict(first=gas[0], last=gas[-1], completed=len(gas), cooling_records=len(levels),
                solver_seconds=[float(c[1]) for c in clocks], target=policy["scheduled_aout"],
                max_tracer_drift=max(abs(row["tracer_mass"]/pilot["inventory_tagged_gas_mass_box"]-1) for row in gas),
                max_gas_drift=max(abs(row["gas"]/pilot["inventory_gas_mass_box"]-1) for row in gas),
                merged=dict(through_step=labels[-1], cdm=total, max_stars=int(max(merged[:, 24])),
                            max_sinks=int(max(merged[:, 32]))), prefixes=logs)


def group(deck, key):
    # These decks use one group terminator per line. Preserve vector values.
    body, = re.findall(rf"(?ims)^[ \t]*&{key}\b(.*?)^[ \t]*/[ \t]*$", deck)
    items = re.split(r"[,\s]+(?=[A-Za-z_]\w*\s*=)", body.strip())
    pairs = [s.strip(", \n").split("=", 1) for s in items]
    result = {name.strip().lower(): value.strip() for name,value in pairs}
    assert len(result) == len(items) == body.count("=")
    return result


def check_physics(root):
    path = HERE.parent/"g451_l13_subgrid_contract_1914693_1914869/contract.json"
    contract = json.loads(path.read_text())
    assert sum(map(len, contract["shared_physics"].values())) == 54
    checks = {}
    for model, names in JOBS.items():
        restart = "g451_z39_l_1913267" if model == "l" else "g451_z39_q_1910324"
        controls = list(names[1:])
        if model == "l":
            controls.append("g451_l12_epoch_l_1914121")
        for name in [*controls, restart]:
            folder = root/name
            deck = sealed(folder, "effective.nml", "inputs.sha256" if name in (restart, "g451_l12_epoch_l_1914121")
                          else "artifacts.sha256").decode()
            for key, expected in contract["shared_physics"].items():
                assert group(deck, key) == expected, (name, key)
            for table, digest in contract["shared_tables_sha256"].items():
                assert hashlib.sha256((folder/table).read_bytes()).hexdigest() == digest
            run = group(deck, "run_params")
            assert all(run[k] == v for k,v in contract["shared_run_settings"].items())
            assert run["use_mond"] == (".true." if model=="q" else ".false.")
            hydro = group(deck, "hydro_params")
            scheme = dict(contract["shared_hydro_settings"])
            if name==restart:
                scheme.update(riemann="'llf'", slope_type="9")
            assert all(hydro[k] == v for k,v in scheme.items())
            with (folder/"rank_0.log").open("rb") as stream:
                log = stream.read(512*1024).decode()
            assert "Stellar feedback mode: channel_resolved" in log
            assert "Phase 0 stellar enrichment enabled" in log
            assert "Cooling method: original (RAMSES solve_cooling)" in log
            mask, = re.findall(r"RAR_BIRTH_MASK slot=(\d+) min_level=\s*(\d+)\s+cut=\s*(\S+)", log)
            assert (int(mask[0]),int(mask[1]),float(mask[2])) == (18 if model=="l" else 19,20,.5)
            checks[name] = dict(namelist_sha256=hashlib.sha256(deck.encode()).hexdigest(),
                                riemann=hydro["riemann"], slope=int(hydro["slope_type"]), mask_slot=int(mask[0]))
    return dict(reference_sha256=hashlib.sha256(path.read_bytes()).hexdigest(), verified_inputs=checks)


def report(root, previous=None):
    assert __debug__
    result = {}
    for model, names in JOBS.items():
        older, low, high = [reference(root/name, model, i) for i,name in enumerate(names)]
        assert older["a"] == low["a"] == high["a"]
        result[model] = dict(original=older, common_l12=low, common_l13=high,
                             original_relative_to_l13=older["fraction"]/high["fraction"]-1,
                             common_l12_relative_to_l13=low["fraction"]/high["fraction"]-1)
    current = live(root/"g451_l12_epoch_l_1914121", root/JOBS["l"][1], previous)
    assert all(result["l"]["common_l12"][k] == v for k,v in current["first"].items())
    result["production_l12_l"] = current
    result["physics"] = check_physics(root)
    return result


if __name__ == "__main__":
    old = json.loads(Path(sys.argv[2]).read_text()) if len(sys.argv)==3 else None
    row = report(Path(sys.argv[1]), old["production_l12_l"]["prefixes"] if old else None)
    if old:
        assert old == row
    print(json.dumps(row, indent=2, allow_nan=False))
