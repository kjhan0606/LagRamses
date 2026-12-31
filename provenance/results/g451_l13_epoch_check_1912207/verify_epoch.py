from contextlib import chdir
import json
import math
import sys
from pathlib import Path

from g451_reader_inputs import allocation, deck
from previous_epoch import prepare as previous_prepare
from zoom_epoch import measure, prepare

base = Path("/gpfs/kjhan/RAR_QUMOND")
runs = base / "runs"
epochs = dict(l=runs / "g451_epoch_l_1801900", q=runs / "g451_epoch_q_1801899")
donors = dict(l=runs / "peak_qpp_p3_epoch_l_1793175", q=runs / "peak_qpp_p3_epoch_q_1793174")
initial = base / "analysis/zoom_first_mass_1801836"
control = base / "analysis/zoom_first_mass_1801833"
archive = {model: json.loads((folder / "summary.json").read_text())
           for model, folder in epochs.items()}
target = archive["q"]["aexp"]
assert math.isclose(target, archive["l"]["aexp"], rel_tol=1e-12)
result = dict(archived_aexp=target, redshift=1 / target - 1, models={})
launch_controls = {"nstepmax", "aout", "match_aout"}

def assignments(text):
    return {key.strip(): value.strip() for line in text.splitlines()
            if not line.lstrip().startswith(("!", "#")) and "=" in line
            for key, value in [line.split("=", 1)]}

def science_lines(text):
    return [line for line in text.splitlines() if line.partition("=")[0].strip()
            not in launch_controls]

for model in (sys.argv[1],):
    folder = Path(model)
    folder.mkdir()
    snapshot = epochs[model] / "output_00001/data_00001.h5"
    assert (epochs[model] / "COMPLETE").read_text().strip() == f"G451_EPOCH_VERIFIED {model}"
    donor = donors[model] / "effective.nml"
    partner = epochs["q"] / "summary.json" if model == "l" else None
    with chdir(folder):
        namelist = Path("effective.nml")
        Path("initial.json").write_bytes((initial / f"{model}.json").read_bytes())
        Path("control.json").write_bytes((control / f"{model}.json").read_bytes())
        initial_deck = deck(donor, model)
        namelist.write_text(initial_deck)
        legacy = previous_prepare(model, snapshot, partner)
        legacy_deck = namelist.read_text()
        namelist.write_text(initial_deck)
        assert prepare(model, snapshot, partner) == legacy
        assert namelist.read_text() == legacy_deck

        cap = allocation(dict(octs=42_000_000, cdm=310_000_000))[model]
        staged = deck(donor, model, finest=13, capacity=cap)
        namelist.write_text(staged)
        timing = prepare(model, snapshot, None, fixed_aexp=target)
        effective = namelist.read_text()
        output = assignments(effective)
        assert science_lines(staged) == science_lines(effective)
        assert output["initfile(6)"].strip("'\"") == "ic13"
        assert output["match_aout"] == ".true." and float(output["aout"]) == target
        for key, value in dict(noutput="1", nstepmax="1024", nrestart="0",
                               foutput="1000000000", fbackup="1000000000",
                               tout="1.0d100").items():
            assert output[key] == value, key
        assert timing["expected_dumps"] == 1 and timing["expected_backups"] == 0
        Path("fixed_epoch.nml").write_text(effective)
        namelist.write_text(staged)
        try:
            prepare(model, snapshot, None, fixed_aexp=.01)
        except ValueError:
            assert namelist.read_text() == staged
        else:
            raise AssertionError("Accepted a target at the IC epoch")
        if model == "q":
            invalid = staged.replace("aout=1.1", "aout=1.1\n match_aout=.false.")
            namelist.write_text(invalid)
            try:
                prepare(model, snapshot, None, fixed_aexp=target)
            except ValueError:
                assert namelist.read_text() == invalid
            else:
                raise AssertionError("Accepted an ambiguous QUMOND output clock")
        measured = measure(snapshot, model, 20, target, qumond_step=None)
        assert measured == archive[model]
        result["models"][model] = dict(legacy_preserved=True,
                                        fixed_configuration_only=True,
                                        archived_checkpoint=measured)
print(json.dumps(result, indent=2, allow_nan=False))
