"""Exercise the original dispatch code with a callback that only assigns synthetic IDs."""
from contextlib import redirect_stdout
from io import StringIO
from itertools import count
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

ROOT = Path(sys.argv[1]).resolve()
OBSERVER = "1f1bae12226062ac0e4dee6b3ed6d0088e05d835"
CONTROLLER = "e7331a8325078fe6eef3141507d146ec789888ad"


def stage(folder, revision, names, source="provenance/tools"):
    for name in names.split():
        data = subprocess.check_output(["git", "-C", str(ROOT), "show",
                                        f"{revision}:{source}/{name}.py"])
        (folder / (name + ".py")).write_bytes(data)


with TemporaryDirectory() as tmp:
    folder = Path(tmp)
    stage(folder, CONTROLLER, """g451_forward g451_l13_history g451_rank_epoch g451_writer
        g451_live_header g451_population g451_same g451_z24 g451_next g451_window
        g451_ranked g451_resources g451_budget g451_remap_restart peak_qpp_p3_epoch
        zoom_checkpoint_outlook zoom_resume g451_rotation_extent ramses_snapshot_units""")
    stage(folder, CONTROLLER, "check_qumond_cosmo_step check_grafic_zoom_reader", "tests")
    sys.path.insert(0, str(folder))
    import g451_forward as controller

    old_keys = [k for k, m in sys.modules.items() if str(getattr(m, "__file__", "")).startswith(tmp + "/")]
    for key in old_keys:
        del sys.modules[key]
    stage(folder, OBSERVER, """g451_stellar_watch peak_qpp_p3_epoch g451_z29_rotation
        g451_first_rar_observer g451_z49_registration g451_l13_history
        g451_rotation_extent ramses_snapshot_units""")
    import g451_stellar_watch as observer
    assert observer.PIN == CONTROLLER
    owner, left, right = observer.START["z39"]
    jobs = dict(l=left, q=right)
    ids = count(9000001)
    result = []
    for i, (epoch, target) in enumerate(observer.LATE_SUCCESSORS.items()):
        z = int(epoch[1:])
        models = {m: dict(resources=dict(requested_per_rank_gib=6, expected_hours=4., stress_hours=6.),
                          policy=dict(reader_ranks=controller.restart.LAYOUT[m][3],
                                      scheduled_aout=observer.EPOCHS[target], input_number=5+i),
                          effective_sha256="a"*64) for m in "lq"}
        plan = dict(source_z=z, paired_analysis=owner, parents=jobs, mode="--same-"+epoch,
                    analysis_execution="paired_epoch_chain", models=models)
        claim = folder / epoch
        with redirect_stdout(StringIO()):
            children = controller.dispatch(CONTROLLER, owner, z, jobs, owner, CONTROLLER, plan,
                                           claim, lambda argv: str(next(ids)),
                                           reused_q="1913546" if z == 39 else None, chain=True)
        rows = [json.loads(row) for row in (claim/"children.jsonl").read_text().splitlines()]
        child = observer.successor(epoch, owner, jobs, plan, children, rows)
        assert child == dict(stage=target, **children)
        result.append([epoch, target])
        owner, jobs = child["pair"], {m: child[m] for m in "lq"}
    assert len(result) == 11 and result[-1][-1] == "z0"
    print(json.dumps(dict(test="Synthetic plans and submissions only", controller=CONTROLLER,
                          observer=OBSERVER, transitions=result), indent=2))
