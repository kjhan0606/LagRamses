"""Synthetic registrar receipts only. No scheduler, snapshots or cluster paths."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from g451_first_rar_observer import EPOCHS, resolve_first as resolve
from g451_l13_history import LATE_SUCCESSORS
from g451_l13_resume_guard import checked_resume


EARLY = {"z49": "1919168", "z39": "1919170", "z29": "1919172"}
NATIVE_REVISION = "f" * 40


def resolve_first(base):
    return resolve(base, "1919174", EARLY)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record(*paths):
    return "".join(f"{digest(p)}  {p}\n" for p in paths)


def receipt(directory, marker, **products):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "COMPLETE").write_text(marker + "\n")
    manifest = directory / "artifacts.sha256"
    with manifest.open("w") as out:
        for name, value in products.items():
            path = directory / name
            path.write_text(value if isinstance(value, str) else json.dumps(value))
            out.write(f"{digest(path)}  {name}\n")
    return manifest


class ObserverTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.analysis = self.base / "analysis"
        initial = self.base / "initial_conditions/g451_reader_inputs_1914681"
        self.initial = record(receipt(initial, "G451_PAIRED_READER_INPUTS_VERIFIED", ic="input"))

    def node(self, mode, job):
        return self.analysis / f"g451_ic_resolution_{mode}_{job}"

    def test_reassigned_registrars_follow_only_the_new_chain(self):
        self.chain("z39")
        fixed = {"z49": "301", "z39": "302", "z29": "303"}
        self.assertEqual(resolve(self.base, "304", fixed)["job"], "304")
        self.node("register-first-rar", "1919174").rename(self.node("register-first-rar", "304"))
        self.assertEqual(resolve(self.base, "304", fixed)["job"], "302")
        self.node("register-z39", EARLY["z39"]).rename(self.node("register-z39", "302"))
        self.assertEqual(resolve(self.base, "304", fixed)["status"], "ready")
        for broken in (dict(fixed, z39="304"), dict(fixed, z49="303"), {"z39": "302"}):
            self.assertEqual(resolve(self.base, "304", broken)["status"], "review")

    def first(self, marker, action, job="1919174", candidate=None, sources="", **extra):
        return receipt(self.node("register-first-rar", job), "G451_FIRST_RAR_" + marker, **{
            "parents.sha256": self.initial + sources, "prerequisites.txt": " ".join(action),
            "first-rar.json": dict(action=action, stellar_clock=candidate), **extra})

    def chain(self, epoch, *, write_comparison=True, swap=None, stopped=False):
        stage = f"l13-{epoch}"
        writers = {"l12": ["101", "102"], "l13": ["103", "104"]}
        runs = {}
        profiles = {}
        branches = {}
        models = {m: dict(snapshots=[], manifest_digests=[]) for m in "lq"}
        native = projected = ""
        for level, ids in writers.items():
            branches[level] = dict(kind=f"{level}-{epoch}", state="ready", writers=ids,
                                   job="201" if level == "l12" else "202")
            profiles[level] = dict(models={}, stage=f"{level}-{epoch}", aexp=EPOCHS[epoch])
            for m, writer in zip("lq", ids):
                run = self.base / f"runs/g451_{level}_{epoch}_{m}_{writer}"
                runs[level, m] = str(run)
                snapshot = str(run / "output_00004/data_00004.h5")
                profiles[level]["models"][m] = {"snapshot": snapshot}
                models[m]["snapshots"].append(snapshot)
                manifests = {"artifacts.sha256": "a"*64, "checkpoint.sha256": "b"*64}
                models[m]["manifest_digests"].append(manifests)
                if level == "l13":
                    native += "".join(f"{v}  {run / k}\n" for k, v in manifests.items())
                    projected += f"{'b'*64}  {run / 'checkpoint.sha256'}\n"

        pair = self.analysis / f"g451_l13_{epoch}_pair_301"
        projection = self.analysis / f"g451_l13_{epoch}_projected_302"
        copied = {"rotation_review.json": dict(stage=stage, aexp=EPOCHS[epoch],
                                              decision="compare_stellar_frame_curves"),
                  "stellar_rar.json": profiles["l13"],
                  "snapshots.txt": " ".join([stage, *(models[m]["snapshots"][1] for m in "lq")]) + "\n"}
        successor = LATE_SUCCESSORS.get(epoch)
        stop_products = {f"{successor}-planner.txt": "303\n",
                         "revision.txt": NATIVE_REVISION + "\n"} if stopped else {}
        parent = receipt(pair, f"G451_L13_{epoch.upper()}_PAIR_VERIFIED", **copied,
                         **{"parents.sha256": self.initial + native, "projected-job.txt": "302\n", **stop_products})
        interval = dict(gbar_bounds_m_s2=[8e-11, 1e-10], inclinations_deg=[60])
        weak = dict(reference_gbar_m_s2=1.2e-10, common_projected_inclinations_deg=[60], intervals=[interval])
        result = dict(stage=stage, status="evaluated", common_projected_inclinations_deg=[60],
                      outward_low_acceleration=weak)
        projection.mkdir(exist_ok=True)
        for name in copied:
            (projection / name).write_bytes((pair / name).read_bytes())
        inputs = "".join(f"{digest(pair / name)}  {name}\n" for name in copied)
        child = receipt(projection, f"G451_L13_{epoch.upper()}_PROJECTED_VERIFIED",
                        **{"parents.sha256": record(parent, *(pair / name for name in copied)) + projected,
                           "inputs.sha256": inputs, "equal_acceleration.json": result,
                           "projected_rotation.json": dict(stage=stage, status="evaluated"),
                           "beam_rotation.json": dict(stage=stage, status="evaluated"),
                           "revision.txt": NATIVE_REVISION})
        if stopped:
            receipt(self.analysis / f"g451_l13_{successor}_plan_303", f"G451_L13_STELLAR_RAR_READY {epoch}",
                    **{"parents.sha256": self.initial + record(parent, child),
                       "revision.txt": NATIVE_REVISION, "acceleration_coverage.txt": "outward_low_acceleration",
                       "rotation_review.json": (pair / "rotation_review.json").read_text(),
                       "equal_acceleration.json": (projection / "equal_acceleration.json").read_text()})
        clock = dict(epoch=epoch, pair_job="301", projected_job="302", lcdm_writer="103")
        if epoch in EARLY:
            self.first("REVIEW_VERIFIED", ["already-registered", epoch, "302"],
                       candidate=clock, sources=record(parent, child))
        else:
            self.first("COMPARISON_REGISTERED", ["register", epoch, "200", "202", "302"],
                       candidate=clock, sources=record(parent, child), **{"analysis_job.txt": "401"})
        job = EARLY.get(epoch, "401")
        receipt(self.node("register-" + epoch, job), f"G451_IC_RESOLUTION_{epoch.upper()}_SUBMITTED",
                **{"parents.sha256": self.initial, "analysis_job.txt": "402",
                   "z49-registration.json": dict(action="compare", **branches),
                   "prerequisites.txt": "compare 101 102 103 104"})
        if write_comparison:
            if swap:
                profiles[swap]["models"]["q"]["snapshot"] = models["l"]["snapshots"][0]
            summary = dict(mode="compare-" + epoch, models=models, aexp=EPOCHS[epoch],
                           stellar_rar_resolution=dict(profiles=profiles))
            receipt(self.node("compare-" + epoch, "402"), f"G451_IC_RESOLUTION_VERIFIED compare-{epoch}",
                    **{"initial_inputs.sha256": self.initial, "comparison.json": summary,
                       "runs.txt": "\n".join(runs[level, m] for m in "lq" for level in writers)})

    def test_pre_registered_and_late(self):
        for target in (*EARLY, "z24", "z0"):
            with self.subTest(target=target):
                self.chain(target)
                result = resolve_first(self.base)
                self.assertEqual(result["status"], "ready", result)
                self.assertEqual(result["epoch"], target)
                self.assertEqual(result["comparison_job"], "402")
                self.assertEqual(result["writers"]["l13"], {"l": "103", "q": "104"})
                self.assertTrue(result["evidence"])

    def test_first_follow_then_cycle(self):
        self.assertEqual(resolve_first(self.base)["job"], "1919174")
        self.first("FOLLOWS_ANALYSIS", ["follow", "129"], **{"analysis_job.txt": "130"})
        self.assertEqual(resolve_first(self.base)["job"], "130")
        self.first("FOLLOWS_ANALYSIS", ["follow", "189"], job="130", **{"analysis_job.txt": "1919174"})
        self.assertEqual(resolve_first(self.base)["status"], "review")

    def test_no_epoch(self):
        self.first("REVIEW_VERIFIED", ["no-comparable-epoch"])
        self.assertEqual(resolve_first(self.base)["reason"], "no-comparable-epoch")

    def test_late_l12_advance_follow_and_compare(self):
        self.chain("z24")
        compare = self.node("register-z24", "401")
        compare.rename(self.node("register-z24", "405"))
        high = dict(kind="l13-z24", state="ready", job="202", writers=["103", "104"])
        low = dict(kind="l12-z29", state="ready", job="200", writers=["99", "100"])
        receipt(compare, "G451_IC_RESOLUTION_Z24_L12_SUBMITTED",
                **{"parents.sha256": self.initial, "analysis_job.txt": "404", "l12-planner.txt": "201",
                   "prerequisites.txt": "advance-resolution 200 99 100 202",
                   "z49-registration.json": dict(action="advance-resolution", l12=low, l13=high)})
        self.assertEqual(resolve_first(self.base)["job"], "404")
        waiting = dict(kind="l12-z24", state="waiting", job="201", writers=[])
        receipt(self.node("register-z24", "404"), "G451_IC_RESOLUTION_Z24_FOLLOWS_RESTART",
                **{"parents.sha256": self.initial, "analysis_job.txt": "405",
                   "prerequisites.txt": "follow l12-z24 201 l13-z24 202 201",
                   "z49-registration.json": dict(action="follow", l12=waiting, l13=high)})
        self.assertEqual(resolve_first(self.base)["comparison_job"], "402")

    def test_changed_beam_file_cannot_supply_a_joint_measurement(self):
        self.chain("z29")
        path = self.analysis / "g451_l13_z29_projected_302/beam_rotation.json"
        self.assertEqual(resolve_first(self.base)["evidence"][str(path)], digest(path))
        path.write_text("changed")
        self.assertIn("Checksum mismatch", resolve_first(self.base)["reason"])

    def test_pending_comparison_then_corrupt_projection(self):
        self.chain("z29", write_comparison=False)
        self.assertEqual(resolve_first(self.base)["job"], "402")
        (self.analysis / "g451_l13_z29_projected_302/snapshots.txt").write_text("changed")
        self.assertIn("Checksum mismatch", resolve_first(self.base)["reason"])

    def test_resumed_measurement_tracks_the_declared_l12_origin(self):
        self.chain("z24")
        first = self.node("register-first-rar", "1919174")
        old = json.loads((first / "first-rar.json").read_text())
        pair = self.analysis / "g451_l13_z24_pair_301/artifacts.sha256"
        sky = self.analysis / "g451_l13_z24_projected_302/artifacts.sha256"
        self.first("COMPARISON_REGISTERED", ["register-from-l12", "z24", "l12-z39", "200", "202", "302"],
                   candidate=old["stellar_clock"], sources=record(pair, sky), **{"analysis_job.txt": "401"})
        register = self.node("register-z24", "401")
        register.rename(self.node("register-z24", "405"))
        high = dict(kind="l13-z24", state="ready", job="202", writers=["103", "104"])
        for origin, succeeds in (("200", True), ("299", False)):
            low = dict(kind="l12-z39", state="ready", job=origin, writers=["99", "100"])
            receipt(register, "G451_IC_RESOLUTION_Z24_L12_SUBMITTED",
                    **{"parents.sha256": self.initial, "analysis_job.txt": "405", "l12-planner.txt": "201",
                       "prerequisites.txt": f"advance-resolution {origin} 99 100 202",
                       "z49-registration.json": dict(action="advance-resolution", l12=low, l13=high)})
            actual = resolve_first(self.base)
            if succeeds:
                self.assertEqual(actual["comparison_job"], "402")
            else:
                self.assertIn("changed its L12 or L13 source", actual["reason"])

    def test_profile_must_use_same_snapshot(self):
        for level in ("l12", "l13"):
            self.chain("z39", swap=level)
            self.assertEqual(resolve_first(self.base)["status"], "review")

    def joint_measurement(self, status="no_four_way_low_acceleration_interval", **diagnostic):
        self.chain("z39", stopped=True)
        observed = resolve_first(self.base)
        self.assertEqual(observed["status"], "ready", observed)
        receipt(self.analysis / "g451_joint_measure_501", "G451_JOINT_RAR_VERIFIED measure ready",
                **{"joint.json": dict(epoch="z39", status=status, aexp=EPOCHS["z39"], **diagnostic),
                   "observed.json": observed, "verified.json": observed,
                   "registrations.txt": "\n".join(("1919174", *EARLY.values()))})

    def test_restart_after_rejected_joint_interval_uses_the_same_writers(self):
        self.joint_measurement()
        for target in ("z29", "z29-mid"):
            result, evidence = checked_resume(self.base, "1914681", target, "103", "104", "301", "501")
            self.assertEqual(result["target"], target)
            self.assertEqual(result["native_revision"], NATIVE_REVISION)
            self.assertEqual(result["stopped_planner"], "303")
            self.assertIn(str(self.analysis / "g451_joint_measure_501/joint.json"), evidence)
        for target, left, right in (("z24", "103", "104"), ("z29", "104", "103")):
            with self.assertRaisesRegex(ValueError, "measured L13 writer pair"):
                checked_resume(self.base, "1914681", target, left, right, "301", "501")

    def test_valid_interval_or_an_existing_successor_cannot_authorize_restart(self):
        self.joint_measurement("matched_support")
        with self.assertRaisesRegex(ValueError, "without common support"):
            checked_resume(self.base, "1914681", "z29", "103", "104", "301", "501")
        self.joint_measurement("coarse_cdm_inside_outer_radius")
        stop = self.analysis / "g451_l13_z29_plan_303/COMPLETE"
        stop.write_text("G451_L13_Z29_RUNS_SUBMITTED\n")
        with self.assertRaisesRegex(ValueError, "Unexpected completion marker"):
            checked_resume(self.base, "1914681", "z29", "103", "104", "301", "501")

    def test_restart_rechecks_the_joint_measurement_and_sources(self):
        self.joint_measurement()
        comparison = self.node("compare-z39", "402") / "comparison.json"
        comparison.write_text(comparison.read_text() + "\n")
        with self.assertRaisesRegex(ValueError, "registered inputs"):
            checked_resume(self.base, "1914681", "z29", "103", "104", "301", "501")
        (self.analysis / "g451_joint_measure_501/FAILED").touch()
        with self.assertRaisesRegex(ValueError, "Invalid or failed analysis"):
            checked_resume(self.base, "1914681", "z29", "103", "104", "301", "501")


if __name__ == "__main__":
    unittest.main()
