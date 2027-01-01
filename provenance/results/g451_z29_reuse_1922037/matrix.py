"""Simulate the G451 search after a z49 rejection using isolated scheduler receipts."""
import json
from g451_first_rar import SCIENCE_EPOCHS, first_rar
from test_g451_first_rar import FirstProjectedRAR
from g451_z49_registration import registration

def check(candidate):
    case = FirstProjectedRAR()
    case.setUp()
    try:
        for z in SCIENCE_EPOCHS[1:]:
            # Alternate empty native and projected-only decisions until a common interval appears.
            usable = z == candidate
            case.high(z, projected=usable or SCIENCE_EPOCHS.index(z) % 2 == 0,
                      inclinations=(60,), outward=(60,) if usable else ())
            if usable:
                break
        case.fixture.planner("l12-z29", "81", "G451_L12_Z29_RUNS_SUBMITTED",
                             **{"children.txt": "l 401\nq 402\n"})
        case.node(case.analysis/"g451_ic_resolution_register-z29_90",
                  "G451_IC_RESOLUTION_Z29_SUBMITTED", case.fixture.stage_record,
                  **{"analysis_job.txt": "92\n", "z49-registration.json": json.dumps(dict(
                      l12=dict(kind="l12-z29", state="ready", job="81", writers=["401", "402"])))})
        action, _, selection = first_rar(case.base, "99", "10", "23", "90", "z39", "l12-z29-comparison")
        continuation = None
        if candidate is None:
            assert action == ["no-comparable-epoch"] and selection is None
        else:
            assert selection["epoch"] == candidate
            if candidate in ("z39", "z29"):
                assert action == ["already-registered", candidate, selection["projected_job"]]
            else:
                assert action[:3] == ["register", candidate, "81"]
                continuation, _, _ = registration(case.base, "98", "10", "l12-z29", action[2],
                                                  "l13-" + candidate, action[3], target=candidate)
                assert continuation == ["advance-resolution", "81", "401", "402", action[3]]
        return dict(first_eligible=candidate, action=action, continuation=continuation)
    finally:
        case.doCleanups()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps([check(c) for c in (*SCIENCE_EPOCHS[1:], None)], indent=2))
