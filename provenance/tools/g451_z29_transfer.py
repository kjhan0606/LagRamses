"""Check the single permitted G451 controller transition against immutable z39 receipts."""
import json
import re

from g451_first_rar_observer import job_id, receipt

ORIGINAL = "e7331a8325078fe6eef3141507d146ec789888ad"
EXPANDED = "2666abff7912249693b7edc988eb4acca9787401"
FIRST_WATCH = "1f1bae12226062ac0e4dee6b3ed6d0088e05d835"
OLD = ("1923829", "1923830", "1923832", "1923924")
WRITERS = {"l": "1923828", "q": "1913546"}


def check_transfer(base, evidence, previous, watch, revision, *, pair=None):
    """Only the four pending z29 registrations can change. Neither writer can change."""
    root = base/"analysis"
    _, prior = receipt(root/"g451_stellar_watch_1923742", evidence, "G451_STELLAR_WATCH_VERIFIED z39")
    audit = json.loads(prior("audit.json"))
    if (previous != "1923742" or prior("revision.txt").strip() != FIRST_WATCH
            or audit["stage"] != "z39" or audit["pair"] != "1923299" or audit["pair_revision"] != ORIGINAL
            or audit["writers"] != {"l": "1913267", "q": "1910324"}
            or audit["next"] != dict(stage="z29", pair=OLD[0], **WRITERS)
            or prior("next.txt").split() != ["z29", OLD[0], OLD[2]]):
        raise ValueError("Different predecessor of the G451 z29 handoff")
    _, product = receipt(root/"g451_z29_transfer_1923829", evidence, "G451_Z29_TRANSFER_VERIFIED")
    record = json.loads(product("transfer.json"))
    ids = [job_id(record["jobs"][j]) for j in OLD]
    if (len(set(ids)) != 4 or set(ids).intersection((*OLD, previous, "1923299", *WRITERS.values()))
            or ids[2] != job_id(watch) or (pair is not None and ids[0] != job_id(pair))
            or not re.fullmatch("[0-9a-f]{40}", revision) or revision == FIRST_WATCH
            or record != dict(parent=previous, writers=WRITERS, controller=EXPANDED,
                              observer=revision, jobs=dict(zip(OLD, ids)),
                              afterok={ids[0]:list(WRITERS.values()), ids[1]:[ids[0]],
                                       ids[2]:[ids[0]], ids[3]:[ids[2]]})):
        raise ValueError("Unverified controller or observer at redshift 29")
    return ids[0]
