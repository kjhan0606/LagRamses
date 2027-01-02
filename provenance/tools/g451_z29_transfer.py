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


# This controller knows how to verify the additional QUMOND checkpoint.
BRIDGE = "709e4db339ca0f54c446da516d87cd40e2a56013"
Z29_OBSERVER = "d7d13fe0556f3064308ebe61ff93b5d6732ad17b"


def bridge_pair(base, evidence, previous, watch, revision, pair):
    """Follow one changed writer, with the original z29 and LCDM data fixed."""
    from g451_first_rar_observer import read_small
    root = base/"analysis"
    _, prior = receipt(root/"g451_stellar_watch_1924299", evidence, "G451_STELLAR_WATCH_VERIFIED z29")
    old = json.loads(prior("audit.json"))
    if (previous != "1924299" or prior("revision.txt").strip() != Z29_OBSERVER
            or old["stage"] != "z29" or old["pair"] != "1924292" or old["pair_revision"] != EXPANDED
            or old["writers"] != WRITERS or prior("next.txt").split() != ["z24", "1927800", "1927801"]
            or old["next"] != dict(stage="z24", pair="1927800", l="1927798", q="1927799")
            or not re.fullmatch("[a-f0-9]{40}", revision) or revision == Z29_OBSERVER):
        raise ValueError("Different z29 stellar predecessor")
    claim = root/f"g451_stellar_watch_pair_{job_id(pair)}"
    if (claim.is_symlink() or read_small(claim/"parent.txt", evidence).strip() != previous
            or read_small(claim/"job.txt", evidence).strip() != job_id(watch)):
        raise ValueError("Missing z24 replacement registration")
    _, get = receipt(root/f"g451_pair_update_{pair}", evidence, "G451_PAIR_VERIFIED z24")
    runs = base/"runs"
    stage, left, right = get("snapshots.txt").split()
    match = re.fullmatch(re.escape(str(runs)) + r"/g451_z24_q_([1-9][0-9]*)/output_00008/data_00008.h5", right)
    if (stage != "z24" or get("revision.txt").strip() != BRIDGE or not match
            or left != str(runs/"g451_z24_l_1927798/output_00007/data_00007.h5")):
        raise ValueError("Wrong z24 writers or controller")
    q = job_id(match.group(1))
    ids = {q, pair, watch}
    if len(ids) != 3 or ids.intersection(("1927798","1927799","1927800","1927801",previous)):
        raise ValueError("Reused z24 job")
    _, product = receipt(runs/f"g451_z24_q_{q}", evidence, "G451_Z24_VERIFIED q")
    policy = json.loads(product("policy.json"))
    if (product("revision.txt").strip() != BRIDGE or policy["route"] != "q24step1055"
            or policy["bridge_writer"] != 1927799 or policy["start_step"] != 1055
            or policy["input_number"] != 7 or policy["output_number"] != 8):
        raise ValueError("Unexpected QUMOND restart")
    return dict(stage=stage, pair=pair, l="1927798", q=q)
