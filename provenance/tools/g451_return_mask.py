"""Measure how stellar gas return changes the two G451 passive scalars."""
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import sys

CASES = {
    "lcdm": ("g451_stellar_lcdm_1919421", "g451_stellar_lcdm_i8BBWQuW", 18, 8,
             {"continuous": 212, "resume": 175}, "G451_STELLAR_LCDM_VERIFIED"),
    "qumond": ("g451_stellar_evolution_1919398", "g451_stellar_evolution_ttypcm87", 19, 4,
               {"continuous": 228, "reference": 180}, "G451_STELLAR_EVOLUTION_VERIFIED"),
    "qumond_rows": ("peak_q_replay_1792270", "peak_q_replay_SbHphePJ", 19, 4,
                    {"trial": 287}, "REVERSE_REPLAY_VERIFIED"),
}


def require(condition, description):
    if not condition:
        raise ValueError(description)


def deposits(text, rank, nvar):
    """Intel list-directed writes may wrap across several records."""
    for event in text.split("RAR_STELLAR_COMMIT_V1")[1:]:
        width = 10 + nvar
        fields = event.split(None, width)
        values = [float(re.sub(r"(?<=\d)([-+]\d{3})$", r"E\1", word.replace("D", "E")))
                  for word in fields[:width]]
        require(len(values) == width and all(map(math.isfinite, values)) and values[0] == rank,
                "Truncated or foreign stellar deposit")
        # Columns 7 and 11 are extensive stellar loss and gas gain in code units.
        require(values[5] > 0 and values[7] > 0 and values[10] >= 0 and
                math.isclose(values[6], values[10], rel_tol=1.e-8, abs_tol=1.e-18),
                "Inconsistent stellar and gas mass")
        yield values


def summary(rows, nvar, expected):
    require(len(rows) == expected, "Unexpected stellar update count")
    returned = math.fsum(r[10] for r in rows)
    require(returned > 0, "No stellar gas return")
    result = dict(updates=len(rows), positive_gas_updates=sum(r[10] > 0 for r in rows),
                  returned_code_mass=returned, stellar_debit_code_mass=math.fsum(r[6] for r in rows),
                  returned_msun=math.fsum(r[10]*r[7] for r in rows),
                  metal_code_mass=math.fsum(r[15] for r in rows))
    for name, slot in [("birth_mask", nvar)] + ([("level_tag", 18)] if nvar == 19 else []):
        delta = [r[9+slot] for r in rows]
        result[name] = dict(slot=slot, changes=sum(x != 0. for x in delta),
                            net=math.fsum(delta), absolute=math.fsum(map(abs, delta)),
                            net_per_returned_mass=math.fsum(delta)/returned)
    return result


def exact_rows(text, rank):
    """Only use the pre-exchange operands for a local, identified receiver."""
    owners = {}
    for line in text.splitlines():
        if line.startswith("RAR_MPI_SSP_ID_V1 "):
            task, level, _, cell, star, step, owner, _ = map(int, line.split()[1:9])
            key = (star, step, cell)
            require(task == rank and key not in owners, "Ambiguous ownership")
            owners[key] = (owner, level)
    seen = set()
    for line in text.splitlines():
        if not line.startswith("RAR_RETURN_ROW_V1 "):
            continue
        fields = line.split()
        task, star, step, cell = map(int, fields[1:5])
        key = (star, step, cell)
        require(len(fields) == 64 and task == rank and key not in seen and key in owners,
                "Missing or duplicated return operands")
        seen.add(key)
        owner, level = owners[key]
        require(owner == task, "A virtual contribution does not give a local gas fraction")
        values = struct.unpack(">59d", bytes.fromhex("".join(fields[5:])))
        volume, scale = values[:2]
        before, delta, after = values[2:21], values[21:40], values[40:]
        require(all(map(math.isfinite, values)) and volume > 0 and scale > 0 and
                all(a+b == c for a,b,c in zip(before,delta,after,strict=True)), "Invalid update")
        require(before[0] > 0 and after[0] >= before[0], "Invalid gas density")
        old, new = (state[18]/state[0] for state in (before, after))
        require(min(old, new) >= -1.e-7 and max(old, new) <= 1.0000001, "Invalid mask")
        yield dict(rank=rank, star=star, step=step, cell=cell, level=level,
                   returned_code_mass=(after[0]-before[0])*volume,
                   mask_before=old, mask_after=new, mask_drop=old-new,
                   level_before=128*before[17]/before[0], level_after=128*after[17]/after[0],
                   drops_below_cut=old > .5 >= new, rises_above_cut=old <= .5 < new)


def verify(parent, manifest, name, evidence):
    raw = (parent/name).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    require(f"{digest}  {name}" in manifest, f"Digest mismatch for {name}")
    evidence[str(parent/name)] = digest
    return raw.decode(errors="replace")


def audit(archived, runs):
    data, evidence = {}, {}
    for case, (receipt, dirname, nvar, ranks, arms, marker) in CASES.items():
        root = runs/dirname
        def manifest(file):
            return (archived/receipt/file).read_text().splitlines()
        require((root/"COMPLETE").read_text().strip() == marker, "Unverified input run")
        log_manifest = manifest("logs.sha256" if case == "qumond_rows" else "artifacts.sha256")
        data[case] = {}
        for arm, needed in arms.items():
            deck = verify(root, manifest("inputs.sha256"), f"{arm}/effective.nml", evidence)
            for key, value in (("ivar_refine", 18 if nvar == 18 else 0), ("rar_birth_cut", "0.5")):
                require(re.search(rf"(?mi)^\s*{key}\s*=\s*{re.escape(str(value))}\s*$", deck), key)
            if nvar == 19:
                require(re.search(r"(?mi)^\s*rar_composite_birth\s*=\s*\.true\.\s*$", deck), "mask")
            logs = [verify(root, log_manifest, f"{arm}/rank_{r}.log", evidence) for r in range(ranks)]
            rows = [row for r,t in enumerate(logs, 1) for row in deposits(t,r,nvar)]
            data[case][arm] = summary(rows,nvar,needed)
            if case == "qumond_rows":
                local = [item for r,t in enumerate(logs, 1) for item in exact_rows(t,r)]
                require(len(local) == 29 and len({(e["star"], e["step"]) for e in local}) == 29
                        and math.isclose(math.fsum(e["returned_code_mass"] for e in local),
                                         data[case][arm]["returned_code_mass"], rel_tol=1.e-10),
                        "Local transactions do not reproduce the full mass return")
                data[case]["local"] = dict(rows=len(local), largest_drop=max(e["mask_drop"] for e in local),
                                           downward=sum(e["drops_below_cut"] for e in local),
                                           upward=sum(e["rises_above_cut"] for e in local),
                                           events=local)
    return dict(cases=data, inputs=evidence,
                scope="Separate small tests. Each restarted arm repeats part of the continuous run. "
                      "Only qumond_rows records local fractions. Threshold changes refer only to "
                      "the scalar inequality during a single deposit, not to subsequent star formation.")


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1]), Path(sys.argv[2])), allow_nan=False, indent=2))
