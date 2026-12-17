"""Audit the read-only LLF gravity-work diagnostics from a fixed parent replay."""
import argparse
import json
import math
import re
from pathlib import Path

MARKER = 'RAR_QUMOND_WORK_SHADOW_V1'
CELL = 'RAR_QUMOND_WORK_SHADOW_CELL_V1'
SCHEDULER_CANCEL = re.compile(
    r'slurmstepd-[A-Za-z0-9_.-]+: error: \*\*\* STEP [0-9]+\.[0-9]+ ON \S+ CANCELLED AT .+ \*\*\*'
)


def measure(root, mode, exit_code, start, steps):
    rows = {}
    cells = []
    expected_ranks = set(range(1, 17))
    logs = [root/f'rank_{rank}.log' for rank in range(16)]
    expected_abort = False
    unrelated_failure = False
    mpi_abort = False
    scheduler_cancellations = []
    for log in logs:
        for line in log.read_text(errors='replace').splitlines():
            if MARKER in line:
                values = line.split(MARKER, 1)[1].split()
                if len(values) != 15:
                    raise ValueError('Malformed work-shadow summary')
                step, level, rank, negative_flux, negative_split, recovered, floor, invalid = map(int, values[:8])
                minimum0, minimumf, minimums, vx, vy, vz, dtdx = map(float, values[8:])
                if (rank not in expected_ranks or level != 8 or not start <= step < start+steps or
                        min(negative_flux, negative_split, recovered, floor, invalid) < 0 or
                        recovered > negative_flux or invalid or not all(map(math.isfinite, [minimum0, minimumf,
                                                                                         minimums, vx, vy, vz, dtdx]))):
                    raise ValueError('Invalid work-shadow summary')
                key = (step, rank)
                if key in rows:
                    raise ValueError('Duplicate work-shadow summary')
                rows[key] = dict(negative_flux=negative_flux, negative_split=negative_split,
                                 recovered=recovered, floor=floor, minimum0=minimum0,
                                 minimumf=minimumf, minimums=minimums, speeds=[vx, vy, vz], dtdx=dtdx)
            if CELL in line:
                values = line.split(CELL, 1)[1].split()
                if len(values) != 16:
                    raise ValueError('Malformed work-shadow cell')
                step, level, rank, index = map(int, values[:4])
                data = list(map(float, values[4:]))
                if not all(map(math.isfinite, data)):
                    raise ValueError('Invalid work-shadow cell')
                cells.append(dict(step=step, level=level, rank=rank, cell=index,
                                  rho0=data[0], rhof=data[1], e0=data[2], ef=data[3], es=data[4], work0=data[5],
                                  floor_energy=data[6], energy0=data[7], energyf=data[8], impulse=data[9:]))
            if 'nonpositive raw evolving gas internal energy' in line:
                expected_abort = True
            if 'application called MPI_Abort' in line:
                mpi_abort = True
            if any(marker in line.lower() for marker in ('error:', 'fatal:', 'failed to converge',
                                                          'did not converge', 'nan/inf detected')):
                if SCHEDULER_CANCEL.fullmatch(line.strip()):
                    scheduler_cancellations.append(line.strip())
                elif 'nonpositive raw evolving gas internal energy' not in line:
                    unrelated_failure = True
    if scheduler_cancellations and not (mode == 'replay' and exit_code and expected_abort and mpi_abort):
        unrelated_failure = True
    if not rows or unrelated_failure:
        raise ValueError('Missing diagnostic or unrelated numerical failure')
    summaries = []
    for step in sorted({key[0] for key in rows}):
        group = {rank: rows[step, rank] for rank in expected_ranks if (step, rank) in rows}
        values = tuple(group.values())
        complete = set(group) == expected_ranks
        if not complete and (exit_code == 0 or step != max(key[0] for key in rows)):
            raise ValueError('Incomplete rank coverage before terminal step')
        if min(row['dtdx'] for row in values) != max(row['dtdx'] for row in values):
            raise ValueError('Different rank timestep ratios')
        cfl_upper = values[0]['dtdx']*sum(max(row['speeds'][axis] for row in values) for axis in range(3))
        summaries.append(dict(step=step, ranks=len(group), complete=complete,
                              negative_flux=sum(row['negative_flux'] for row in values),
                              negative_split=sum(row['negative_split'] for row in values),
                              recovered=sum(row['recovered'] for row in values),
                              floor=sum(row['floor'] for row in values),
                              minimum0=min(row['minimum0'] for row in values),
                              minimumf=min(row['minimumf'] for row in values),
                              minimums=min(row['minimums'] for row in values),
                              global_kicked_cfl_upper_bound=cfl_upper if complete else None))
    if mode == 'gate':
        if exit_code or expected_abort or len(summaries) != steps or any(
                row['negative_flux'] or row['minimum0'] <= 0 for row in summaries):
            raise ValueError('The short z49 diagnostic gate failed')
    elif exit_code and not expected_abort:
        raise ValueError('Replay stopped for an unclassified reason')
    status = 'native_negative_energy_reproduced' if expected_abort else 'completed_without_native_negative_energy'
    return dict(mode=mode, status=status, native_exit_code=exit_code, mpi_abort_observed=mpi_abort,
                scheduler_cancellations=scheduler_cancellations, steps=summaries, sampled_cells=cells)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('mode', choices=('gate', 'replay'))
    p.add_argument('exit_code', type=int)
    p.add_argument('start', type=int)
    p.add_argument('steps', type=int)
    args = p.parse_args()
    print(json.dumps(measure(args.root, args.mode, args.exit_code, args.start, args.steps), indent=2, allow_nan=False))
