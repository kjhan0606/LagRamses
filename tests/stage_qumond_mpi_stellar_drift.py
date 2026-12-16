"""Add a uniform y velocity to the archived periodic stellar test."""
import json
from pathlib import Path
import sys

import numpy as np

from check_grafic_zoom_reader import HEADER, record


def stage(fixture, target):
    """Keep the original geometry, temperature, composition and x/z velocities."""
    drift_kms = 32000.
    for level in (3, 4, 5):
        source_dir = fixture / f"ic{level}"
        run_dir = target / f"ic{level}"
        run_dir.mkdir()
        for source in sorted(source_dir.iterdir()):
            if source.name != "ic_velby":
                (run_dir / source.name).symlink_to(source)
        n = 2**level
        source = source_dir / "ic_velby"
        raw = source.read_bytes()
        width = 4 * n * n
        header = HEADER.unpack(raw[4:52])
        if header[:3] != (n, n, n) or len(raw) != 56 + n * (width + 8):
            raise ValueError(f"Unexpected GRAFIC velocity layout in {source}")
        with (run_dir / source.name).open("xb") as handle:
            handle.write(raw[:56])
            for offset in range(56, len(raw), width + 8):
                plane = np.frombuffer(raw, dtype="<f4", count=n*n, offset=offset+4)
                if raw[offset:offset+width+8] != record(plane.tobytes()) or not np.isfinite(plane).all():
                    raise ValueError(f"Invalid GRAFIC velocity plane in {source}")
                shifted = np.asarray(plane + drift_kms, dtype="<f4")
                handle.write(record(shifted.tobytes()))
    return {"uniform_y_offset_km_s": drift_kms, "levels": [3, 4, 5]}


if __name__ == "__main__":
    print(json.dumps(stage(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
