"""Use the archived dense sink fixture with nonzero initial stellar metallicity."""
import json
from pathlib import Path
import sys

from check_grafic_zoom_reader import HEADER


def stage(seed, stellar, output):
    slots = ("ic_pvar_00001", "ic_pvar_00002", "ic_pvar_00003", "ic_pvar_00006")
    for level in (3, 4, 5):
        name = f"ic{level}"
        dest = output / name
        dest.mkdir()
        for field in sorted((seed / name).glob("ic_*")):
            if field.name not in slots:
                (dest / field.name).symlink_to(field)
                continue
            # Preserve the late-time GRAFIC header and replace only the
            # chemical abundances with the verified enrichment fixture.
            native = field.read_bytes()
            metals = (stellar / name / field.name).read_bytes()
            nh = HEADER.unpack(native[4:52])
            mh = HEADER.unpack(metals[4:52])
            if nh[:7] != mh[:7] or nh[8:] != mh[8:] or len(native) != len(metals):
                raise ValueError(f"Mismatched GRAFIC chemistry fields in {name}")
            (dest / field.name).write_bytes(native[:56] + metals[56:])
    return {"gas_and_sink_fixture": str(seed), "stellar_abundances": str(stellar), "fields_replaced": slots}


if __name__ == "__main__":
    print(json.dumps(stage(*map(Path, sys.argv[1:])), indent=2))
