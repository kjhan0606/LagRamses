"""Seed an advected refinement-level tag on each initialized GRAFIC level."""

import argparse
from pathlib import Path

from lcdm_g434_metal_layout import uniform_files


def stage_level(folder, level):
    # Children in an existing refined cell have tags at least one level
    # higher. Their mass-weighted parent tag exceeds the half-level threshold.
    # A leaf has its own level as its initial tag. Gas mass still controls
    # refinement above the finest tagged level.
    if not 0 < level < 128:
        raise ValueError(f"Invalid zoom tracer level {level}")
    uniform_files(folder, {13: level / 128})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("levelmin", type=int)
    parser.add_argument("levelmax", type=int)
    args = parser.parse_args()
    for level in range(args.levelmin, args.levelmax + 1):
        stage_level(args.root / f"ic{level}", level)
