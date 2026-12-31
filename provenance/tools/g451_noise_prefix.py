"""Compare the original and L13-geometry G451 white noise through level 12."""
import json
import math
from pathlib import Path
import re
import struct
import sys

import numpy as np

from zoom_target_grids import relink


def build(parent):
    main = (parent / "source/src/main.cc").read_text()
    anchor = "rh_TF.output_log();"
    assert main.count(anchor) == 1
    main = main.replace(anchor, anchor + r"""
    const unsigned phase_base = cf.getValue<unsigned>("setup", "levelmin");
    const int phase_shift[] = {cf.getValue<int>("setup", "shift_x"),
                               cf.getValue<int>("setup", "shift_y"),
                               cf.getValue<int>("setup", "shift_z")};
    for (unsigned phase_level = phase_base; phase_level <= rh_TF.levelmax(); ++phase_level)
    {
        const bool base_patch = phase_level == phase_base;
        const int scale = 1 << (phase_level - phase_base);
        int dims[3], origin[3];
        for (int d = 0; d < 3; ++d)
        {
            dims[d] = (base_patch ? 1 : 2) * rh_TF.size(phase_level, d);
            origin[d] = (int)rh_TF.offset_abs(phase_level, d) - scale * phase_shift[d]
                        - (base_patch ? 0 : dims[d] / 4);
        }
        LOGUSER("RAR_PHASE_GRID %u %d %d %d %d %d %d", phase_level,
                origin[0], origin[1], origin[2], dims[0], dims[1], dims[2]);
    }
    if (rh_TF.levelmax() == 12)
    {
        LOGUSER("RAR_PHASE_REFERENCE_GEOMETRY");
#ifdef USE_MPI
        MPI_Finalize();
#endif
        return EXIT_SUCCESS;
    }
    rand_gen rand( cf, rh_TF, the_transfer_function_plugin );
    LOGUSER("RAR_NOISE_PREFIX_COMPLETE");
#ifdef USE_MPI
    MPI_Finalize();
#endif
    return EXIT_SUCCESS;
""")
    # The audit generates its prefix before the output plugin is constructed.
    declaration = "rand_gen rand( cf, rh_TF, the_transfer_function_plugin );"
    assert main.count(declaration) == 2
    before, original = main.rsplit(declaration, 1)
    main = before + original
    rng = (parent / "source/src/random.cc").read_text()
    anchor = "levelmax_ = prefh_->levelmax();"
    assert rng.count(anchor) == 1
    rng = rng.replace(anchor, anchor + "\n\tif (levelmax_ > 12) levelmax_ = 12;")
    main_file, rng_file = Path("noise_main.cc"), Path("noise_random.cc")
    main_file.write_text(main)
    rng_file.write_text(rng)
    relink(parent, Path("native_noise_prefix"), {"main": main_file, "random": rng_file})


def grid(path, marker, last):
    text = path.read_text()
    assert marker in text
    rows = re.findall(r"RAR_PHASE_GRID ((?:-?\d+ ?){7})", text)
    numbers = [list(map(int, row.split())) for row in rows]
    assert [row[0] for row in numbers] == list(range(8, last + 1))
    return {
        row[0]: (np.array(row[1:4]), tuple(row[4:])) for row in numbers
    }


def field(path, shape):
    with path.open("rb") as stream:
        assert struct.unpack("<3i", stream.read(12)) == shape
    assert path.stat().st_size == 12 + 8 * math.prod(shape)
    return np.memmap(path, dtype="<f8", mode="r", offset=12, shape=shape)


def compare(path_l, path_r, geom_l, geom_r, level):
    a0, a_shape = geom_l
    b0, b_shape = geom_r
    a = field(path_l, a_shape)
    b = field(path_r, b_shape)
    # The coordinate shift is the same in both decks. Work on the
    # common coordinates in the unwrapped intervals of the two patches.
    assert np.all(np.abs(a0 - b0) < (1 << level) // 2)
    lo = np.maximum(a0, b0)
    hi = np.minimum(a0 + a_shape, b0 + b_shape)
    assert np.all(hi > lo)
    ashift, bshift = lo - a0, lo - b0
    size = hi - lo
    count = math.prod(size.tolist())
    x2 = y2 = xy = error2 = maximum = 0.0
    equal = 0
    for start in range(0, size[0], 4):
        stop = min(start + 4, size[0])
        left = np.asarray(a[ashift[0] + start:ashift[0] + stop,
                            ashift[1]:ashift[1] + size[1], ashift[2]:ashift[2] + size[2]]).ravel()
        right = np.asarray(b[bshift[0] + start:bshift[0] + stop,
                             bshift[1]:bshift[1] + size[1], bshift[2]:bshift[2] + size[2]]).ravel()
        diff = left - right
        x2 += np.dot(left, left)
        y2 += np.dot(right, right)
        xy += np.dot(left, right)
        error2 += np.dot(diff, diff)
        equal += np.count_nonzero(left == right)
        maximum = max(maximum, float(np.max(np.abs(diff))))
    assert x2 > 0 and y2 > 0
    return dict(reference_shape=a_shape, candidate_shape=b_shape,
                reference_origin=a0.tolist(), candidate_origin=b0.tolist(), shared_cells=count,
                identical_cells=int(equal), maximum_absolute_change=maximum,
                relative_l2=float(math.sqrt(error2 / x2)), cosine=float(xy / math.sqrt(x2 * y2)))


def verify(reference):
    geom_l = grid(Path("reference/music.conf_log.txt"), "RAR_PHASE_REFERENCE_GEOMETRY", 12)
    geom_r = grid(Path("candidate/music.conf_log.txt"), "RAR_NOISE_PREFIX_COMPLETE", 13)
    rows = {}
    for level in range(8, 13):
        name = f"wnoise_{level:04d}.bin"
        rows[level] = compare(reference / name, Path("candidate") / name,
                              geom_l[level], geom_r[level], level)
    assert not Path("candidate/wnoise_0013.bin").exists()
    assert not Path("candidate/ics").exists()
    return rows


if __name__ == "__main__":
    assert __debug__
    mode, path = sys.argv[1:]
    if mode == "build":
        build(Path(path))
    elif mode == "verify":
        print(json.dumps(verify(Path(path)), indent=2, allow_nan=False))
    else:
        raise ValueError(mode)
