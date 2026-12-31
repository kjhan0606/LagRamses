"""Stage and audit a native GRAFIC reader run at the L12 IC cutoff."""
from contextlib import ExitStack
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

from check_grafic_zoom_reader import HEADER
from check_qumond_cosmo_step import records
from g451_grafic_cutoff import CDM, GAS, zero_refinement_mask
from lcdm_g434_metal_layout import uniform_files
from lcdm_g434_music_replay import open_field


def stage_archive(source, model):
    generated = []
    tracer = "ic_pvar_00013" if model == "l" else "ic_pvar_00014"
    for level in range(8, 13):
        original = source / f"level_{level:03d}"
        folder = Path(f"ic{level}")
        folder.mkdir()
        for name in (*GAS, *(CDM if model == "l" else ())):
            dest = tracer if name == "ic_pvar_00001" else name
            (folder / dest).symlink_to((original / name).resolve(strict=True))
        mask = folder / "ic_refmap"
        if level == 12:
            zero_refinement_mask(original / "ic_refmap", mask)
            generated.append(mask)
        else:
            mask.symlink_to((original / "ic_refmap").resolve(strict=True))
        fractions = {1: 0., 2: .76, 3: .24}
        if model == "q":
            fractions[13] = level / 128.
        uniform_files(folder, fractions)
        generated.extend(folder / f"ic_pvar_{slot:05d}" for slot in fractions)
    Path("archive_fields.txt").write_text("".join(f"{path}\n" for path in generated))


def stage_g451(cutoff, hydro):
    for level in range(8, 12):
        folder = Path(f"ic{level}")
        folder.symlink_to((hydro / folder).resolve(strict=True), target_is_directory=True)
    folder = Path("ic12")
    folder.mkdir()
    for field in (hydro / folder).glob("ic_*"):
        source = cutoff / folder / field.name if field.name == "ic_refmap" else field
        (folder / field.name).symlink_to(source.resolve(strict=True))


def prepare(path, model):
    text = path.read_text()
    fields = {
        "nstepmax": "1",
        "noutput": "1",
        "aout": "1.1",
        "tout": "1.0d100",
        "foutput": "1000000000",
        "fbackup": "1000000000",
    }
    for key, value in fields.items():
        text, count = re.subn(rf"^[ \t]*{key}[ \t]*=.*$", f" {key}={value}", text, flags=re.M)
        assert count == 1, key
    assert re.findall(r"^\s*initfile\((\d+)\)=['\"]ic(\d+)['\"]", text, re.M) == [
        (str(index), str(level)) for index, level in enumerate(range(8, 13), start=1)
    ]
    entries = [row.strip() for row in text.lower().splitlines()]
    for entry in ("nrestart=0", "hydro=.true.", "pic=.true.", "poisson=.true.",
                  "cooling=.true.", "metal=.true.", "sink=.true.", "smbh=.true.",
                  "agn=.true.", "rt=.false.", "radiation_transport='none'",
                  "dust_mass_enabled=.false.", "use_fftw=.true.",
                  "abort_on_mg_nonconvergence=.true.", "levelmin=8", "levelmax=20"):
        assert entries.count(entry) == 1, entry
    assert entries.count("use_mond=" + (".true." if model == "q" else ".false.")) == 1
    assert entries.count("ivar_refine=" + ("0" if model == "q" else "18")) == 1
    for level in range(8, 13):
        folder = Path(f"ic{level}")
        composition = [f"ic_pvar_{slot:05d}" for slot in ([1, 2, 3, 13, 14] if model == "q" else [1, 2, 3, 13])]
        assert all((folder / name).is_file() for name in (*GAS, "ic_refmap", *composition))
        if model == "l":
            assert all((folder / name).is_file() for name in CDM)
    assert not Path("ic13").exists()
    Path("effective.nml").write_text(text)


def verify(model):
    log = Path("rank_0.log").read_text()
    assert log.count("IC/namelist omega_b consistent:") >= 5
    assert "Run completed" in log and re.search(r"\bMain step=\s*1\b", log)
    text = re.search(r"Initial mesh structure[ \t]*\n((?:[ \t]*Level[^\n]*\n)+)", log)
    if text is None:
        raise ValueError("Missing native initial mesh table")
    grids = {int(level): int(count) for level, count in
             re.findall(r"Level\s+(\d+)\s+has\s+(\d+) grids", text[1])}
    assert sorted(grids) == list(range(1, 13)), grids

    slot, width, prefix = (18, 33, "before_agn") if model == "l" else (19, 34, "before_native_return")
    normalized = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", log)
    initial = records(normalized, "RAR_GLOBAL_INVENTORY_V1" + prefix, width)[0]
    assert np.isfinite(initial).all() and initial[0] == 0 and initial[2] == slot
    with ExitStack() as stack:
        _, header, _ = open_field(stack, Path("ic8/ic_deltab"))
    astart = HEADER.unpack(header)[7]
    assert math.isclose(astart, .01, rel_tol=1.e-6)
    # The QUMOND inventory is recorded after the first gas update.
    assert astart - 1.e-9 <= initial[1] <= (1.02 * astart)
    assert initial[3] > 0 and initial[7] > 0 and initial[slot + 2] > 0
    np.testing.assert_allclose(initial[[9, 10]] / initial[3], [.76, .24], atol=1.e-6, rtol=0)
    cdm_count, cdm_mass = initial[slot + 4:slot + 6]
    assert initial[slot + 6] == initial[-1] == 0
    assert initial[slot + 3] == 7 * sum(grids.values()) + 1
    result = dict(model=model, source_redshift=1 / astart - 1, initial_max_level=max(grids),
                  initial_octs=grids, initial_hydro_leaves=int(initial[slot + 3]),
                  inventory_scale_factor=initial[1], inventory_gas_mass_box=initial[3],
                  inventory_tagged_gas_mass_box=initial[slot + 2],
                  inventory_cdm_count=int(cdm_count), inventory_cdm_mass_box=cdm_mass)
    if model == "l":
        refmap_levels = [int(level) for level in re.findall(r"RAR_GRAFIC_INIT_REFMAP_V1\s+(\d+)\s+18\b", log)]
        assert refmap_levels == list(range(9, 13)), refmap_levels
        result["refmap_initialization_levels"] = refmap_levels
        assert cdm_count == int(cdm_count) and cdm_count > 0
        np.testing.assert_allclose(cdm_mass, 1 - .0493017 / .315, rtol=1.e-7)
        assert "FFT direct solve DONE" in log
    else:
        assert cdm_count == cdm_mass == 0
        pub = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
        assert len(pub) >= 2 and np.isfinite(pub).all() and np.all(pub[:, 9] > 0)
        assert np.max(abs(pub[:, 5:7])) <= 1.e-9 and np.max(abs(pub[:, 7])) <= 1.e-12
        result["max_relative_qumond_solver_residual"] = float(np.max(abs(pub[:, 5:7])))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    assert __debug__
    mode, model = sys.argv[1:3]
    assert model in ("l", "q")
    if mode == "prepare":
        prepare(Path(sys.argv[3]), model)
    elif mode == "stage_archive":
        stage_archive(Path(sys.argv[3]), model)
    elif mode == "stage_g451":
        stage_g451(Path(sys.argv[3]), Path(sys.argv[4]))
    elif mode == "verify":
        verify(model)
    else:
        raise ValueError(mode)
