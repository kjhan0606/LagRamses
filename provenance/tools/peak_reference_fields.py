"""Use calibrated MUSIC fields and preserve the pilot's chemistry and refinement tracers."""
from pathlib import Path
import sys
from lcdm_g434_metal_layout import uniform_files

branch, pilot, zoom = sys.argv[1:]
assert branch in ("q", "l")
fields = ["deltab", "velbx", "velby", "velbz", "refmap"]
if branch == "l":
    fields.extend(("poscx","poscy","poscz","velcx","velcy","velcz"))
for level in range(8,15):
    dst = Path(f"ic{level}")
    dst.mkdir()
    origin = Path(zoom)/branch/"ics"/f"level_{level:03d}"
    old = Path(pilot)/dst
    for name in fields:
        f = "ic_"+name
        (dst/f).symlink_to((origin/f).resolve(strict=True))
    for slot in (1,2,3,13):
        f = f"ic_pvar_{slot:05d}"
        (dst/f).symlink_to((old/f).resolve(strict=True))
    fractions = {1:0.,2:.76,3:.24}
    if branch=="q":
        fractions[13] = level/128
    else:
        assert (dst/"ic_pvar_00013").read_bytes()==(dst/"ic_refmap").read_bytes()
    uniform_files(dst,fractions,check=True)
    with (old/"ic_refmap").open("rb") as stream:
        header = stream.read(56)
    for f in dst.iterdir():
        with f.open("rb") as stream:
            assert stream.read(56)==header, f
    assert (dst/"ic_refmap").read_bytes()==(old/"ic_refmap").read_bytes()
