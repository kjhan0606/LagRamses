"""Stage a verified paired L13 or L14 pilot for the respective native GRAFIC readers."""
import json
from pathlib import Path
import sys

from lcdm_g434_metal_layout import stage, uniform_files

seed = Path(sys.argv[1])
model = sys.argv[2]
meta = json.loads((seed/"summary.json").read_text())
assert len(sys.argv) in (3,4,5)
site = sys.argv[4] if len(sys.argv)==5 else "l_PP"
assert meta["site"] == site and meta["original_xyz"] == {"l_PP":[210,232,191],"q_PP":[244,168,81]}[site]
last = int(sys.argv[3]) if len(sys.argv)>3 else 13
assert last in (13,14)
if site == "q_PP":
    assert last == 14
if last == 14:
    assert meta["radius_parent_cells"]==3 and meta["levels"]["14"]["inner_cells"]==33*64**3
levels = range(8,last+1)
assert set(map(int,meta["levels"])) == set(levels)
marked = {k:dict(marked_cells=v["marked"]) for k,v in meta["levels"].items()}
assert all(0 < p["marked_cells"] < 8**int(k) for k,p in marked.items())
assert marked[str(last)]["marked_cells"] == 8*marked[str(last-1)]["marked_cells"]
physical = (256**3-1)//7 + sum(marked[str(k)]["marked_cells"] for k in range(8,last))
assert physical < 40000000//2 and 1+7*physical < 256000000//2
extra = dict(finest_ic=last) if last==14 else {}
Path("registration.json").write_text(json.dumps(dict(levels=marked, physical_oct_estimate=physical, **extra)))
if model == "l":
    Path("matched.json").write_text(json.dumps(dict(marked,box_mpc_h=100., **extra)))
    selected = [line.replace("  l/", "  ") for line in (seed/"products.sha256").read_text().splitlines()
                if "  l/ics/level_" in line]
    Path("selected_inputs.sha256").write_text("\n".join(selected)+"\n")
    stage(Path.cwd(),seed/"l",primordial=True,levels=levels)
else:
    assert model == "q"
for level in levels:
    folder = Path(f"ic{level}")
    fractions = {1:0.,2:.76,3:.24}
    if model=="q":
        folder.mkdir()
        for key in ("deltab","velbx","velby","velbz","refmap"):
            f = f"ic_{key}"
            (folder/f).symlink_to((seed/"q/ics"/f"level_{level:03d}"/f).resolve(strict=True))
        fractions[13] = level/128.
        uniform_files(folder,fractions)
    else:
        uniform_files(folder,{1:0.})
    uniform_files(folder,fractions,check=True)
