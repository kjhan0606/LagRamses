"""Check the registered target coordinates and both z=99 MUSIC configurations."""
from configparser import ConfigParser
import csv
from pathlib import Path
import sys
target = sys.argv[1]
with open("targets.csv") as stream:
    entry, = (r for r in csv.DictReader(stream) if "g"+r["group"] == target)
assert entry["engineering_shortlist"] == "True"
points = [tuple(map(float, line.split())) for line in Path("points.txt").read_text().splitlines()
          if line.strip() and not line.lstrip().startswith("#")]
assert len(points) == len(set(points)) == int(entry["traced"])
assert all(len(p)==3 and all(0<=x<1 and abs(x*256 % 1-.5)<1e-8 for x in p) for p in points)
configs = []
for branch in ("l","q"):
    c = ConfigParser()
    c.read(f"{branch}/music.conf")
    assert c.getfloat("setup","zstart")==99 and c.getint("setup","levelmax")==12
    assert c.getboolean("random","restart") == (branch=="q")
    assert c.getboolean("setup","baryons") == (branch=="l")
    assert c.getboolean("output","grafic_gas_only",fallback=False) == (branch=="q")
    assert Path(c["cosmology"]["transfer_file"]).is_file()
    configs.append(c)
for section in ("setup","random"):
    for key in set(configs[0][section]) | set(configs[1][section]):
        if key in ("restart","baryons","force_pnorm","vfact_scale"):
            continue
        assert configs[0][section][key] == configs[1][section][key], key
if target in ("g487","g503"):
    center, extent = [[float(x) for x in configs[0]["setup"][key].split(",")]
                      for key in ("ref_center","ref_extent")]
    for point in points:
        for x,c,w in zip(point,center,extent):
            assert abs((x-c+.5)%1-.5)+.5/256+4/4096 <= w/2
print(target, len(points), "registered parent cells")
