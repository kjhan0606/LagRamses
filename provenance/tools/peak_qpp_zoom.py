"""Move the calibrated compact patch to the registered q_PP centre."""
import csv
import json
from pathlib import Path
import sys

from peak_reference_zoom import config


def prepare():
    with open("pilot.tsv") as stream:
        pilot, = [r for r in csv.DictReader(stream, delimiter="\t") if r["sample_signs"]=="q_PP"]
    assert [int(pilot["i"+k]) for k in "xyz"] == [244,168,81]
    centre = ", ".join(pilot[k+"_box"] for k in "xyz")
    prior = json.loads(Path("prior/summary.json").read_text())
    assert prior["site"] == "q_PP" and prior["original_xyz"] == [244,168,81]
    for b in "ql":
        cfg = config(f"template/{b}.conf")
        old = config(f"prior/{b}/work/music.conf")
        parent = config(f"parent/{b}/work/music.conf")
        assert cfg["cosmology"] == old["cosmology"] == parent["cosmology"]
        assert cfg["output"] == old["output"] == parent["output"]
        assert cfg["setup"]["levelmax"] == "14"
        assert cfg["setup"]["levelmin"] == "8"
        for key in ("force_pnorm","vfact_scale"):
            assert cfg["setup"][key] == parent["setup"][key]
        key = "region_ellipsoid_center"
        assert old["setup"][key] == centre
        cfg["setup"][key] = centre
        for i in range(3):
            key = f"region_ellipsoid_matrix[{i}]"
            assert [float(x) for x in cfg["setup"][key].split(",")] == [
                4*float(x) for x in old["setup"][key].split(",")]
        assert cfg["random"]["seed[8]"] == old["random"]["seed[8]"] == "../../parent/wnoise_0008.bin"
        for level in range(9,15):
            key = f"seed[{level}]"
            seed = 20261154 + level-9
            assert int(cfg["random"][key])+50 == seed
            if level <= 10:
                assert seed == int(old["random"][key])
            cfg["random"][key] = str(seed)
        with Path(b,"work/music.conf").open("x") as stream:
            cfg.write(stream)
    q, l = [config(f"{b}/work/music.conf") for b in "ql"]
    assert q["random"]==l["random"] and q["output"]["grafic_gas_only"]=="yes"
    assert l["output"]["grafic_gas_only"]=="no"


def compare():
    data = json.loads(Path("summary.json").read_text())
    assert data["site"]=="q_PP" and data["original_xyz"]==[244,168,81]
    # The selected cell can be on either side of the box midpoint.
    assert all(abs(c-.5)==.5/256 for c in data["shifted_box"])
    assert data["levels"]["14"]["inner_cells"] == 8650752
    assert data["levels"]["14"]["stencil_layers_checked"] == 1
    assert sum(len(level[b]) for level in data["levels"].values() for b in "ql")==98
    rms = {b:{field:d["relative_rms"] for field,d in data["levels"]["8"][b].items()} for b in "ql"}
    print(json.dumps(rms,indent=2,allow_nan=False))


if __name__=="__main__":
    {"prepare":prepare, "compare":compare}[sys.argv[1]]()
