"""Prepare phase-paired z=99 MUSIC decks and verify their native grid hierarchies."""
from configparser import ConfigParser
import csv
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys

import numpy as np
from dwarf_zoom_regions import geometry
from dwarf_enclosure import corners, covered


def config(path):
    cfg = ConfigParser(interpolation=None)
    cfg.optionxform = str
    with path.open() as stream:
        cfg.read_file(stream)
    return cfg


def relink(parent, executable, sources):
    builddir = parent / "build"
    flags = (builddir / "CMakeFiles/MUSIC.dir/flags.make").read_text()
    link = shlex.split((builddir / "CMakeFiles/MUSIC.dir/link.txt").read_text())
    assert link[link.index("-o") + 1] == "MUSIC"
    args = []
    for key in ("DEFINES", "INCLUDES", "FLAGS"):
        args.extend(shlex.split(re.search(rf"^CXX_{key} = (.*)$", flags, re.M)[1]))
    for component, source in sources.items():
        obj = f"CMakeFiles/MUSIC.dir/src/{component}.cc.o"
        assert link.count(obj) == 1
        compiled = source
        if source.suffix != ".o":
            compiled = source.with_suffix(".o")
            subprocess.run([link[0], *args, "-c", str(source), "-o", str(compiled)], check=True)
        link[link.index(obj)] = str(compiled.resolve())
    link[link.index("-o") + 1] = str(executable.resolve())
    subprocess.run(link, cwd=builddir, check=True)


def build(parent):
    src = (parent / "source/src/main.cc").read_text()
    anchor = "rh_TF.output_log();"
    assert src.count(anchor) == 1
    source = Path("geometry.cc")
    source.write_text(src.replace(anchor, anchor + """
    LOGUSER("RAR_GEOMETRY_COMPLETE");
#ifdef USE_MPI
    MPI_Finalize();
#endif
    return EXIT_SUCCESS;
"""))
    relink(parent, Path("native_geometry"), {"main": source})


def prepare(target_root, lcdm, qumond, *, boxed=False):
    with (target_root/"targets.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["engineering_shortlist"]=="True"]
    assert len(rows)==6
    for row in rows:
        gid = int(row["group"])
        cells = np.floor(np.loadtxt(target_root/row["anchor"]/f"points_g{gid}.txt")*256).astype(int)
        assert len(cells)==int(row["traced"])
        use_box = gid == 503 or (boxed and gid in (487, 1059))
        if use_box:
            # The fitted ellipsoid for this trace exceeds MUSIC's L9 half-box limit.
            unwrapped = (cells-cells[0]+128)%256-128+cells[0]
            pts = corners(unwrapped,4)
            lo, hi = pts.min(axis=0), pts.max(axis=0)
            center = (hi+lo)/2 % 1
            extent = hi-lo + 2./4096  # One extra fine cell at each face.
            assert np.all(extent < .5)
            delta = (pts-center+.5)%1-.5
            assert np.all(abs(delta) < extent/2)
            triple = lambda v: ", ".join(format(x,".17g") for x in v)
            patches = dict(region="box",ref_center=triple(center),ref_extent=triple(extent))
        else:
            shape, _, _ = geometry(cells,256,12)
            cf = ConfigParser()
            cf.read_string(shape)
            patches = dict(cf["setup"])
        for model, src, tf in (("l",lcdm/"g434/music.conf",lcdm/"200/transfer_z99.dat"),
                               ("q",qumond/"zoom/g434/music.conf",qumond/"transfer_z99.dat")):
            cfg = config(src)
            if gid==434 and model=="q":
                folder = Path("historical")
                folder.mkdir()
                cfg["cosmology"]["transfer_file"] = str(tf.resolve(strict=True))
                with (folder/"music.conf").open("x") as stream:
                    cfg.write(stream)
                setup = cfg["setup"]
                c = np.fromstring(setup["region_ellipsoid_center"],sep=",",dtype=np.float32).astype(float)
                m = np.stack([np.fromstring(setup[f"region_ellipsoid_matrix[{i}]"],sep=",",dtype=np.float32) for i in range(3)]).astype(float)
                counts = {str(b):int((~covered(cells,b,c,m)).sum()) for b in (0,4)}
                Path("historical_counts.json").write_text(json.dumps(counts)+"\n")
            if use_box:
                for key in list(cfg["setup"]):
                    if key.startswith("region_ellipsoid_"):
                        del cfg["setup"][key]
            cfg["setup"].update(patches)
            cfg["cosmology"]["transfer_file"] = str(tf.resolve(strict=True))
            cfg["setup"]["require_transfer_k_coverage"] = "yes"
            cfg["output"]["filename"] = "ics"
            cfg["random"]["restart"] = "yes" if model=="q" else "no"
            assert [cfg["random"].getint(f"seed[{i}]") for i in range(8,13)] == list(range(20261103,20261108))
            assert cfg["setup"].getint("zstart")==99 and cfg["setup"].getint("levelmax")==12
            p = Path(f"g{gid}",model)
            p.mkdir(parents=True)
            with (p/"music.conf").open("x") as stream:
                cfg.write(stream)
            if use_box:
                continue
            center = np.fromstring(cfg["setup"]["region_ellipsoid_center"],sep=",",dtype=np.float32)
            matrix = np.stack([np.fromstring(cfg["setup"][f"region_ellipsoid_matrix[{i}]"],sep=",",dtype=np.float32) for i in range(3)])
            assert covered(cells,0,center.astype(float),matrix.astype(float)).all()
            assert covered(cells,4,center.astype(float),matrix.astype(float)).all()


def grids(path, *, last=12):
    log = path.read_text()
    def triple(s):
        return tuple(map(int,s.split(",")))
    def section(s):
        rx = r"Level\s+(\d+)\s*:\s*offset = \(([^)]*)\).*?size = \(([^)]*)\)"
        out = [(int(i),triple(off),triple(size)) for i,off,size in re.findall(rx,s,re.S)]
        assert [row[0] for row in out]==list(range(8,last+1))
        return out
    p,t = log.split("Grid structure for Poisson solver:")[1].split("Grid structure for density convolution:")
    shift = triple(re.search(r"Domain shifted by\s*\(([^)]*)\)",p)[1])
    return dict(shift=shift, poisson=section(p), convolution=section(t.split("RAR_GEOMETRY_COMPLETE")[0].split("Computing white noise...")[0]))


def report(reference):
    out = {}
    for directory in sorted(Path(".").glob("g[0-9]*")):
        pair = []
        for model in ("l","q"):
            log = directory/model/"music.conf_log.txt"
            assert "RAR_GEOMETRY_COMPLETE" in log.read_text() and "GENERATING WHITE NOISE" not in (directory/model/"stdout.txt").read_text()
            pair.append(grids(log))
        assert pair[0]==pair[1]
        assert grids(Path("historical/music.conf_log.txt")) == grids(reference)
        out[directory.name] = pair[0]
    assert len(out)==6
    print(json.dumps(out,indent=2))


if __name__ == "__main__":
    mode = sys.argv[1]
    paths = list(map(Path, sys.argv[2:]))
    if mode == "prepare-boxes":
        prepare(*paths, boxed=True)
    else:
        {"build":build,"prepare":prepare,"report":report}[mode](*paths)
