"""Check the two CPU build logs and recover the original cooling unit by inverse patches."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import tempfile

from lcdm_g434_build_parity import commands, check

COOL = "patch/cuRamses/cooling_fine.kjhan.f90"


def compare(logs):
    summary = check(logs[0], logs[1])
    del summary["reference_job"]
    if summary["normalized_sha256"]!="46a1381cd09ac3a5576a540ed65b3702002a99c0b1eeb3fe7cb6767ba9c570b9":
        raise ValueError("Pair differs from the Group 434 reference command set")
    for log in logs:
        objects, link = commands(log)
        for obj in ("cooling_fine.kjhan.o", "units.o", "amr_step.jaehyun.o", "sink_particle.kjhan.o",
                    "star_formation.kjhan.o", "stellar_ramses_runtime.o", "feedback.kjhan3.o",
                    "agn_feedback_deposition.o"):
            if obj not in link:
                raise ValueError("Missing linked physics object "+obj)
            args = objects[obj]
            required = {"-DNDIM=3","-DNVAR=18","-DNPRE=8","-DNENER=0","-DHDF5","-DUSE_FFTW",
                        "-DPHASE0_STELLAR_ENRICHMENT","-DSOLVER=hydro"}
            if required-set(args) or {a.split("=")[0] for a in args} & {"-DSNRT","-DUSE_CUDA","-DDUST_LIVE","-DRT"}:
                raise ValueError("Unexpected physics flags for "+obj)
        if "../"+COOL not in objects["cooling_fine.kjhan.o"]:
            raise ValueError("Incorrect cooling source")
    return summary


def verify_sources(root):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/COOL
        path.parent.mkdir(parents=True)
        path.write_bytes((root/"proper/source"/COOL).read_bytes())
        for patch, target in (("proper",root/"legacy/source"/COOL),("ledger",root/"original.f90")):
            subprocess.run(["git","apply","--reverse",str((root/(patch+".patch")).resolve())],
                           cwd=tmp,check=True)
            if path.read_bytes()!=target.read_bytes():
                raise ValueError("Unexpected source difference after reversing "+patch)
    return {name: hashlib.sha256((root/name/"source"/COOL).read_bytes()).hexdigest()
            for name in ("legacy","proper")}


if __name__=="__main__":
    root = Path.cwd()
    logs = [(root/name/sys.argv[1]).read_text() for name in ("legacy","proper")]
    print(json.dumps(dict(source_sha256=verify_sources(root), **compare(logs)),indent=2))
