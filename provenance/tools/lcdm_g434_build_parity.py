"""Compare the fixed-map control with the build used by Grammar 1746923."""
import hashlib
import json
from pathlib import Path
import sys

BASE = Path("/home/kjhan/BackUP/rar/build/rar_ic_density_detail_cf884fa")
MANIFEST = "d88e5332e9cf3a5d4ac28588924b2184703fad558ad5b595dc98b80b45028f39"
METADATA = {"-DGITBRANCH","-DGITHASH","-DGITREPO","-DBUILDDATE"}


def commands(log):
    objects = {}
    link = None
    for line in log.replace(chr(92)+"\n"," ").splitlines():
        args = line.split()
        if not args or args[0]!="mpiifx":
            continue
        if link is not None or args.count("-o")!=1:
            raise ValueError("Unexpected command after link or missing output")
        out = args[args.index("-o")+1]
        if "-c" not in args:
            if out!="ramses_final3d":
                raise ValueError("Unexpected link target")
            link = args
            continue
        if out in objects or not out.endswith(".o"):
            raise ValueError("Duplicate or invalid compiler output")
        if out=="write_gitinfo.o":
            if args[args.index("-c")+1]!="../amr/write_gitinfo.f90":
                raise ValueError("Unexpected build metadata source")
            names = [arg.split("=")[0] for arg in args if arg.split("=")[0] in METADATA]
            if len(names)!=4 or set(names)!=METADATA:
                raise ValueError("Missing build metadata")
            args = [arg.split("=")[0] if arg.split("=")[0] in METADATA else arg for arg in args]
        objects[out] = args
    if link is None or len(objects)!=175:
        raise ValueError("Incomplete reader build")
    return objects,link


def check(reference,candidate):
    expected,link = commands(reference)
    actual,final = commands(candidate)
    changed = sorted(k for k in expected.keys()|actual.keys() if expected.get(k)!=actual.get(k))
    if changed:
        raise ValueError("Compile command differs for "+", ".join(changed))
    if link!=final:
        raise ValueError("Link inputs, order or flags differ")
    linked = [name for name in link if name.endswith(".o")]
    if len(linked)!=173 or len(set(linked))!=173 or set(linked)-expected.keys():
        raise ValueError("Incomplete linked object set")
    digest = hashlib.sha256(json.dumps([actual,final],sort_keys=True).encode()).hexdigest()
    return dict(reference_job=1746923,compiled=len(actual),linked=len(linked),
                compiled_only=sorted(actual.keys()-set(linked)),normalized_sha256=digest,
                ignored_metadata_values=sorted(METADATA))


def verify(root,log="make.log"):
    manifest = (BASE/"PAYLOAD.sha256").read_bytes()
    if hashlib.sha256(manifest).hexdigest()!=MANIFEST:
        raise ValueError("Reference build manifest changed")
    for row in manifest.decode().splitlines():
        digest,name = row.split()
        if hashlib.sha256((BASE/name).read_bytes()).hexdigest()!=digest:
            raise ValueError("Reference payload changed: "+name)
    if (root/"compiler.txt").read_bytes()!=(BASE/"compiler.txt").read_bytes():
        raise ValueError("Compiler version mismatch")
    return check((BASE/"make.log").read_text(),(root/log).read_text())


if __name__=="__main__":
    print(json.dumps(verify(Path(sys.argv[1]),*sys.argv[2:]),indent=2))
