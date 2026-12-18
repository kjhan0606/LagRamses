"""Verify the recorded Paper I Git objects and bibliography keys."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def main(manuscript):
    here = Path(__file__).resolve().parent
    repo = here.parents[2]
    record = json.loads((here / "manifest.json").read_text())
    rev = record["manuscript_revision"]
    source = git(manuscript, "show", f"{rev}:paper1.tex")
    bibliography = git(manuscript, "show", f"{rev}:references.bib")
    if hashlib.sha256(source).hexdigest() != record["paper1_sha256"]:
        raise ValueError("Paper I source checksum differs")
    if hashlib.sha256(bibliography).hexdigest() != record["bibliography_sha256"]:
        raise ValueError("Bibliography checksum differs")
    pattern = r"https://github\.com/kjhan0606/LagRamses/(tree|blob)/([0-9a-f]{7,40})/([^}\s]+)"
    actual = list(dict.fromkeys(re.findall(pattern, source.decode())))
    saved = [(x["kind"], x["revision"], x["path"]) for x in record["links"]]
    if actual != saved or len(actual) != record["link_count"]:
        raise ValueError("Repository links differ")
    for kind, revision, path in actual:
        kind_actual = git(repo, "cat-file", "-t", f"{revision}:{path}").decode().strip()
        if kind_actual != ("tree" if kind == "tree" else "blob"):
            raise ValueError(f"Wrong Git object type: {revision}:{path}")
        subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", revision,
                        record["source_repository_revision"]], check=True)
    keys = set()
    for group in re.findall(r"\\cite(?:p|t|alt|alp)?(?:\[[^]]*\]){0,2}\{([^}]*)\}", source.decode()):
        keys.update(key.strip() for key in group.split(","))
    entries = set(re.findall(r"@\w+\s*\{\s*([^,\s]+)\s*,", bibliography.decode(), re.I))
    if sorted(keys) != record["bibliography_keys"] or not keys <= entries:
        raise ValueError("Missing or inconsistent bibliography keys")
    print(f"Verified {len(actual)} Git links and {len(keys)} bibliography keys")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
