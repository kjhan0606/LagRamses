from pathlib import Path
import csv, json, shlex
def rows(file):
    return {r[0]:r[1:] for r in csv.reader(Path(file).read_text().splitlines(),delimiter="|")}
before = rows("before.psv")
after = rows("active.psv")
records = rows("accounting.psv")
binding = json.loads(Path("joint-binding.json").read_text())
old = binding["old_analysis"]
new = binding["new_analysis"]
assert old == "1919303" and new == "1919321"
assert records[old][1].startswith("CANCELLED") and records[old][2] == "00:00:00"
assert old not in after and new not in before
assert after[new][3] == "afterok:1919301(unfulfilled)" and after[new][:2] == before[old][:2]
assert shlex.split(records[new][3])[2:] == binding["cmd"]
assert binding["cmd"][-6:] == ["wait","1919301","1919301","1919295","1919297","1919299"]
assert json.loads(Path("observation.json").read_text())["job"] == "1919301"
for job in ("1915476","1915477","1919291","1919293","1919295","1919297","1919299","1919301"):
    assert before[job][0] == after[job][0] and before[job][3] == after[job][3]
assert records["1919315"][0] == "rar-g451-sparc"
assert records["1919315"][3].endswith(Path("revision.txt").read_text().strip())
assert "Ran 166 tests" in Path("tests.log").read_text()
for file in ("cac.json","joint-cac.json","joint-measure-cac.json"):
    row = json.loads(Path(file).read_text())
    assert row["ok"] and row["scheduler"]["verdict"] == "accepted"
print("Verified G451 production dependencies, replacement and reference submission.")
