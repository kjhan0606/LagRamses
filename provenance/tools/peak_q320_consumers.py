"""Exercise output selection without reading or synthesizing any field values."""
import ast
import json
import os
from pathlib import Path
import tempfile

import peak_density_growth as density
import peak_gas_impulse as gas
import peak_q320_route as route


def rejected(root):
    try:
        route.routed_number(root)
    except (AssertionError, ValueError):
        return
    raise AssertionError("invalid endpoint accepted")


def check(job):
    original = Path.cwd()
    with tempfile.TemporaryDirectory(dir=original) as tmp:
        os.chdir(tmp)
        try:
            route.RUNS = Path(tmp)
            root = route.RUNS / route.SEGMENTS[job][0]
            root.mkdir()
            manifest = root/"artifacts.sha256"
            manifest.write_text("fixture")
            Path("l_PP").mkdir()
            for dest in ("l_PP/q", "q2"):
                Path(dest).symlink_to(root)
            trail = [dict(job=j, step=route.SEGMENTS[j][1], number=route.SEGMENTS[j][2],
                          manifest=route.sha(manifest)) for j in route.chain(job, 320)]
            n = 4 if job == 1796621 else 3
            result = dict(root=str(root), number=f"{n:05d}", trail=trail)
            receipt = Path("q_route.json")
            receipt.write_text(json.dumps(result))
            assert density.snapshot_number("l_PP", "q", 320, 3) == n
            assert density.snapshot_number("l_PP", "q", 160, 2) == 2
            assert density.snapshot_number("q_PP", "q", 320, 3) == 3
            assert density.snapshot_number("l_PP", "n", 320, 2) == 2
            assert density.snapshot_number("l_PP", "l", 320, 1) == 1
            # The first I/O after selecting the output is the info file.
            try:
                gas.read("q2", None, 2)
            except FileNotFoundError as exc:
                assert exc.filename == f"q2/output_{n:05d}/info_{n:05d}.txt"
            else:
                raise AssertionError("unexpected fixture data")
            rejected("l_PP")
            receipt.write_text(json.dumps(dict(result, number="00002")))
            rejected(root)
            receipt.write_text(json.dumps(dict(result, trail=trail[1:])))
            rejected(root)
            receipt.write_text(json.dumps(result))
            manifest.write_text("changed")
            rejected(root)
            return n
        finally:
            os.chdir(original)


readers = ["contrast_terms", "mass_history", "compression_mass", "shell_contraction", "zoom_dirichlet"]
for name in readers:
    tree = ast.parse(Path(f"peak_{name}.py").read_text())
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call) and isinstance(node.func, ast.Name)]
    lookup, = [node for node in calls if node.func.id == "snapshot_number"]
    read, = [node for node in calls if node.func.id == "snapshot"]
    assert lookup.lineno < read.lineno and lookup.args[-1].id == read.args[1].id
print(json.dumps(dict(fixture_outputs={j: check(j) for j in (1789313, 1796032, 1796621)},
                      static_reader_checks=readers, bad_receipts_rejected=12), indent=2))
