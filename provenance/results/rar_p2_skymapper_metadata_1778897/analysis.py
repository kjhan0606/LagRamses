"""Query optical image metadata only at three fixed blind candidate positions."""
import csv
from collections import Counter
import io
import json
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.parse import parse_qs, urlencode, urlparse
from urllib.request import urlopen


NAMES = ("WALLABY J130311-172230", "WALLABY J130323-172339", "WALLABY J131331-160600")
ENDPOINT = "https://api.skymapper.nci.org.au/public/siap/dr4/query"
SIZE = "0.03726222"
LIMIT = 2 * 1024**2
REQUIRED = {"image_name", "band", "image_type", "exptime", "mean_fwhm", "pixflags", "zpapprox"}


def main():
    old = json.loads(Path("previous_inventory.json").read_text())
    rows = {row["name"]: row for row in old["results"]}
    if not all(name in rows for name in NAMES):
        raise ValueError("Missing fixed blind candidate coordinates")
    targets = [(name, parse_qs(urlparse(rows[name]["url"]).query)["POS"][0]) for name in NAMES]
    targets.append(("documentation_control", "189.99763,-11.62305"))
    reports = []
    blocked = False
    for index, (name, position) in enumerate(targets):
        params = dict(POS=position, SIZE=SIZE, BAND="g,r,i,z", FORMAT="image/fits",
                      INTERSECT="COVERS", RESPONSEFORMAT="CSV", VERB="2")
        url = ENDPOINT + "?" + urlencode(params)
        result = dict(name=name, position=position, url=url, status="not_attempted" if blocked else "unavailable")
        if not blocked:
            try:
                with urlopen(url, timeout=60) as response:
                    payload = response.read(LIMIT + 1)
                if len(payload) > LIMIT:
                    raise ValueError("Metadata response exceeds 2 MiB")
                reader = csv.DictReader(io.StringIO(payload.decode("utf-8-sig")))
                if reader.fieldnames is None or not REQUIRED.issubset(reader.fieldnames):
                    raise ValueError("Response lacks the expected SkyMapper metadata columns")
                images = list(reader)
                bands = dict(Counter(row["band"].strip() for row in images))
                types = dict(Counter(row["image_type"].strip() for row in images))
                filename = f"metadata_{index}.csv"
                Path(filename).write_bytes(payload)
                result.update(status="ok", file=filename, rows=len(images), bands=bands, image_types=types)
            except HTTPError as error:
                result.update(status="http_error", detail=error.code)
                blocked = error.code == 429
            except (URLError, TimeoutError, OSError, ValueError, UnicodeError) as error:
                result.update(status="unavailable", detail=f"{type(error).__name__}: {error}")
            if index < len(targets) - 1 and not blocked:
                time.sleep(5)
        reports.append(result)
    Path("inventory.json").write_text(json.dumps(dict(
        endpoint=ENDPOINT, field_size_deg=SIZE, selection="Full requested field covered; optical metadata only",
        results=reports, limitations="Overlap metadata alone does not establish usable surface photometry, calibration, PSF or mask quality."),
        indent=2) + "\n")
    control = reports[-1]
    if control["status"] != "ok" or not all(control["bands"].get(band, 0) for band in ("g", "r", "i", "z")):
        raise RuntimeError("Documentation control did not return all four bands")


if __name__ == "__main__":
    main()
