"""Cross-check saved NRAO scan metadata for the independent DDO 154 epoch."""
import csv
from collections import Counter
from pathlib import Path
import math

ROOT = Path(__file__).resolve().parent
UID = "uid://VLA/execblock/8795db59-8c3a-44a8-9ccc-3888fe891291"
PRODUCT = "AH656_1_51171.33575_51171.85311.exp"


def load(name):
    with (ROOT/name).open(newline="") as f:
        return list(csv.DictReader(f))


def check(rows, pointing):
    if [int(r["scan_num"]) for r in rows] != list(range(1,34)):
        raise ValueError("Incomplete execution block")
    names = Counter(r["target_name"] for r in rows)
    if names!={"DDO154S":16,"1219+285":3,"1328+307":14}:
        raise ValueError("Unexpected targets or calibrators")
    last = 51171.
    for r in rows:
        if (r["project_code"]!="AH656" or r["obs_id"]!=UID or r["configuration"]!="C"
                or r["obs_publisher_did"]!=PRODUCT or r["instrument_name"]!="VLA"
                or r["access_url"]!="https://data.nrao.edu/portal/#/productViewer/"+PRODUCT
                or r["proprietary_status"]!="PUBLIC" or r["dataproduct_type"]!="visibility"):
            raise ValueError("Wrong product")
        start,end,seconds = map(float,(r["t_min"],r["t_max"],r["t_exptime"]))
        if not (last<=start<end<51172 and 0<seconds<=(end-start)*86400+.03):
            raise ValueError("Invalid scan times")
        last = end
    target = [r for r in rows if r["target_name"]=="DDO154S"]
    keys = ("obs_id","target_name","t_min","t_max","configuration","access_url")
    def signature(data):
        return Counter(tuple(r[k] for k in keys) for r in data)
    if signature(target)!=signature(pointing):
        raise ValueError("Sky and project selections disagree")
    for r in target:
        if not (abs(float(r["s_ra"])-193.483089)<1.e-5 and abs(float(r["s_dec"])-27.062370)<1.e-5):
            raise ValueError("Inconsistent target pointing")
    return math.fsum(float(r["t_exptime"]) for r in target)


if __name__=="__main__":
    elapsed = check(load("ah656.csv"),load("pointing.csv"))
    print(f"{PRODUCT} 16 target scans, 17 calibrator scans, {elapsed:.2f} target seconds")
