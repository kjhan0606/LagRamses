"""NGC 7424 at the preselected rays, independently of observed velocities."""
import csv
import sys
from pathlib import Path

from eso_pair_sources import prepare
from eso_pair_forces import run as solve
from eso_pair_ml import run as components

CAT = Path(__file__).resolve().parents[1]/"results/mhongoose_centres"


def run(data,root,mesh):
    root.mkdir()
    with (CAT/"geometry.csv").open() as f:
        row, = [r for r in csv.DictReader(f) if r["galaxy"]=="NGC7424"]
    target = {"NGC7424":(row["centre_ra"].replace(":","h",1).replace(":","m")+"s",
                         row["centre_dec"].replace(":","d",1).replace(":","m")+"s",
                         float(row["inclination_deg"]),float(row["pa_deg"]),float(row["distance_mpc"]))}
    if target["NGC7424"]!=("22h57m20.23s","-41d04m28.1s",26.,226.,7.9):
        raise ValueError("Check target geometry")
    if mesh==256:
        src = root/"source"
        prepare(data,src,targets=target,photometry=CAT/"named.csv")
        solve(src,root/"force",targets=target)
        reference = root/"force/contrasts.csv"
    elif mesh==512:
        src = data/"source"
        reference = data/"force/contrasts.csv"
    else:
        raise ValueError("Unknown mesh")
    components(src,root/"linear",mesh,1,targets=target,reference=reference)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
