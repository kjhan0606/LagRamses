#!/bin/bash
#SBATCH --job-name=rar-l13-sampling
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_sampling_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_sampling_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_sampling.sbatch")
out=$base/analysis/peak_pilot_sampling_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
for file in budget.tsv mass.json;do
    git -C "$repo" show "$rev:provenance/results/peak_zoom_sparc_1775022/$file" > "$file"
done
git -C "$repo" show "$rev:provenance/tools/ramses_snapshot_units.py" > ramses_snapshot_units.py
for file in star_formation.kjhan init_time.kjhan;do
    git -C "$repo" show "$rev:patch/lagRamses/$file.f90" > "$file.f90"
done
grep -Fq 'mass_sph=omega_b/omega_m*0.5d0**(ndim*ilevel)' init_time.kjhan.f90
grep -Fq 'mstar=m_star*mass_sph' star_formation.kjhan.f90
grep -Fq 'mp0(ind_part(i))=n*mstar' star_formation.kjhan.f90
grep -Fq 'nstar_corrected=int(0.5d0*mcell/(mstar*(1d0+f_w)))' star_formation.kjhan.f90
last=${2:-13}
case $last in
    13) label=peak_pilot_l13_1775518;;
    14) label=peak_pilot_l14_1775743;;
    *) exit 2;;
esac
seed=$base/initial_conditions/$label
(cd "$seed";grep -Fxq "PAIRED_L${last}_MEASURED" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
for m in q l;do
    cp "$base/runs/${label}_$m/effective.nml" "$m.nml"
    (cd "$seed";grep "  $m/ics/level_0${last}/ic_deltab$" products.sha256 | sha256sum --strict --status -c -)
    head -c 56 "$seed/$m/ics/level_0${last}/ic_deltab" > "$m.header"
done
sha256sum *.header *.nml *.f90 *.py budget.tsv mass.json > inputs.sha256
/home/kjhan/miniconda3/bin/python -sB - "$last" <<'PY' > summary.json
import csv,json,math,re,struct,sys
last=int(sys.argv[1])
from pathlib import Path
from ramses_snapshot_units import CRITICAL_DENSITY_H1,MSUN_G,M_PER_KPC
mass=json.loads(Path("mass.json").read_text())["q"]["mean_baryon_mass_msun"]
out={}
for model in "ql":
    deck=Path(model+".nml").read_text()
    def value(key):
        v,=re.findall(r"(?m)^\s*"+key+r"=([^\s,]+)",deck)
        return float(v.replace("d","e"))
    assert value("m_star")==.1 and value("f_w")==0 and value("n_star")==1.
    assert f"ic{last}" in deck and f"ic{last+1}" not in deck
    begin,nx,ny,nz,dx,x,y,z,a,om,ol,H,ob,end=struct.unpack("<4i9fi",Path(model+".header").read_bytes())
    assert begin==end==48 and nx==ny==nz==408
    for k,v in (("omega_m",om),("omega_b",ob),("h0",H)):
        assert math.isclose(value(k),v,rel_tol=1e-6)
    h=H/100
    assert math.isclose(dx*h*2**last,100.,rel_tol=1e-6)
    unit=CRITICAL_DENSITY_H1*h*h*dx**3
    gas=unit*value("omega_b")
    assert math.isclose(gas,mass[str(last)],rel_tol=1e-6)
    dm=unit*(om-ob)
    if model=="q": assert abs(dm)<.01
    else: assert dm>0
    out[model]=dict(gas_msun=gas,cdm_msun=dm,stellar_quantum_msun=value("m_star")*gas,
                    million_cdm_msun=1e6*dm,proper_cell_kpc_z0=dx*1000)
assert math.isclose(out["q"]["stellar_quantum_msun"],out["l"]["stellar_quantum_msun"],rel_tol=1e-6)
q=out["l"]["stellar_quantum_msun"]
with open("budget.tsv") as stream,open("sampling.tsv","x") as file:
    w=csv.writer(file,delimiter="\t",lineterminator="\n")
    w.writerow(f"galaxy ml quanta_per_particle returned_fraction N{last} min_initial_level L4_gap dx_pc nH_one_birth_L{last} nH_one_birth_min_level".split())
    for r in csv.DictReader(stream,delimiter="\t"):
        for group in (1,2,4):
            for returned in (0.,.4):
                count=float(r["stellar_msun"])/(q*group*(1-returned))
                level=last+math.ceil(math.log(1e6/count,8))
                assert count*8**(level-last-1)<1e6<=count*8**(level-last)
                amr=int(r["L4_gap"])
                cell=dx*1000*2**(last-amr)
                # At z=0 with primordial H fraction. Gas in a single event
                # can supply at most half a cell. No additional wind mass.
                floor=2*q*MSUN_G*.76/(cell*M_PER_KPC*100)**3/1.66e-24
                w.writerow([r["name"],r["ml"],group,returned,math.floor(count),level,amr,
                            round(cell*1000,4),round(floor,6),round(floor*8**(last-level),6)])
print(json.dumps(out,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json sampling.tsv > artifacts.sha256
echo PILOT_SAMPLING_VERIFIED > COMPLETE
