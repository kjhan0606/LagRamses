#!/bin/bash
#SBATCH --job-name=rar-g434-site
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_site_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_site_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/g434_site_${SLURM_JOB_ID:?}
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/g434_site.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
module load gnu13
git -C "$repo" archive "$1" tests/test_qumond_empty_pic.py patch/lagRamses/{poisson_commons,qumond_composite_particles,dust_mass_physics,stellar_enrichment_config}.f90 |tar -xf -
(cd tests; /home/kjhan/miniconda3/bin/python -EB -m unittest -v test_qumond_empty_pic.EmptyPIC) > guards.txt 2>&1
git -C "$repo" archive "$1" provenance/tools/g434_seed_kernel.py provenance/tools/g434_seed_axis.py provenance/tools/g434_site_report.py provenance/results/g434_seed_axis_1754950/cases.txt patch/lagRamses/{amr_parameters.jaehyun.f90,sink_particle.kjhan.f90,amr_index.h} | tar -xf -
sha256sum job.sbatch revision.txt provenance/tools/*.py patch/lagRamses/* > inputs.sha256
/home/kjhan/miniconda3/bin/python -EB provenance/tools/g434_seed_axis.py
gfortran --version > compiler.txt
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
flags=(-O0 -fopenmp -fcheck=all -ffpe-trap=invalid,zero,overflow -ffree-line-length-none -DNDIM=3 -Ipatch/lagRamses)
unset RAR_SINK_SITE_LEDGER
gfortran "${flags[@]}" axis.F90 -o axis
./axis > replay.txt
cmp replay.txt provenance/results/g434_seed_axis_1754950/cases.txt
gfortran "${flags[@]}" kernel.F90 -o grid
./grid > off.txt
sed -e 's/rar_birth_level=1/rar_birth_level=0/' -e 's/qh_fresh_sink=.false./qh_fresh_sink=.true./' \
    -e 's/if(j==5)uold(1,18)=1.d0/if(j==5)rho_star=0.d0/' \
    -e 's/if(j==6)rho_star/if(j==5.or.j==6)rho_star/' kernel.F90 > fresh.F90
gfortran "${flags[@]}" fresh.F90 -o fresh
./fresh > fresh.txt
cmp fresh.txt off.txt
sed -e 's/numbp(1)=2/numbp(1)=1/' -e 's/if(any(flag2\/=merge(1,0,j<=2.or.j==4)))error stop 1/if(any(flag2\/=1))error stop 1/' -e 's/if(ok(i).neqv.(j==3.or.j>=8))error stop 2/if(ok(i))error stop 2/' kernel.F90 > single.F90
gfortran "${flags[@]}" single.F90 -o single
RAR_SINK_SITE_LEDGER=1 ./single > single.txt
awk '/RAR_SINK_SITE_V1/{n++; if($6!=1 || $7!=0)exit 1; for(i=10;i<=18;i++)if($i!=0)exit 1}END{if(n!=8)exit 1}' single.txt
RAR_SINK_SITE_LEDGER=1 ./grid > on.txt
grep -v RAR_SINK_SITE_V1 on.txt | cmp off.txt -
sed 's/vp=0;vp(:,2)=/vp(:,1)=[-7.d0,7.d0];vp(:,3)=[11.d0,-11.d0];vp(:,2)=/' kernel.F90 > tilted.F90
gfortran "${flags[@]}" tilted.F90 -o tilted
RAR_SINK_SITE_LEDGER=1 ./tilted > tilted.txt
grep -v RAR_SINK_SITE_V1 tilted.txt | cmp off.txt -
"$py" -EB provenance/tools/g434_site_report.py < tilted.txt > summary.json
"$py" -EB - <<'PY'
import sys,numpy as np
sys.path.insert(0,"provenance/tools")
from g434_site_report import sites
for path in ("on.txt","tilted.txt"):
    rows=list(sites(open(path)))
    assert len(rows)==8
    for (label,accepted,mismatch,C),v in zip(rows,[19,20]+[21]*6):
        u=[7,v,-11] if path=="tilted.txt" else [0,v,0]
        np.testing.assert_allclose(C,np.outer(u,u),atol=1e-10)
        assert not mismatch and accepted==int(v>20)
        assert label==("sensitive" if path=="tilted.txt" or v>20 else "never" if v<20 else "boundary")
PY
sha256sum -c --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 replay.txt off.txt on.txt tilted.txt single.txt summary.json guards.txt fresh.txt > results.sha256
echo G434_SITE_COMPLETE > COMPLETE
