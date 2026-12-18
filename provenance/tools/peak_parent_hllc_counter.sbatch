#!/bin/bash
#SBATCH --job-name=rar-hllc-counter
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_hllc_counter_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_hllc_counter_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_hllc_counter.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_parent_hllc_counter_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
file=patch/cuRamses/godunov_fine.kjhan.f90
git -C "$repo" archive 8e0319ab "$file" | tar xf -
cat > amr_index.h <<'HEADER'
#define ICELL_OF(grid,ind) (ind)
HEADER
cat > fixture.f90 <<'SRC'
module amr_commons
  implicit none
  integer,parameter::dp=kind(1.d0),ndim=3,nener=0,twotondim=8,levelmin=8,nlevelmax=9
  integer::son(8)=0,numbtot(1,9)=0,icoarse_max=0,icoarse_min=0,nstep_coarse=310,myid=13
  real(dp)::boxlen=1d0,dtnew(9)=0.085d0
  type mesh
    integer::ngrid=1,igrid(1)=1
  end type
  type(mesh)::active(9)
end module
module hydro_commons
  use amr_commons
  real(dp)::uold(8,5)=0,unew(8,5)=0,gamma=5d0/3,smallc=1d-10
  logical::pressure_fix=.false.
  character(4)::riemann="hllc"
  integer::slope_type=2
end module
module poisson_commons
  use amr_commons
  real(dp)::f(8,3)=0
end module
subroutine clean_stop
  error stop
end subroutine
program fixture
  use hydro_commons
  uold(:,1)=1
  uold(:,5)=1
  unew=uold
  unew(3,5)=-2
  unew(6,5)=-1
  call qumond_transport_work_shadow(8,0)
  call qumond_transport_work_shadow(8,1)
end program
SRC
for which in before after;do
    source_rev=$rev
    if [[ $which == before ]];then source_rev=14fce97f;fi
    git -C "$repo" show "$source_rev:provenance/tools/peak_parent_hllc.patch" > "$which.patch"
    patch --batch --fuzz=0 -o "$which.f90" "$file" < "$which.patch"
    sed -n '/^subroutine qumond_transport_work_shadow(/,/^end subroutine qumond_transport_work_shadow/p' "$which.f90" > routine.F90
    gfortran -fcheck=all -O0 fixture.f90 routine.F90 -o fixture
    RAR_QUMOND_TRANSPORT_WORK_SHADOW=1 ./fixture > "$which.log"
done
awk '/^RAR_QUMOND_HLLC_V1 / {if($6!=2 || $7!=-1 || $8!=2)exit 1;n++} END{if(n!=2)exit 1}' before.log
awk '/^RAR_QUMOND_HLLC_V1 / {if($6!=8 || $7!=3 || $8!=2 || $14!=-2)exit 1;n++} END{if(n!=2)exit 1}' after.log
diff <(grep HLLC_CELL before.log) <(grep HLLC_CELL after.log)
test "$(grep -c HLLC_CELL after.log)" = 4
sha256sum revision.txt job.sbatch before.log after.log fixture.f90 amr_index.h before.patch after.patch > artifacts.sha256
echo HLLC_COUNTER_VERIFIED > COMPLETE
