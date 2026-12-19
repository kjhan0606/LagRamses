#!/bin/bash
#SBATCH --job-name=rar-parent-clock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_clock_%j.err
set -Eeuo pipefail
module purge
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_clock.sbatch")
out=$base/analysis/peak_parent_clock_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
src=$base/runs/peak_reference_epoch_1781089
grep -Fxq 'REFERENCE_EPOCH_VERIFIED q' "$src/COMPLETE"
cp "$src"/{executable_revisions.txt,summary.json} .
mv summary.json prior.json
cp "$src/output_00001/info_00001.txt" prior.txt
donor=$(cat executable_revisions.txt)
test "$donor" = e270ee732acd7095dcddc199ea3bcd5aa11669a7
git -C "$repo" show "$donor:patch/lagRamses/init_time.kjhan.f90" > source.f90
# Use the production table loop and the baryon-only specialization of both derivatives.
cat > clock.f90 <<'F90'
module amr_parameters
 integer,parameter::dp=8
 logical,parameter::use_ede=.false.
 real(dp),parameter::omega_ede=0d0,z_ede=0d0,w_ede=0d0
end module
program clock
 implicit none
 real(8)::a(0:1000),h(0:1000),tau(0:1000),t(0:1000),om,ol
 integer i
 om=real(.0493017,8)
 ol=real(.9506983,8)
 call friedman(om,ol,1d0-ol-om,1d-6,real(.01,8),a,h,tau,t,1000,-1d0,0d0)
 do i=0,1000
    print '(4(ES26.17E3,1X))',a(i),h(i),tau(i),t(i)
 enddo
end program
subroutine clean_stop
 error stop 1
end subroutine
real(8) function f_de(a,w0,wa)
 real(8) a,w0,wa
 if(w0/=-1d0.or.wa/=0d0)error stop 2
 f_de=1d0
end function
real(8) function de_matfac(a)
 real(8) a
 de_matfac=1d0
end function
F90
sed -n '/^subroutine friedman(/,/^end function dadt$/p' source.f90 >> clock.f90
sha256sum clock.f90 source.f90 prior.json prior.txt executable_revisions.txt > inputs.sha256
gfortran -O2 -fcheck=bounds clock.f90 -o clock
./clock > table.txt
/home/kjhan/miniconda3/bin/python -IsB - <<'PY' > summary.json
import numpy as np, json, re
a,h,tau,t=np.loadtxt("table.txt")[::-1].T
assert np.all(np.diff(a)>0) and np.all(np.diff(tau)>0)
start=float(np.float32(.01))
old=json.load(open("prior.json"))
fields={a.strip():b.strip() for a,b in (s.split("=") for s in open("prior.txt") if s.count("=")==1)}
om,ol=map(float,np.float32([.0493017,.9506983]))
np.testing.assert_allclose([float(fields[k]) for k in ("omega_m","omega_l","omega_k")],
                            [om,ol,1-ol-om],atol=1e-15,rtol=0)
t0=np.interp(start,a,tau)
np.testing.assert_allclose(t0,old["time_start"],rtol=1e-11)
u=t0+np.cumsum(np.full(1800,.0425))
assert np.all(u<tau[-1])
times=np.interp(u,tau,a)
np.testing.assert_allclose([times[7],times[159],times[620]],[.01007596192292711,.011699877790578905,old["aexp"]],rtol=1e-11,atol=0)
assert old["steps"]==621
rows=[]
for target in (.02,.05,.10):
    i=int(np.searchsorted(times,target))
    assert times[i-1] < target <= times[i]
    rows.append(dict(threshold=target,step=i+1,previous=times[i-1],aexp=times[i],z=1/times[i]-1))
print(json.dumps(rows,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 clock.f90 prior.txt prior.json executable_revisions.txt source.f90 summary.json table.txt > artifacts.sha256
echo PARENT_CLOCK_VERIFIED > COMPLETE
