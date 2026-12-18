#!/bin/bash
#SBATCH --job-name=rar-match-clock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_match_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_match_clock_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_match_clock.sbatch")
out=$base/analysis/peak_match_clock_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
donor=$(git -C "$repo" show "$rev:provenance/results/lcdm_peak_base_tree_1772772/executable_revision.txt")
git -C "$repo" show "$donor:patch/lagRamses/init_time.kjhan.f90" > source.f90
for k in l q;do
    git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_$k/summary.json" > "$k.json"
done
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/run.log" > prior.log
# Use the production table loop and the flat LCDM specialization of both derivatives.
cat > clock.f90 <<'F90'
module amr_parameters
 integer,parameter::dp=8
 logical,parameter::use_ede=.false.
 real(dp),parameter::omega_ede=0d0,z_ede=0d0,w_ede=0d0
end module
program clock
 implicit none
 real(8)::a(0:1000),h(0:1000),tau(0:1000),t(0:1000),om
 integer i
 om=real(.315,8)
 call friedman(om,1d0-om,0d0,1d-6,real(.01,8),a,h,tau,t,1000,-1d0,0d0)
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
sha256sum clock.f90 source.f90 l.json q.json prior.log > inputs.sha256
gfortran -O2 -fcheck=bounds clock.f90 -o clock
./clock > table.txt
/home/kjhan/miniconda3/bin/python -IsB - <<'PY' > summary.json
import numpy as np, json, re
a,h,tau,t=np.loadtxt("table.txt")[::-1].T
assert np.all(np.diff(a)>0) and np.all(np.diff(tau)>0)
start=float(np.float32(.01))
target=json.load(open("q.json"))["final_scale_factor"]
old=json.load(open("l.json"))["final_a"]
end,dt=map(float,re.search(r"RAR_FRW_CLOCK\] level=14 end=\s*(\S+) dt=\s*(\S+)",open("prior.log").read()).groups())
assert a[0]<start<target<a[1]<old
t0,t1=np.interp([start,target],a,tau)
np.testing.assert_allclose([t0,np.interp(t0+dt,tau,a)],[end-dt,old],rtol=1e-9,atol=0)
rate=np.interp(t0,tau,h)
cap=(t1-t0)*rate
assert 0<cap<.001
np.testing.assert_allclose(np.interp(t0+cap/rate,tau,a),target,rtol=1e-13)
open("cap.txt","x").write(f"{cap:.17e}\n")
print(json.dumps(dict(start=start,target=target,prior_end=old,replay_end=np.interp(t0+dt,tau,a),
                      tau0=t0,delta_tau=t1-t0,hexp=rate,cap=cap),indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 clock.f90 summary.json cap.txt > artifacts.sha256
echo MATCH_CLOCK_VERIFIED > COMPLETE
