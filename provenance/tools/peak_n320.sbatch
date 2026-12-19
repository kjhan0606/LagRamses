#!/bin/bash
#SBATCH --job-name=rar-n320
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=20:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_n320_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_n320_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/runs
rev=$1
site=$2
root=$3
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_n320_[a-zA-Z0-9]+$ && $rev =~ ^[a-f0-9]{40}$ ]]
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 16
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_n320.sbatch")
cp "$0" job.sbatch
echo "$SLURM_JOB_ID" > jobid.txt
grep -Fxq "$rev" revision.txt
grep -Fxq "$site" site.txt
sha256sum --strict --status -c approved.sha256
case "$site" in
    l_PP) prior=$base/peak_n160_1790673; gate=/gpfs/kjhan/RAR_QUMOND/runs/peak_n_restart_HoZPNxBn; gateid=1791908 ;;
    q_PP) prior=$base/peak_n160_1790674; gate=/gpfs/kjhan/RAR_QUMOND/runs/peak_n_restart_9iOneJPp; gateid=1791909 ;;
    *) exit 2 ;;
esac
pin=08ac42765bbbdd8a16879eaae7e1b51e549e5e76
(cd "$gate"
 grep -Fxq "$gateid" jobid.txt
 grep -Fxq "$pin" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$pin:provenance/tools/peak_n_restart.sbatch")
 grep -Fxq "NEWTON_RESTART_VERIFIED $site" COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
(cd "$prior"
 grep -Fxq "NEWTON_STEP160_VERIFIED $site" COMPLETE
 grep -Fxq "$site" site.txt
 grep -Fxq ecb87548a7fd406d277529c8b77e4a3a15daaa19 revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_n160.sbatch")
 grep -Fxq '5ce2c88c31beb2c81a722575e1736b7992a5ac20e40a766bc3d0802d42cb4f20  effective.nml' inputs.sha256
 test "$(grep -c '  ic[0-9]' inputs.sha256)" = 70
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
cmp "$prior/ramses_final3d" "$gate/ramses_final3d"
sed -e 's/^ nrestart=0$/ nrestart=1/' -e 's/^ foutput=160$/ foutput=320/' \
    -e 's/^ nstepmax=161$/ nstepmax=321/' -e '/^ outformat=/a\ informat="hdf5"' "$prior/effective.nml" | cmp - effective.nml
for setting in nrestart=1 nstepmax=321 noutput=1 aout=1.1 tout=1.0d100 foutput=320 fbackup=1000000000 \
    hydro=.true. cosmo=.true. use_mond=.false. use_fftw=.true. cooling=.true. metal=.true. \
    pic=.true. poisson=.true. sink=.true. agn=.true. sink_AGN=.true. create_sinks=.true. smbh=.true. bondi=.true. \
    haardt_madau=.true. eps_star=0.01 rar_composite_birth=.true. rar_birth_level=14 rar_birth_cut=0.5 \
    levelmin=8 levelmax=14 slope_type=1 'informat="hdf5"' rt=.false. dust_mass_enabled=.false. \
    abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
cp "$prior"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py,ramses_final3d} .
cp "$prior/rank_0.log" parent.log
cp "$prior/summary.json" parent.json
cp "$prior/baseline.json" series.json
for name in ic{8..14} ssp output_00001;do ln -s "$prior/$name" .;done
test ! -e output_00002
git -C "$repo" show "$rev:provenance/tools/peak_dual_segment.py" > audit.py
git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" > peak_dual_series.py
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -IsB - <<'PY'
import h5py, json, math
from pathlib import Path
s=json.loads(Path('parent.json').read_text())
assert s['steps']==161 and s['checkpoint_step']==160
with h5py.File('output_00001/data_00001.h5') as f:
    h=f['header'].attrs
    assert h['ncpu'].item()==16 and h['qumond_source_mode'].item()==63
    assert h['qumond_force_enabled'].item()==0 and h['qumond_sync_schema'].item()==2
    assert h['qumond_source_generation'].item()==h['nstep_coarse'].item()==160
    assert h['qumond_previous_step'].item()==159 and h['qumond_birth_level'].item()==14
    assert math.isclose(h['aexp'].item(),s['aexp'][-2],rel_tol=1.e-12)
    assert math.isclose(s['aexp'][-2],.011699877790578905,rel_tol=1.e-11)
PY
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 34359738368
echo "$site Newtonian baryons 160 to 321. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=320 fbackup=1e9. One 12-16 GiB checkpoint and no backup. Budget 32 GiB free=$free" |tee output_policy.txt
sha256sum job.sbatch revision.txt site.txt jobid.txt effective.nml approved.sha256 output_policy.txt parent.log \
    ramses_final3d *.py *.json ssp/* "$prior"/{inputs,artifacts,full}.sha256 "$gate"/{inputs,artifacts,logs}.sha256 > inputs.sha256
git -C "$repo" show "$rev:provenance/tools/peak_n_mpi.sh" > mpi.sh
sha256sum mpi.sh >> inputs.sha256
source ./mpi.sh
test "${#outputs[@]}" = 2
test -d output_00002 && test ! -L output_00002 || exit 1
grep -Fxq 00002 output_00002/COMPLETE
"$py" -sB audit.py continue --newtonian > summary.json
"$py" -IsB - <<'PY'
from pathlib import Path
import json
s=json.loads(Path('summary.json').read_text())
assert s['checkpoint_step']==320 and s['checkpoint']['bytes'] < 24*1024**3
assert sum(f.stat().st_size for d in ('.','output_00002') for f in Path(d).iterdir()
           if f.is_file() and not f.is_symlink()) < 32*1024**3
PY
sha256sum --strict --status -c inputs.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
sha256sum rank_*.log output_00002/{COMPLETE,info_00002.txt,data_00002.h5} > full.sha256
sha256sum job.sbatch revision.txt jobid.txt effective.nml site.txt output_policy.txt inputs.sha256 timing.txt \
    full.sha256 summary.json > artifacts.sha256
echo "NEWTON_STEP320_VERIFIED $site" > COMPLETE
