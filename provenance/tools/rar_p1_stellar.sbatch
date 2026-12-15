#!/bin/bash
#SBATCH --job-name=rar-p1-stellar
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_stellar_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_stellar_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_stellar.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
out=$base/analysis/rar_p1_stellar_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "Four static NGC 7793 periodic reference fields using the archived radial profiles. No snapshots, no backups. Reserve 256 MiB." > policy.txt
for f in rar_p1_stellar rar_marginal rar_ring_projection rar_pilot_curvature ngc2403_fr02_periodic_boxes \
         ngc2403_cpu512_radial_holdout ngc2403_external_halo ngc2403_radial_contrast ngc2403_joint_shape \
         rar_continuous_halo rar_shared_ring_box rar_zoom_equal_gbar rar_zoom_matched_rar rar_zoom_force_convergence;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
git -C "$repo" show "$rev:provenance/results/rar_ring_projection_1759026/rings.json" > rings.json
git -C "$repo" show "$rev:provenance/results/ngc7793_photometric_halo_20261203/summary.json" > halo.json
git -C "$repo" show "$rev:provenance/results/ngc7793_bend_data_1749720/same_halo.csv" > same_halo.csv
git -C "$repo" show "$rev:provenance/results/ddo154_fixed_source_inputs_20261202/source_contract.json" > ddo154_contract.json
cp "$base/runs/ngc7793_uniform512_zero_filled_449673"/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} .
cp "$base"/analysis/ngc7793_compiled512_nfw_holdout_1273169/compiled_resolution_radii.csv .
cp "$base"/analysis/ngc7793_source_inputs_1267656/compute.py prepare_source.py
cp "$base"/analysis/ngc7793_things_audit_1267643/compute.py extract_annuli.py
sha256sum --status -c - <<'HASH'
ed0b9654f062a4c5893a3971e3081f2ca61d2bf236afb5171207328c2071f6f7  prepare_source.py
ef0ea2b48ec4de46ec68541d391979b1eb3289781434be529a5e02367c1f96ed  extract_annuli.py
243a46e3420fe8e10722bfd2804176db4c7041d9af06d330228796ab42a5b277  rings.json
a6d3c1ae3cdc05c7d69c92722493671641fa647f33880c062bbbb701fcb92717  halo.json
e37f62ab0c7e97f1af9d6b4fb881b36b63cbe4124d57589fd88c8c47ede51324  source_contract.json
3334bb648b2e9d78a6276e57a0800084fd28a6752afee795b2cc4ace5b6f7978  star_profile_code.dat
043212e0bfc0dc43fc05c54404682893a9d5ad7dd6ddc40f6eb403fbdaef0748  hi_profile_code.dat
47f52ba31828502fbedb61097f30d310c88a3db9b9ef75bddf6cf01884d2c4f4  compiled_resolution_radii.csv
HASH
sha256sum *.py *.dat *.csv *.json *.txt job.sbatch > inputs.sha256
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export MPLCONFIGDIR="$out/mpl" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
/home/kjhan/miniconda3/bin/python -EB rar_p1_stellar.py > analysis.log
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 calibration.json profiles.json summary.json sensitivity.csv analysis.log > artifacts.sha256
echo STELLAR_MATCH_VERIFIED > COMPLETE
