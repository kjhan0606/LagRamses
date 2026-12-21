#!/bin/bash
# Loaded by the L14 and L11 one-step Slurm jobs from a pinned git object.
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
geometry=${6:-pilot}
case "$geometry" in
    pilot)
        inputs=peak_tier_fields_1800054
        generation=peak_tier_ic_1800013
        check=peak_tier_check_1800032
        staged_by=8c7273f051d249057ed77cff56c4c0527a9727e5
        writer=peak_tier_fields.sbatch ;;
    ellipsoid)
        inputs=peak_ellipsoid_fields_1800374
        generation=peak_ellipsoid_ic_1800336
        check=peak_ellipsoid_check_1800350
        staged_by=d087d98e1f5fe3da258f47905e9a1bbb5bc4cfae
        writer=peak_ellipsoid_fields.sbatch
        [[ $3 == 14 && $5 == sample ]]
        [[ $model != l || $4 == floor ]] ;;
    *) exit 2 ;;
esac
fields=$base/initial_conditions/$inputs
zoom=$base/initial_conditions/$generation
build=$base/builds/astra_sequential_seed_build_1782859
lcdm=$base/runs/peak_pilot_l14_1775743_l
last=${3:-14}
sample=${5:-off}
[[ $sample == off || ( $sample == sample && $last == 14 ) ]]
floor_mode=${4:-off}
[[ $floor_mode == off || ( $floor_mode == floor && $model == l && $last == 14 ) ]]
[[ $last == 11 || $last == 14 ]]
width=0.0001220703125
audit=registered
root=$2
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_tier_first_${model}_[A-Za-z0-9]+$ ]]
test "$(realpath "$root")" = "$root"
grep -Fxq "$rev $model" "$root/AUDITED"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_tier_first_$model.sbatch")
cd "$root"
mkdir claimed
echo "$SLURM_JOB_ID" >jobid.txt
sha256sum --strict --status -c staged.sha256
trap 'touch "$root/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_tier_first.sh" > runner.sh
label=$model
gravity=qumond
if [[ $label == n ]];then
    [[ $sample == sample && $last == 14 ]]
    model=q
    gravity=newton
fi
case "$model" in
    q) test "$SLURM_NTASKS" = 16
       donor=peak_qpp_first_q_1790427
       deck=7e01ba1b586885d536ebda13a3a3584ff2d3944b0e2a6767f87d7f2fe0de975a
       expected=3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f
       exe=$build/source/bin/ramses_final3d
       tags=(use_mond=.true. levelmax=14 rar_composite_birth=.true. 'nsubcycle=7*1' 'm_refine=2097152.,262144.,32768.,4096.,512.,64.')
       grep -Fxq SEQUENTIAL_CLOUD_L14_RESUME_VERIFIED "$base/runs/peak_sequential_cloud_resume_1790266/COMPLETE"
       grep -Fxq DUAL_BIRTH_BUILD_VERIFIED "$build/COMPLETE"
       grep -Fxq c457998ace4241202918e62e8348244ed976f9fa "$build/revision.txt" ;;
    l) test "$SLURM_NTASKS" = 8
       donor=peak_qpp_first_l_1790426
       deck=cedf39dcd0193754577904993a17d631d4f422aab326124b366225d2e0bfbbd5
       expected=3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7
       exe=$lcdm/ramses_final3d
       tags=(use_mond=.false. levelmax=15 rar_adaptive_birth=.true. ivar_refine=18 'nsubcycle=12*1' aexp_step_limit=2.22041998173770551e-04)
       grep -Fxq 'L14_FIRST_STEP_VERIFIED l' "$lcdm/COMPLETE" ;;
    *) exit 2 ;;
esac
if [[ $last == 11 ]];then
    width=0.0009765625
    audit=wide
    if [[ $model == q ]];then
        donor=peak_r2_first_q_1799630
        deck=ee8eaca4b05e520edd6678fac0fa0c8c937677281c434b54b9aee6970e36f334
        tags=(use_mond=.true. levelmax=11 rar_composite_birth=.true. 'nsubcycle=4*1' 'm_refine=4096.,512.,64.')
    else
        donor=peak_r2_first_l_1799631
        deck=43d333e605ca0113f9e901209f440aa2342c12fd87f31dcc333acd3c6d27b7aa
        tags=(use_mond=.false. levelmax=12 rar_adaptive_birth=.true. ivar_refine=18 'nsubcycle=5*1' aexp_step_limit=2.22041998173770551e-04)
    fi
fi
if [[ $last == 14 && $model == l ]];then
    fixed=$base/builds/peak_tier_mapbuild_1800178
    cmp "$fixed/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_tier_mapbuild_1800178/artifacts.sha256")
    cmp "$fixed/init_refine.f90" <(git -C "$repo" show "$rev:patch/cuRamses/init_refine.f90")
    (cd "$fixed";test ! -e FAILED;grep -Fxq TIER_MAP_LINK_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 products.sha256)
    cmp "$exe" "$fixed/original"
    exe=$fixed/ramses_final3d
    expected=7462884d2492c325a0e6d9e21b954da827e372c6607acc822427ed73ef632f1d
fi
if [[ $floor_mode == floor ]];then
    shell=$base/builds/peak_tier_floorbuild_1800279
    cmp "$shell/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_tier_floorbuild_1800279/artifacts.sha256")
    cmp "$shell/floor.patch" <(git -C "$repo" diff --no-ext-diff -U2 20eac218b802384fed4f73dd33260eaf7b61978b "$rev" -- patch/lagRamses/flag_utils.kjhan.f90)
    cmp "$shell/step.patch" <(git -C "$repo" diff --no-ext-diff -U4 20eac218b802384fed4f73dd33260eaf7b61978b "$rev" -- patch/lagRamses/amr_step.jaehyun.f90)
    (cd "$shell";test ! -e FAILED;grep -Fxq TIER_FLOOR_LINK_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 products.sha256)
    cmp "$exe" "$shell/original"
    exe=$shell/ramses_final3d
    expected=754468d5c750e1386b027dbad32219c8b4135a15ffc753559fe25c856bbfe56d
fi
if [[ $sample == sample ]];then
    p=$base/builds/peak_ellipsoid_build_1800431
    (cd "$p";test ! -e FAILED;grep -Fxq TIER_SAMPLE_LINK_VERIFIED COMPLETE
     cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_ellipsoid_build_1800431/artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256 products.sha256)
    echo "$expected  $exe" |sha256sum --strict --status -c -
    if [[ $model == l ]];then
        test "$floor_mode" = floor
        cmp "$p/l/original" "$exe"
    fi
    exe=$p/$model/ramses_final3d
    expected=$(awk -v path="$model/ramses_final3d" '$2==path{print $1}' "$p/products.sha256")
    git -C "$repo" show "$rev:provenance/tools/peak_ellipsoid_sample.py" >sample.py
fi
if [[ $label == n ]];then
    deck=c818c5c0a2fec9bae944974cb0c6bb52c6dba535370cca799f60f6d611c27be8
    tags[0]=use_mond=.false.
    git -C "$repo" show "$rev:provenance/results/$donor/effective.nml" | sed 's/^ use_mond=\.true\.$/ use_mond=.false./' |cmp effective.nml -
else
    cmp effective.nml <(git -C "$repo" show "$rev:provenance/results/$donor/effective.nml")
fi
echo "$deck  effective.nml" |sha256sum --strict --status -c -
for key in nstepmax=1 nrestart=0 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    hydro=.true. pic=.true. cosmo=.true. poisson=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    maxiter_fine=100 levelmin=8 slope_type=1 pressure_fix=.false. jeans_ncells=0. rar_birth_level=$last rar_birth_cut=0.5 \
    metal=.true. cooling=.true. haardt_madau=.true. eps_star=0.01 n_star=1.0 sink=.true. sink_AGN=.true. \
    agn=.true. smbh=.true. bondi=.true. create_sinks=.true. agn_coarse_dump=.false. Mseed=1.d5 nsinkmax=8 \
    rt=.false. "radiation_transport='none'" dust_mass_enabled=.false. "${tags[@]}";do
    grep -Fxq "$key" <(sed 's/^[[:space:]]*//' effective.nml)
done
grep -Fq "feedback_mode='channel_resolved'" effective.nml
grep -Fq 'use_snii=.true.,use_snia=.true.' effective.nml
free=$(df -B1 --output=avail .|tail -1)
budget=$((8*1024**3))
((free > 2*budget))
echo "Nested $geometry L$last $label z99 reader and one hydro step $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps or backups. budget=$budget free=$free" | tee output_policy.txt
(cd "$fields"
 grep -Fxq "TIER_FIELDS_STAGED $geometry" COMPLETE
 grep -Fxq "$staged_by" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/$writer")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
cmp "$fields/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/$inputs/artifacts.sha256")
cmp "$zoom/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/$generation/artifacts.sha256")
if [[ $geometry == ellipsoid ]];then
    test "$fields/zoom" -ef "$zoom"
    cmp "$fields/source.csv" <(git -C "$repo" show "$rev:provenance/results/peak_tier_source_1800306/source.csv")
fi
cp "$fields/summary.json" fields.json
cp "$fields/coverage.json" .
cmp coverage.json <(git -C "$repo" show "$rev:provenance/results/$check/summary.json")
if [[ $last == 11 ]];then
    fields=$base/initial_conditions/peak_tier_cut_1800105
    proof=$base/analysis/peak_tier_pairs_1800122
    cmp "$fields/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_tier_cut_1800105/artifacts.sha256")
    cmp "$proof/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_tier_pairs_1800122/artifacts.sha256")
    (cd "$proof";test ! -e FAILED;grep -Fxq TIER_PAIRS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    (cd "$fields";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 "$proof/fields.sha256")
    cp "$fields/summary.json" cut.json
    cp "$proof/summary.json" pairs.json
fi
cp "$fields/$model/registration.json" .
cp "$fields/l/matched.json" .
for ((lev=8;lev<=last;lev++));do ln -s "$fields/$model/ic$lev" .;done
ln -s "$lcdm/ssp" .
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/inputs.sha256" | grep '  ssp/' | sha256sum --strict --status -c -
cp "$exe" ramses_final3d
echo "$expected  ramses_final3d" | sha256sum --strict --status -c -
for name in peak_tier_audit peak_dual_mask lcdm_g434_metal_layout lcdm_g434_metal_pair \
    lcdm_peak_l13_gate lcdm_g434_trace_density lcdm_peak_base_tree g434_sink_tree_summary;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$f.py" > "$f.py"
done
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB peak_tier_audit.py pre "$model" "$geometry" > masks.json
sha256sum job.sbatch revision.txt runner.sh jobid.txt staged.sha256 AUDITED effective.nml output_policy.txt ramses_final3d *.py *.json \
    ssp/* ic*/ic_* "$base/initial_conditions/$inputs"/{artifacts,fields}.sha256 "$zoom/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1 RAR_COOLING_LEVEL_SUMMARY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
mpi=(srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1)
TIMEFORMAT='elapsed_seconds=%R'
if [[ $model == q ]]; then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
    export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_SEQUENTIAL_SEED=1
    if [[ $label == n ]];then export RAR_QUMOND_SEQUENTIAL_SEED=0;fi
    export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_QUMOND_MPI_FFT=1
    export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
    { time "${mpi[@]}" --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
    git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
    logs=(rank_*.log)
else
    if [[ $last == 14 ]];then export RAR_GRAFIC_INIT_REFMAP=1;fi
    if [[ $floor_mode == floor ]];then
        export RAR_GRAFIC_FLOOR_LEVEL=11 RAR_GRAFIC_FLOOR_AUDIT=1
    fi
    export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
    export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
    export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
    { time "${mpi[@]}" ./ramses_final3d effective.nml </dev/null > run.log 2>&1; } 2> timing.txt
    logs=(run.log)
fi
shopt -s nullglob
dumps=(output_[0-9]* backup_*)
test "${#dumps[@]}" = 0
for f in "${logs[@]}"; do
    test -f "$f"
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
done
unset LD_LIBRARY_PATH
if [[ $model == q ]];then
    "$py" -sB peak_dual_mask.py "$audit" "$gravity" > summary.json
else
    grep -Eq 'Main step=[[:space:]]*1 ' run.log
    grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
    if [[ $last == 14 ]];then
        awk '/RAR_GRAFIC_INIT_REFMAP_V1/{if ($2!=9+n || $3!=18) exit 1; n++} END{if(n!=6) exit 1}' run.log
    fi
    if [[ $floor_mode == floor ]];then
        "$py" -IB - > floor.json <<'PY'
import json, re
from pathlib import Path
lines = Path("run.log").read_text().splitlines()
start, = [i for i,s in enumerate(lines) if "Starting time integration" in s]
fine, = [i for i,s in enumerate(lines) if re.search(r"Fine step=\s+0\s",s)]
stop, = [i for i,s in enumerate(lines) if re.search(r"Main step=\s+1\s",s)]
assert start < fine < stop
masks = json.loads(Path("masks.json").read_text())
counts = {int(k):v["marked"] for k,v in masks.items() if int(k)<11}
coverage = json.loads(Path("coverage.json").read_text())
expected = coverage["budget"]["grids"]["11"]
if coverage["mode"]=="pilot":
    assert counts == {8:13637,9:101197,10:778272} and expected==851393
else:
    assert coverage["mode"]=="ellipsoid"
    assert counts[10]==coverage["previous_grids"]["11"]["new"]
    assert counts[10]>=778272 and expected>=counts[10]
records = []
for i,s in enumerate(lines):
    if 'RAR_GRAFIC_FLOOR_V2' not in s:
        continue
    step,level,required,once,missing,duplicate=map(int,s.split('RAR_GRAFIC_FLOOR_V2')[1].split())
    assert required==counts[level]==once and missing==duplicate==0
    records.append(dict(line=i+1,step=step,level=level,required=required,once=once,missing=missing,duplicate=duplicate))
assert len(records)==6
for step,lo,hi in ((0,start,fine),(1,fine,stop)):
    assert {r['level'] for r in records if r['step']==step and lo<r['line']<=hi}==set(counts)
grids = [int(m[1]) for s in lines if (m:=re.search(r'Level\s+11 has\s+(\d+) grids',s))]
assert len(grids)==2 and grids[0]==expected and grids[-1]>=counts[10]
print(json.dumps(dict(records=records,first_fine_step_line=fine+1,L11_grids=grids),indent=2))
PY
    fi
    total=$("$py" -sB lcdm_peak_l13_gate.py audit)
    "$py" -sB g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
    mkdir base
    for f in base_tree_audit_rank*.txt;do ln -s "../$f" "base/${f/base_tree/sink_tree}";done
    "$py" -sB lcdm_peak_base_tree.py merged > base_summary.json
fi
"$py" -sB peak_tier_audit.py post "$model" "$geometry" > checked.json
if [[ $label == n ]];then
    "$py" -IB - <<'PY'
import json
from pathlib import Path
p=Path("checked.json")
d=json.loads(p.read_text())
assert d["model"]=="q"
d["model"]="n"
p.write_text(json.dumps(d,indent=2)+"\n")
PY
fi
"$py" -IsB -c 'from pathlib import Path; assert sum(p.stat().st_size for p in Path(".").iterdir() if p.is_file()) < 8*1024**3'
sha256sum --strict --status -c inputs.sha256
sha256sum "${logs[@]}" *_tree_audit_rank*.txt > logs.sha256
if [[ $sample == sample ]];then
    "$py" -sB sample.py "$label" "$SLURM_NTASKS" > sample.json
    sha256sum initial_force_*.bin >>logs.sha256
fi
sha256sum job.sbatch runner.sh revision.txt jobid.txt staged.sha256 AUDITED effective.nml output_policy.txt timing.txt inputs.sha256 logs.sha256 *.json > artifacts.sha256
echo "TIER_STEP_VERIFIED $label" > COMPLETE
