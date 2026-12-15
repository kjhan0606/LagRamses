#!/bin/bash
#SBATCH --job-name=rar-g434-density-reader
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_density_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_density_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/lcdm_g434_multifluid_l12_1594575
template=$project/configs/lcdm_grafic_n256_reader_preflight_20261103.nml.in
build=$base/builds/rar_ic_density_diag_20261111
source_revision=632d466645a66dabb79f8349cd7a8b0224cbeefa
executable_sha=1f9b29d95bfbc2e5c7f83948a6d2cd011640366c3ad493178c562c65d5fab4e5
template_sha=b8782fd4e0e06eae478c97d4206c22a10370c0b9747d2187eca9a15ac56658fd
run_name=lcdm_g434_l12_density_reader
coverage_revision=
reader_revision=
postprocess=
early_start=0
detailed=0
thermal=0
metal=.false.
analysis_inputs=()
layout_args=()
clock_args=()
control_args=()
element_args=()
clock_mode=
export RAR_COOLING_FRW_INTEGRAL=0
clock_variant=
zero_args=()
fixed_build=
if [[ "${1:-}" == --fixed-reader ]]; then
    [[ $# == 5 && $3 == 1746560 && $4 =~ ^[1-9][0-9]*$ && $5 =~ ^[0-9a-f]{64}$ ]]
    fixed_build=$base/builds/g434_fixed_$4
    fixed_sha=$5
    set -- --enclosing-z99 "$2" "$3"
fi
birth_build=
if [[ "${1:-}" == --birth-reader ]]; then
    [[ $# == 5 && $3 == 1746560 && $4 =~ ^[1-9][0-9]*$ && $5 =~ ^[0-9a-f]{64}$ ]]
    birth_build=$base/builds/g434_birth_$4
    birth_sha=$5
    set -- --enclosing-z99 "$2" "$3"
fi
if [[ "${1:-}" == --clock-* ]]; then
    [[ $# -ge 5 && $3 == 1746560 && $4 =~ ^[1-9][0-9]*$ && $5 =~ ^[0-9a-f]{64}$ ]]
    clock_build=$base/builds/g434_clock_$4
    clock_sha=$5
    case "$1" in
        --clock-endpoint|--clock-integrated)
            [[ $# == 5 ]]
            clock_mode=${1#--clock-}
            set -- --enclosing-z99-thermal "$2" "$3"
            ;;
        --clock-integrated-metal|--clock-integrated-primordial|--clock-integrated-lowz|--clock-integrated-zeroz)
            [[ $# == 6 && $6 =~ ^[1-9][0-9]*$ ]]
            clock_mode=integrated
            clock_variant=${1#--clock-integrated-}
            if [[ $clock_variant == lowz || $clock_variant == zeroz ]]; then
                element_args=(--lowz)
                if [[ $clock_variant == zeroz ]]; then zero_args=(--zero); fi
                set -- --enclosing-z99-metal "$2" "$3" "$6"
            else
                set -- "--enclosing-z99-$clock_variant" "$2" "$3" "$6"
            fi
            ;;
        *) exit 2 ;;
    esac
    if [[ $clock_mode == integrated ]]; then export RAR_COOLING_FRW_INTEGRAL=1; fi
fi
check_group434_mass() {
    python3 -B -c 'import json,sys
with open(sys.argv[1]) as stream:
    audit = json.load(stream)["gas_mass_audit"]
if audit["within_initial_interval"] is not True:
    raise SystemExit("Review the global gas mass change in "+sys.argv[1])' "$1"
}
if [[ "${1:-}" == --enclosing-z99-primordial ]]; then
    [[ "$#" == 4 ]]
    element_args=(--primordial)
    set -- --enclosing-z99-metal "$2" "$3" "$4"
fi
if [[ "${1:-}" == --enclosing-z99-metal ]]; then
    [[ "$#" == 4 && "$4" =~ ^[1-9][0-9]*$ ]]
    control=$base/runs/lcdm_g434_l12_enclosing_z99_thermal_$4
    if [[ -n "$clock_variant" ]]; then
        control=$base/runs/lcdm_g434_l12_enclosing_z99_clock_integrated_$4
        grep -Fxq integrated "$control/clock_mode.txt"
        cmp "$clock_build/revisions.txt" "$control/build_revisions.txt"
    fi
    test ! -e "$control/FAILED"
    grep -Fxq 'RAMSES_dumps=0' "$control/COMPLETE"
    grep -Fxq '  metal=.false.' "$control/effective.nml"
    test -s "$control/scalar_inventory.json"
    (cd "$control" && sha256sum -c --status artifacts.sha256 && sha256sum -c --status inputs.sha256)
    check_group434_mass "$control/scalar_inventory.json"
    control_args+=("$control")
    set -- "$1" "$2" "$3"
fi
if [[ "$#" -eq 2 && "$1" == --coverage ]]; then
    coverage_revision=$2
    reader_revision=$coverage_revision
    run_name=lcdm_g434_l12_coverage
elif [[ "$#" -eq 3 && "$1" =~ ^--enclosing(-detail|-thermal|-z99|-z99-thermal|-z99-metal)?$ ]]; then
    reader_revision=$2
    [[ "$3" =~ ^[1-9][0-9]*$ ]]
    if [[ "$1" == --enclosing-z99* ]]; then
        early_start=1
        ic=$base/initial_conditions/lcdm_g434_enclosing_z99_$3
    else
        postprocess=$base/analysis/lcdm_g434_enclosing_audit_$3
        ic=$base/initial_conditions/lcdm_g434_multifluid_l12_enclosing_1596136
    fi
    run_name=lcdm_g434_l12_enclosing_reader
    if [[ "$1" != --enclosing ]]; then
        detailed=1
        run_name=lcdm_g434_l12_enclosing_detail
        build=$project/build/rar_ic_density_detail_cf884fa
        source_revision=cf884fa669782cf38b48424d0c011dd8ea7315df
        executable_sha=1a8ce92bd0cc8197b5937c3f2cbf753a7aac9dd0d7fccf3703e8edb56e1b02f5
    fi
    if [[ "$1" == --enclosing-thermal || "$1" == --enclosing-z99-thermal || "$1" == --enclosing-z99-metal ]]; then
        thermal=1
        run_name=lcdm_g434_l12_enclosing_thermal
        build=$project/build/rar_cooling_level_d6a7f13
        source_revision=d6a7f13f5b843422a20b01a9d836114fb86b0752
        executable_sha=1c0899fa6fd11c1c26b78f0e3965c08e45c33d7f555968a17c4113d9b22c76fe
    fi
    if (( early_start )); then
        run_name=lcdm_g434_l12_enclosing_z99_reader
        if (( thermal )); then
            test "$3" = 1746560
            run_name=lcdm_g434_l12_enclosing_z99_thermal
            if [[ "$1" == --enclosing-z99-metal ]]; then
                run_name=lcdm_g434_l12_enclosing_z99_metal
                metal=.true.
            fi
        fi
    fi
elif [[ "$#" -ne 0 ]]; then
    printf 'usage: %s [--coverage FULL_GIT_REVISION | {--enclosing|--enclosing-detail|--enclosing-thermal|--enclosing-z99|--enclosing-z99-thermal|--enclosing-z99-metal|--enclosing-z99-primordial} FULL_GIT_REVISION IC_OR_AUDIT_JOB_ID [THERMAL_JOB_ID_FOR_METAL]]\n' "$0" >&2
    exit 2
fi
if [[ "$#" -gt 0 ]]; then
    [[ "$reader_revision" =~ ^[0-9a-f]{40}$ ]]
    test "$(git -C "$repo" rev-parse "$reader_revision^{commit}")" = "$reader_revision"
    cmp "$0" <(git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_l12_density_reader.sbatch")
fi
if [[ ${element_args[0]:-} == --primordial ]]; then run_name=lcdm_g434_l12_enclosing_z99_primordial; fi
if [[ -n "$birth_build" ]]; then
    build=$birth_build
    run_name=lcdm_g434_l12_enclosing_z99_birth_reader
    source_revision=9caad93707e30ecb12ce3e29449a0a46832f3b20
    executable_sha=$birth_sha
    test ! -e "$build/FAILED"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE "$build/COMPLETE"
    grep -Fxq "source=$source_revision" "$build/revisions.txt"
    cmp "$build/job.sbatch" <(git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_birth_build.sbatch")
    (cd "$build" && sha256sum -c --status physics_sources.sha256)
    for unit in init_flow_fine init_part; do
        cmp "$build/source/patch/lagRamses/$unit.f90" <(git -C "$repo" show "$source_revision:patch/lagRamses/$unit.f90")
    done
fi
if [[ -n "$fixed_build" ]]; then
    build=$fixed_build
    run_name=lcdm_g434_l12_enclosing_z99_fixed_reader
    executable_sha=$fixed_sha
    test ! -e "$build/FAILED"
    grep -Fxq G434_FIXED_BUILD_COMPLETE "$build/COMPLETE"
    grep -Fxq "reader=$source_revision" "$build/revisions.txt"
    cmp "$build/job.sbatch" <(git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_fixed_build.sbatch")
    cmp "$build/build_parity.py" <(git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_build_parity.py")
    python3 -B "$build/build_parity.py" "$build" | cmp - "$build/build_parity.json"
    cmp "$build/fixed_map.patch" <(git -C "$repo" show "$reader_revision:provenance/tools/g434_fixed_map.patch")
fi
cooling_revision=$source_revision
if [[ -n "$clock_mode" ]]; then
    build=$clock_build
    executable_sha=$clock_sha
    cooling_revision=423a03bfffe88b02e3a299721de3482cde1a0a22
    run_name=lcdm_g434_l12_enclosing_z99_clock_$clock_mode
    if [[ -n "$clock_variant" ]]; then run_name=${run_name}_$clock_variant; fi
    test ! -e "$build/FAILED"
    grep -Fxq G434_CLOCK_BUILD_COMPLETE "$build/COMPLETE"
    grep -Fxq "reader=$source_revision" "$build/revisions.txt"
    grep -Fxq "cooling=$cooling_revision" "$build/revisions.txt"
    clock_args+=(--clock "$clock_mode")
fi
root=$base/runs/${run_name}_${SLURM_JOB_ID:?}

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
test -f "$build/COMPLETE"
if (( detailed )); then (cd "$build" && sha256sum -c PAYLOAD.sha256 --status); fi
if (( detailed )) && [[ -z "$birth_build" ]]; then
    test "$(git -C "$repo" show "$source_revision:patch/lagRamses/init_flow_fine.f90" | sha256sum | cut -d ' ' -f1)" = \
        "$(cat "$build/init_flow_fine.sha256")"
fi
if (( thermal )); then
    test "$(git -C "$repo" show "$cooling_revision:patch/cuRamses/cooling_fine.kjhan.f90" | sha256sum | cut -d ' ' -f1)" = \
        "$(cat "$build/cooling_fine.sha256")"
fi
if (( early_start )); then
    grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE "$ic/COMPLETE"
    field_manifest=$ic/artifacts.sha256
elif [[ -n "$postprocess" ]]; then
    grep -Fxq 'read_only_IC_analysis=complete' "$postprocess/COMPLETE"
    grep -Fxq 'source_job=1596136' "$postprocess/output_policy.txt"
    grep -Fxq "source_path=$ic" "$postprocess/output_policy.txt"
    test "$(readlink -f "$postprocess/ics")" = "$(readlink -f "$ic/ics")"
    (cd "$postprocess" && sha256sum -c artifacts.sha256 --status)
    field_manifest=$postprocess/source_fields.sha256
else
    grep -Fxq 'generation=complete' "$ic/COMPLETE"
    field_manifest=$ic/artifacts.sha256
fi
if [[ -z "$clock_mode$birth_build$fixed_build" ]]; then grep -Fxq "commit $source_revision" "$build/source.txt"; fi
free_bytes=$(df -B1 "$base" | awk 'END {print $4}')
test "$free_bytes" -ge 536870912000
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cp -p "$0" "$root/job.sbatch"
if [[ -n "$clock_mode" ]]; then
    cp "$build/revisions.txt" "$root/build_revisions.txt"
    printf '%s\n' "$clock_mode" > "$root/clock_mode.txt"
    analysis_inputs+=(build_revisions.txt clock_mode.txt)
fi
cp -p "$build/ramses_final3d" "$root/ramses_final3d"
cp -p "$template" "$root/template.nml.in"
(cd "$root" && printf '%s  %s\n' "$executable_sha" ramses_final3d "$template_sha" template.nml.in |
    sha256sum -c --status)
printf '%s\n' "$source_revision" > "$root/solver_revision.txt"
printf 'IC_source=%s\nchecksum_manifest=%s\npostprocessing=%s\n' "$ic" "$field_manifest" "$postprocess" \
    > "$root/ic_source.txt"
awk '{sub(/^\.\//, "", $2)}
     $2 ~ /^ics\/level_0(08|09|10|11|12)\/ic_(refmap|deltab|vel[bc][xyz]|posc[xyz]|pvar_00001)$/ {print $1 "  " $2}' \
    "$field_manifest" > "$root/selected_inputs.sha256"
awk 'seen[$2]++ {exit 1} END {if (NR != 60) exit 1}' "$root/selected_inputs.sha256"
(cd "$ic" && sha256sum -c "$root/selected_inputs.sha256" --status)

if (( early_start )); then
    test ! -e "$ic/FAILED"
    awk '$2 ~ /^(geometry_z49|geometry_z99|trace_density)\.json$/ {print}' "$field_manifest" > "$root/raw_reports.sha256"
    awk 'seen[$2]++ {exit 1} END {if (NR != 3) exit 1}' "$root/raw_reports.sha256"
    (cd "$ic" && sha256sum -c "$root/raw_reports.sha256" --status)
    git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_raw_check.py" > "$root/lcdm_g434_raw_check.py"
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -B "$root/lcdm_g434_raw_check.py" "$ic" > "$root/raw_check.json"
    cp "$ic/geometry_z99.json" "$root/geometry_z99.json"
    (cd "$root" && grep '  geometry_z99.json$' raw_reports.sha256 | sha256sum -c --status)
    for tool in lcdm_compare_start_density_floors.py lcdm_g434_reader_check.py lcdm_g434_mode_pairs.py lcdm_g434_convergence.py; do
        git -C "$repo" show "$reader_revision:provenance/tools/$tool" > "$root/$tool"
        analysis_inputs+=("$tool")
    done
    awk '$2=="g434/music.conf_log.txt" || $2=="g434/input_powerspec.txt" || $2=="200/transfer_z99.dat"' \
        "$field_manifest" > "$root/transfer_inputs.sha256"
    awk 'seen[$2]++ {exit 1} END {if (NR != 3) exit 1}' "$root/transfer_inputs.sha256"
    (cd "$ic" && sha256sum -c "$root/transfer_inputs.sha256" --status)
    env -u LD_LIBRARY_PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        /home/kjhan/miniconda3/bin/python3 -B "$root/lcdm_g434_convergence.py" "$ic" > "$root/density_velocity.json"
    analysis_inputs+=(transfer_inputs.sha256 density_velocity.json)
    analysis_inputs+=(geometry_z99.json raw_reports.sha256 lcdm_g434_raw_check.py raw_check.json)
fi

if (( early_start )); then
    git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_metal_layout.py" > "$root/lcdm_g434_metal_layout.py"
    analysis_inputs+=(lcdm_g434_metal_layout.py)
fi
if [[ ${element_args[0]:-} == --lowz ]]; then
    (cd "$root" && printf '%s  selected_inputs.sha256\n' \
        1da0fcbca1c362bd7c820d1eeea85b0025dc57a2065d5918da48fc1a56aa31f3 | sha256sum -c --status)
    git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_lowz.py" > "$root/lcdm_g434_lowz.py"
    (cd "$root" && python3 -B - "$ic" "$clock_variant" <<'PYLOW'
import sys
from pathlib import Path
from lcdm_g434_lowz import LEVELS, reader_fields, stage, uniform_files
stage(Path.cwd(),Path(sys.argv[1]))
for level in LEVELS:
    uniform_files(Path(f"ic{level}"),reader_fields(sys.argv[2]=="zeroz"))
PYLOW
    sha256sum ic{8,9,10,11,12}/ic_pvar_0000{1,2,3,6} > lowz.sha256)
    analysis_inputs+=(lcdm_g434_lowz.py lowz.sha256)
elif [[ "$metal" == .true. ]]; then
    python3 -B "$root/lcdm_g434_metal_layout.py" "$root" "$ic" "${element_args[@]}"
    if (( ${#element_args[@]} )); then
        (cd "$root" && sha256sum ic{8,9,10,11,12}/ic_pvar_0000{2,3} > primordial.sha256)
        analysis_inputs+=(primordial.sha256)
    fi
else
    for level in 8 9 10 11 12; do
        printf -v padded '%03d' "$level"
        ln -s "$ic/ics/level_$padded" "$root/ic$level"
    done
fi

# Keep the tested group 205 hydro reader physics.
# The extra rank and memory headroom covers the larger level-12 region.
# Fixed capacities turn insufficient headroom into an explicit failed run.
awk '
  /initfile\(1\)=/ {for (i=1;i<=5;i++) printf "  initfile(%d)=\047ic%d\047\n", i, i+7; next}
  /nsubcycle=/ {print "  nsubcycle=1,2,2,2,2,2,2,2,2,2,2,2"; next}
  /levelmax=/ {print "  levelmax=12"; next}
  /boxlen=/ {print "  boxlen=1.0"; next}
  /ngridmax=/ {print "  ngridmax=5000000\n  ngridmax_auto=.false."; next}
  /ngridtot=/ {print "  ngridtot=40000000"; next}
  /npartmax=/ {print "  npartmax=32000000\n  npartmax_auto=.false."; next}
  /nparttot=/ {print "  nparttot=256000000"; next}
  /m_refine=/ {print "  ivar_refine=0\n  ic_refmap_fixed=.true.\n  m_refine=100*-1."; next}
  {print}
' "$root/template.nml.in" > "$root/effective.nml"

if [[ -n "$coverage_revision" ]]; then
    sed -i -e 's/^  nstepmax=0$/  nstepmax=8/' \
        -e 's/^  aout=1.1$/  aout=0.022\n  match_aout=.true./' "$root/effective.nml"
    nstepmax=8
    aout=0.022
    grep -Fxq '  match_aout=.true.' "$root/effective.nml"
    for tool in lcdm_g205_spatial_refinement_z49.py lcdm_g434_spatial_refinement.py; do
        git -C "$repo" show "$coverage_revision:provenance/tools/$tool" > "$root/$tool"
        analysis_inputs+=("$tool")
    done
    git -C "$repo" show "$coverage_revision:provenance/results/lcdm_g434_density_reader_1595548/run.log" > "$root/point_trace_initialization.log"
    analysis_inputs+=(point_trace_initialization.log)
    printf '%s\n' "$coverage_revision" > "$root/analysis_revision.txt"
    analysis_inputs+=(analysis_revision.txt)
else
    nstepmax=0
    aout=1.1
fi
if (( detailed )); then
    git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_density_floor_summary.py" > "$root/lcdm_g434_density_floor_summary.py"
    cp -p "$build/PAYLOAD.sha256" "$root/solver_build_payload.sha256"
    printf '%s\n' "$build" > "$root/solver_binary_source.txt"
    analysis_inputs+=(lcdm_g434_density_floor_summary.py solver_build_payload.sha256 solver_binary_source.txt)
fi

cooling=.false.
haardt_madau=.false.
summary_arguments=(--expected-redshift 49)
if (( early_start )); then summary_arguments=(--expected-redshift 99); fi
if (( thermal )); then
    cooling=.true.
    haardt_madau=.true.
    sed -i -e 's/^  cooling=.false.$/  cooling=.true./' \
        -e 's/^  haardt_madau=.false.$/  haardt_madau=.true./' \
        -e '/^  haardt_madau=.true.$/a\  cooling_method=\x27original\x27\n  cooling_varmax=4.0d0\n  J21=0.0d0\n  z_reion=8.5d0' \
        "$root/effective.nml"
    for setting in "cooling_method='original'" 'cooling_varmax=4.0d0' 'J21=0.0d0' 'z_reion=8.5d0'; do
        grep -Fxq "  $setting" "$root/effective.nml"
    done
    summary_arguments+=(--require-thermal-budget)
    if (( early_start )); then
        if [[ "$metal" == .true. ]]; then
            sed -i 's/^  metal=.false.$/  metal=.true./' "$root/effective.nml"
            layout_args+=(--metal)
        fi
        git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_metal_pair.py" > "$root/lcdm_g434_metal_pair.py"
        analysis_inputs+=(lcdm_g434_metal_pair.py)
        if [[ "$metal" == .true. ]]; then
            sed 's/^  metal=.false.$/  metal=.true./' "$control/effective.nml" | cmp - "$root/effective.nml"
            cmp "$control/ramses_final3d" "$root/ramses_final3d"
            sha256sum "$control/artifacts.sha256" > "$root/control.sha256"
            analysis_inputs+=(control.sha256)
        fi
        reference=provenance/results/lcdm_g434_enclosing_z99_1746560/reader_1746923
        git -C "$repo" show "$reader_revision:$reference/reader_density_check.json" > "$root/baseline_density.json"
        git -C "$repo" show "$reader_revision:$reference/effective.nml" > "$root/baseline.nml"
        git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_thermal_pair.py" > "$root/lcdm_g434_thermal_pair.py"
        env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -B "$root/lcdm_g434_thermal_pair.py" "$root" "${layout_args[@]}" "${clock_args[@]}" --settings
        analysis_inputs+=(baseline_density.json baseline.nml lcdm_g434_thermal_pair.py)
    fi
fi

for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'poisson=.true.' \
    'sink=.false.' 'rt=.false.' "radiation_transport='none'" 'dust_mass_enabled=.false.' \
    "cooling=$cooling" "haardt_madau=$haardt_madau" 'neq_chem=.false.' 'self_shielding=.false.' \
    "metal=$metal" 't_star=0.0' 'eps_star=0.0' 'use_fftw=.true.' 'use_mond=.false.' \
    'levelmin=8' 'levelmax=12' 'boxlen=1.0' 'ivar_refine=0' 'ic_refmap_fixed=.true.' \
    "nstepmax=$nstepmax" 'noutput=1' "aout=$aout" 'tout=1.0d100' "outformat='hdf5'" \
    'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq "  $setting" "$root/effective.nml"
done
if (( early_start )); then
    git -C "$repo" show "$reader_revision:provenance/tools/lcdm_g434_headers.py" > "$root/lcdm_g434_headers.py"
    python3 -B "$root/lcdm_g434_headers.py" "$root" "${layout_args[@]}" "${element_args[@]}" > "$root/header_audit.json"
    if [[ ${element_args[0]:-} == --lowz ]]; then
        (cd "$root" && python3 -B -c 'import json,pathlib,sys,lcdm_g434_lowz as z
print(json.dumps(z.check(pathlib.Path.cwd(),zero=sys.argv[1]=="zeroz"),indent=2))' "$clock_variant" > scalar_layout.json)
    else
        python3 -B "$root/lcdm_g434_metal_layout.py" "$root" --preflight "${element_args[@]}" > "$root/scalar_layout.json"
    fi
    analysis_inputs+=(lcdm_g434_headers.py header_audit.json scalar_layout.json)
fi
if [[ -n "$birth_build$fixed_build" ]]; then
    reference=provenance/results/lcdm_g434_enclosing_z99_1746560/reader_1746923
    (cd "$root" && printf '%s  %s\n' \
        afaa2458a64bcebdbeef98b53c252971568db1e6d64cb8e8f0d06677eff48089 effective.nml \
        1da0fcbca1c362bd7c820d1eeea85b0025dc57a2065d5918da48fc1a56aa31f3 selected_inputs.sha256 | sha256sum -c --status)
    for name in effective.nml selected_inputs.sha256; do
        cmp "$root/$name" <(git -C "$repo" show "$reader_revision:$reference/$name")
    done
    git -C "$repo" show "$reader_revision:$reference/run.log.gz" > "$root/reference_1746923.log.gz"
    git -C "$repo" show "$reader_revision:$reference/reader_density_check.json" > "$root/reference_density.json"
    for name in lcdm_g434_birth_reader.py lcdm_g434_metal_pair.py; do
        git -C "$repo" show "$reader_revision:provenance/tools/$name" > "$root/$name"
        analysis_inputs+=("$name")
    done
    if [[ -n "$fixed_build" ]]; then
        cp "$build/applied.patch" "$root/applied.patch"
        cp "$build/build_parity.json" "$root/build_parity.json"
        analysis_inputs+=(applied.patch build_parity.json)
    fi
    cp "$build/revisions.txt" "$root/build_revisions.txt"
    analysis_inputs+=(reference_1746923.log.gz reference_density.json build_revisions.txt)
fi
printf '%s\n' "$root/effective.nml" > "$root/effective_namelist_path.txt"
if [[ -n "$coverage_revision" ]]; then
    printf 'purpose=measure early spatial coverage of fine and coarse CDM particles\nnstepmax=8; noutput=1; aout=0.022 (z=44.4545); match_aout=true\ntout=1.0d100; foutput=fbackup=1000000000\nexpected_RAMSES_dumps=1\nexpected_dump_bytes=20900000000..28100000000\npostrun_dump_budget_bytes=51539607552\n' > "$root/output_policy.txt"
else
    printf 'purpose=level-12 hydro initialization density diagnostic\nnstepmax=0 (initial coarse step possible)\nnoutput=1; aout=1.1; tout=1.0d100; foutput=fbackup=1000000000\nexpected_RAMSES_dumps=0\n' > "$root/output_policy.txt"
fi
if [[ -n "$clock_mode" ]]; then
    echo "cooling_clock=$clock_mode" >> "$root/output_policy.txt"
fi
if (( detailed )); then printf 'density_detail=required\n' >> "$root/output_policy.txt"; fi
if (( early_start )); then printf 'expected_initial_redshift=99\n' >> "$root/output_policy.txt"; fi
if (( thermal )); then
    printf 'thermal=original_equilibrium_cooling_and_background_heating\nreionization_z=8.5\nthermal_level_summary=required\n' \
        >> "$root/output_policy.txt"
fi
if [[ ${element_args[0]:-} == --lowz ]]; then
    (cd "$root" && sha256sum -c --status lowz.sha256)
    if [[ "$clock_variant" == zeroz ]]; then z_label=0; else z_label=2^-26; fi
    echo "fixed composition O=Z=$z_label H=0.75 He=0.25-Z mask=18 no stellar or AGN sources" >> "$root/output_policy.txt"
elif [[ "$metal" == .true. ]]; then
    echo 'metal=reader default; passive mask in slot 18; no stellar or AGN sources' >> "$root/output_policy.txt"
fi
if [[ ${element_args[0]:-} == --primordial ]]; then
    (cd "$root" && sha256sum -c --status primordial.sha256)
    echo 'primordial_mass_fractions=0.76,0.24; slots=7,8' >> "$root/output_policy.txt"
fi
printf 'minimum_free_bytes=536870912000\nfree_bytes_before=%s\n' "$free_bytes" >> "$root/output_policy.txt"
(cd "$root" && sha256sum ramses_final3d effective.nml template.nml.in job.sbatch solver_revision.txt \
    effective_namelist_path.txt output_policy.txt ic_source.txt selected_inputs.sha256 "${analysis_inputs[@]}" > inputs.sha256)

export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
if (( thermal )); then
    unset RAR_COOLING_COMMIT_LEDGER
    export RAR_COOLING_LEVEL_SUMMARY=1
    if (( early_start )); then export RAR_GLOBAL_INVENTORY=1; fi
fi
(cd "$root" && srun --mpi=pmi2 --ntasks=8 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1)
for marker in 'Run completed' 'IC/namelist omega_b consistent' \
    'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'IC refinement map fixed'; do
    grep -Fq "$marker" "$root/run.log"
done
if grep -Eiq 'ERROR:|FATAL:|Aborting|GRID_CAPACITY_FIXED|GRID_GROW|WARN: Fine multigrid Poisson failed to converge|NaN/Inf detected|NaN detected|Floating point exception|segmentation fault|\[RAR_AMR_MAP\] source=density' "$root/run.log"; then
    exit 1
fi
if compgen -G "$root/backup_[0-9]*" >/dev/null; then
    exit 1
fi
awk '
    /NaN_CHK/ {
        found++
        line=$0
        for (i=1;i<=3;i++) {
            if (!match(line, /=[[:space:]]*[+-]?[0-9]+/)) exit 1
            value=substr(line, RSTART+1, RLENGTH-1)+0
            if (value != 0) exit 1
            line=substr(line, RSTART+RLENGTH)
        }
    }
    END {if (!found) exit 1}
' "$root/run.log"
grep -F '[RAR_IC_DENSITY] level=' "$root/run.log" > "$root/density_floor_all_passes.txt"
# init_refine initializes gas during each refinement pass, then runs init_flow
# once more on the finished mesh. Retain the last observation at each level.
for level in 8 9 10 11 12; do
    grep -Eq "Level[[:space:]]+$level has[[:space:]]+[1-9][0-9]* grids" "$root/run.log"
    grep -Fq "[RAR_IC_DENSITY] level=$level " "$root/density_floor_all_passes.txt"
    grep -F "[RAR_IC_DENSITY] level=$level " "$root/density_floor_all_passes.txt" | tail -n 1
done > "$root/density_floor_final_pass.txt"
analysis_artifacts=()
if (( early_start )); then
    audit_args=("${element_args[@]}")
    if [[ "$metal" == .false. ]]; then audit_args=(--control); fi
    if [[ ${element_args[0]:-} == --lowz ]]; then
        python3 -B "$root/lcdm_g434_lowz.py" "$root" "${zero_args[@]}" > "$root/metal_layout.txt"
        (cd "$root" && sha256sum -c --status lowz.sha256)
    else
        python3 -B "$root/lcdm_g434_metal_layout.py" "$root" "${audit_args[@]}" > "$root/metal_layout.txt"
    fi
    analysis_artifacts+=(metal_layout.txt)
    if [[ ${element_args[0]:-} == --primordial ]]; then (cd "$root" && sha256sum -c --status primordial.sha256); fi
fi
if (( detailed )); then
    (cd "$root" && env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -B \
        lcdm_g434_density_floor_summary.py run.log density_floor_summary.json "${summary_arguments[@]}")
    analysis_artifacts+=(density_floor_summary.json)
fi
if (( early_start )); then
    (cd "$root" && env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -B \
        lcdm_g434_reader_check.py geometry_z99.json > reader_density_check.json)
    analysis_artifacts+=(reader_density_check.json)
    if [[ -n "$birth_build" ]]; then
        python3 -B "$root/lcdm_g434_birth_reader.py" "$root" > "$root/birth_reader_comparison.json"
        analysis_artifacts+=(birth_reader_comparison.json)
    elif [[ -n "$fixed_build" ]]; then
        python3 -B "$root/lcdm_g434_birth_reader.py" "$root" --fixed > "$root/fixed_reader_comparison.json"
        analysis_artifacts+=(fixed_reader_comparison.json)
    fi
    if (( thermal )); then
        env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -B "$root/lcdm_g434_thermal_pair.py" "$root" "${layout_args[@]}" "${clock_args[@]}" > "$root/thermal_pair.json"
        env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -B "$root/lcdm_g434_metal_pair.py" "$root" "${control_args[@]}" "${element_args[@]}" "${zero_args[@]}" > "$root/scalar_inventory.json"
        analysis_artifacts+=(thermal_pair.json scalar_inventory.json)
        check_group434_mass "$root/scalar_inventory.json"
    fi
fi
snapshots=0
mapfile -t output_dirs < <(compgen -G "$root/output_[0-9]*" || true)
if [[ -n "$coverage_revision" ]]; then
    snapshots=1
    test "${#output_dirs[@]}" -eq "$snapshots"
    test "${output_dirs[0]}" = "$root/output_00001"
    test -f "$root/output_00001/COMPLETE"
    snapshot=output_00001/data_00001.h5
    test -s "$root/$snapshot"
    bytes=$(stat -c %s "$root/$snapshot")
    test "$bytes" -le 51539607552
    (cd "$root" && sha256sum "$snapshot" > snapshot.sha256)
    snapshot_sha256=$(awk 'NR==1 {print $1}' "$root/snapshot.sha256")
    export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    (cd "$root" && env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -B \
        lcdm_g434_spatial_refinement.py "$snapshot" "$snapshot_sha256" spatial_coverage.json \
        --initial-log point_trace_initialization.log)
    printf 'RAMSES_dump_bytes=%s\n' "$bytes" > measured_output.txt
    analysis_artifacts+=(snapshot.sha256 spatial_coverage.json measured_output.txt)
else
    test "${#output_dirs[@]}" -eq 0
fi
(cd "$root" && sha256sum -c inputs.sha256 --status &&
    sha256sum inputs.sha256 run.log density_floor_all_passes.txt density_floor_final_pass.txt \
        "${analysis_artifacts[@]}" > artifacts.sha256 &&
    sha256sum -c artifacts.sha256 --status)
printf 'diagnostic=complete\nphysics_review=required\nRAMSES_dumps=%s\n' "$snapshots" > "$root/COMPLETE"
