# Source from the isolated CPU jobs after the pinned checkout and module setup.
# Common modules in the project's radiation-free CPU configuration link these objects.
helpers='dust_pah_atomization.o dust_pah_hydrogen.o dust_pah_live_model.o dust_pah_radiation.o dust_stochastic.o snrt_dust_contract.o snrt_dust_ir.o snrt_moving_scatter.o'
args=(NVECTOR=32 HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 "SNRT_MODOBJ=$helpers")
printf '%s\n' "${args[@]}" > build_options.txt
python=/home/kjhan/miniconda3/bin/python
exe=$root/source/bin/ramses_final3d
build_solver() {
# Reuse the CPU hydro kernel from Grammar build 1602168. Intel's front end
# exceeded 8 GiB for this single file even with optimization disabled.
donor=$base/builds/disc_map_1602168
test -f "$donor/COMPLETE"
test "$(git -C "$donor/source" rev-parse HEAD)" = 29b3889c3d95520f2a027f0f2f10bc41ee1ea1ac
for spec in build_options.txt modules.txt compiler.txt; do cmp "$spec" "$donor/$spec"; done
for src in patch/cuRamses/{umuscl.kjhan,hydro_commons}.f90 \
           patch/lagRamses/{amr_parameters.jaehyun,hydro_parameters,dust_mass_physics}.f90; do
    cmp "source/$src" "$donor/source/$src"
done
kernel=' -c ../patch/cuRamses/umuscl.kjhan.f90 -o umuscl.kjhan.o'
make -n -C source/bin "${args[@]}" umuscl.kjhan.o > kernel_build_plan.txt
grep -F "$kernel" kernel_build_plan.txt > kernel_command.txt
cmp kernel_command.txt <(grep -F "$kernel" "$donor/make.log")
cp "$donor/source/bin/umuscl.kjhan.o" source/bin/
printf '%s  %s\n' 5ccf5ff457a8124952940fbea4157f82053a944f8ecbc0feb67353da0ac797d4 \
    source/bin/umuscl.kjhan.o > hydro_object.sha256
sha256sum -c --status hydro_object.sha256
make -C source/bin -j1 -o umuscl.kjhan.o "${args[@]}" > make.log 2>&1
sha256sum -c --status hydro_object.sha256
env -u LD_LIBRARY_PATH "$python" - "$donor/source/bin" <<'PY'
from pathlib import Path
import sys
for name in ("amr_parameters", "const", "hydro_parameters", "dust_mass_physics"):
    mod = name + ".mod"
    old, new = [(base / mod).read_bytes() for base in (Path(sys.argv[1]), Path("source/bin"))]
    # Intel 2025.3 stores a four-byte build timestamp at offset 48.
    if len(new) < 52 or old[:48] != new[:48] or old[52:] != new[52:]:
        raise ValueError(f"Module interface changed for the archived kernel: {mod}")
PY
}
