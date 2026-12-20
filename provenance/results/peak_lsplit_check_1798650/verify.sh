/home/kjhan/miniconda3/bin/python -IsB - "$measured" "$first_a" "$step" <<'PY'
import math,sys
from pathlib import Path
a,first=map(float,sys.argv[1:3])
if sys.argv[3]=="320":
    previous=float(Path("first_epoch.txt").read_text())
    assert math.isclose(previous,first,rel_tol=1e-11) and first<a
if Path("clock.json").exists():
    import json
    clock = json.loads(Path("clock.json").read_text())
    target = clock["scale_factors"]["320"]
    assert target == clock["scheduled"] and math.isclose(a,target,rel_tol=1.e-11)
    a = target
Path("epoch.txt").write_text(repr(a)+"\n")
PY
target=$(cat epoch.txt)
sed -e 's/^  nstepmax=1$/  nstepmax='"$step"'\n  aexp_step_limit=0.0025/' \
    -e 's/^  slope_type=2$/  slope_type=1/' \
    -e "s/^  aout=1.1$/  match_aout=.true.\n  aout=$target/" "$prior/effective.nml" > candidate.nml
if [[ $producer == 1796621 ]]; then
    cmp candidate.nml effective.nml
    sha256sum --strict --status -c approved.sha256
else
    mv candidate.nml effective.nml
fi
for setting in nrestart=0 nstepmax=$step noutput=1 "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    match_aout=.true. aexp_step_limit=0.0025 slope_type=1 hydro=.true. cosmo=.true. use_mond=.false. use_fftw=.true. cooling=.true. metal=.true. \
    pic=.true. poisson=.true. haardt_madau=.true. sink=.true. agn=.true. smbh=.true. sink_AGN=.true. \
    eps_star=0.01 create_sinks=.true. levelmin=8 levelmax=15 rar_birth_level=14 gamma=1.666666666666667d0 \
    radiation_transport=\'none\' agn_coarse_dump=.false. rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
if [[ $step = 320 ]]; then
    sed -e 's/^  nstepmax=160$/  nstepmax=320/' -e "s/^  aout=.*/  aout=$target/" "$first/effective.nml" | cmp - effective.nml
fi
grep -Fq "feedback_mode='channel_resolved'" effective.nml
