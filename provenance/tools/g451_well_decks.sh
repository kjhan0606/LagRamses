#!/bin/bash
# Stage only the two effective namelists. Do not run lagRamses here.
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/g451_step621_l_1804836
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
echo "bb35a4fcf7642dbccf8611a8fd1d33ee6951ccd23be3299bcfc0144b391ac911  $old/effective.nml" | sha256sum --status --strict -c -
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 17179869184
work=$(mktemp -d "$base/runs/g451_well_clock_XXXXXXXX")
cd "$work"
mkdir extend step621
for stage in extend step621; do
    if [[ $stage == extend ]]; then number=3; last=573; else number=4; last=773; fi
    file=$stage/effective.nml
    sed -e "s/nrestart=3$/nrestart=$number/" -e "s/nstepmax=1084$/nstepmax=$last/" \
        -e 's/aout=0.020007157295233967$/aout=1.1/' "$old/effective.nml" >"$file"
    for key in nrestart=$number nstepmax=$last noutput=1 aout=1.1 tout=1.0d100 fbackup=1000000000 \
        foutput=1000000000 levelmin=8 levelmax=20 'nsubcycle=13*1' ngridtot=40000000 nparttot=256000000 \
        cosmo=.true. pic=.true. hydro=.true. poisson=.true. use_fftw=.true. use_mond=.false. \
        abort_on_mg_nonconvergence=.true. maxiter_fine=100 "riemann='hllc'" \
        metal=.true. cooling=.true. haardt_madau=.true. eps_star=0.01 sink_AGN=.true. agn=.true. \
        rt=.false. "radiation_transport='none'" dust_mass_enabled=.false.; do
        test "$(sed 's/^[[:space:]]*//' "$file"|grep -Fxc "$key")" = 1
    done
done
cmp extend/effective.nml "$base/runs/g451_force_clock_1900095/effective.nml"
cat >decks.sha256 <<EOF
7a3f6999686428872a383257ae4a68bda0667a13fd070812f18304a9133ad153  extend/effective.nml
599512e69ff9d07a368d7f660c65877222bc099da7bf8a518f1182059a44812b  step621/effective.nml
EOF
sha256sum --strict --status -c decks.sha256
cat >policy.txt <<EOF
G451 Lambda CDM. At most two diagnostic updates. Measure each state before hydro advection.
$work/extend/effective.nml from step 572, nrestart=3, nstepmax=573.
$work/step621/effective.nml from step 772, nrestart=4, nstepmax=773.
At each epoch noutput=1 with unreachable aout=1.1 (z=-0.09091) and tout=1.0d100.
foutput=fbackup=1000000000. No snapshots or backups, zero new dump bytes.
The inputs occupy 17016522480 and 17004660696 bytes per HDF5 dump.
Free at staging $free bytes. Require 16 GiB free, including at most 11.32 GB of temporary data.
Use eight ranks with the saved Hilbert ownership and 16 GiB per CPU.
The periodic AMR mesh has levels 8 to 20. The selected gas is on level 12.
Keep the original FFTW base solve, fine multigrid with abort on failure and HLLC.
The gas has gamma 5/3, metal cooling, a Haardt-Madau UV prescription, stellar enrichment,
stellar feedback and AGN enabled. The two saved epochs have no stars or sinks.
Dust and radiative transfer are off. This test does not continue the failed later trajectory.
EOF
cat policy.txt
echo "$work"
