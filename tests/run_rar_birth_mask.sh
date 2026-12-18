#!/bin/bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
src=$repo/patch/lagRamses
tmp=$(mktemp -d /tmp/rar-birth.XXXXXXXX)
cd "$tmp"
# Compile the actual selection routine with the CPU layout of the zoom.
cat > fixture.f90 <<'F90'
module amr_commons
  use amr_parameters, only: rar_birth_level,rar_composite_birth,delayed_cooling,sf_virial,aton,use_sgs
end module
module poisson_commons
  logical::qh_zoom_tracer=.false.
  integer,parameter::qh_zoom_slot=18
end module
module hydro_commons
  integer,parameter::nvar=18,nelt=0,nhydro=5,nener=0,imetal=6,ichem=7,idelay=7,ivirial=7,ixion=7,isgs=7
  logical::metal=.true.
end module
module stellar_enrichment_config
  integer,parameter::n_stellar_elements=11
contains
  logical function use_channel_resolved_feedback()
    use_channel_resolved_feedback=.true.
  end function
end module
F90
sed -n '/^subroutine agn_select_scalar_fields(/,/^end subroutine agn_select_scalar_fields/p' \
  "$src/sink_particle.kjhan.f90" >> fixture.f90
cat >> fixture.f90 <<'F90'
subroutine check_birth(nml_ok,ichem)
  use amr_parameters
  use hydro_commons, only: nvar,nener,imetal
  use stellar_enrichment_config, only: use_channel_resolved_feedback
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer::ichem
  integer,parameter::myid=2
  logical::nml_ok
  logical,parameter::dust_mass_enabled=.false.,mhd_enabled=.false.
  nml_ok=.true.
F90
sed -n '/^  if(rar_birth_level\//,/^  endif$/p' "$src/read_hydro_params.f90" >> fixture.f90
echo 'end subroutine' >> fixture.f90
cat >> fixture.f90 <<'F90'
subroutine star_geometry(ilevel,uold,ok)
  use amr_parameters
  implicit none
  integer,parameter::nvar=18,ngrid=5
  integer::ind_cell(5)=[1,2,3,4,5],i,ilevel
  real(dp)::uold(5,18),d
  logical::ok(5)
F90
sed -n '/^     ! Geometrical criterion$/,/^     ! Calculate number of new stars/{ /^     ! Calculate number of new stars/!p; }' \
  "$src/star_formation.kjhan.f90" >> fixture.f90
echo 'end subroutine' >> fixture.f90
cat >> fixture.f90 <<'F90'
subroutine sink_geometry(ilevel,uold,ok)
  use amr_parameters
  implicit none
  integer,parameter::nvar=18
  integer::ind_cell(5)=[1,2,3,4,5],i,ilevel
  real(dp)::uold(5,18),d
  logical::ok(5)
  do i=1,5
     d=uold(i,1)
F90
sed -n '/^           if(rar_birth_level>0)then$/,/^           endif$/p' "$src/sink_particle.kjhan.f90" >> fixture.f90
printf '  enddo\nend subroutine\n' >> fixture.f90
gfortran -cpp -DPHASE0_STELLAR_ENRICHMENT -DNDIM=3 -DNPRE=8 -DNVAR=18 -DNENER=0 -ffree-line-length-none -fcheck=all \
  "$src/amr_parameters.jaehyun.f90" "$src/agn_feedback_deposition.f90" \
  fixture.f90 "$repo/tests/test_rar_birth_mask.f90" -o check
./check

sed 's/nvar=18/nvar=19/g;s/uold(5,18)/uold(5,19)/g' fixture.f90 > dual.f90
gfortran -cpp -DPHASE0_STELLAR_ENRICHMENT -DNDIM=3 -DNPRE=8 -DNVAR=19 -DNENER=0 -ffree-line-length-none -fcheck=all \
  "$src/amr_parameters.jaehyun.f90" "$src/agn_feedback_deposition.f90" \
  dual.f90 "$repo/tests/test_rar_composite_birth.f90" -o check19
./check19
