#!/bin/bash
# Exercise the pinned flag_fine loop with a call-counting AMR fixture.
set -euo pipefail
tools=$(cd "$(dirname "$0")" && pwd)
scratch=$(mktemp -d)
trap 'rm -f "$scratch"/{fixture.f90,amr_commons.mod,check,flags.f90}; rmdir "$scratch"' EXIT
git -C "$tools" show cf884fa669782cf38b48424d0c011dd8ea7315df:patch/lagRamses/flag_utils.kjhan.f90 > "$scratch/flags.f90"
cd "$scratch"
patch --fuzz=0 flags.f90 < "$tools/g434_fixed_map.patch"
cat > fixture.f90 <<'F90'
module amr_commons
  logical :: init,ic_refmap_fixed,verbose=.false.,balance=.false.
  integer :: ivar_refine,nlevelmax=12,levelmin=8,numbtot(1,12)=1,nflag=0
  integer :: nexpand(12)=2,nsubcycle(12)=2,events
end module
program test
  use amr_commons
  implicit none
  integer :: i
  do i=0,7
    init=btest(i,0)
    ic_refmap_fixed=btest(i,1)
    ivar_refine=ibits(i,2,1)
    events=0
    call flag_fine(11,1)
    ! 1 init, 2 cache, 3 mandatory buffer, 4 user, optional 33, 5 cleanup, 6 nesting
    if(events/=merge(123456,12343356,i==2)) error stop 1
  end do
end program
F90
sed -n '/^subroutine flag_fine(/,/^end subroutine flag_fine/p' flags.f90 >> fixture.f90
i=0
for name in init_flag precompute_nbor_active smooth_fine userflag_fine cleanup_nbor_active ensure_ref_rules; do
    i=$((i+1))
    if [[ "$name" == cleanup_nbor_active ]]; then
        printf "subroutine cleanup_nbor_active()\nuse amr_commons\nevents=10*events+5\nend subroutine\n" >> fixture.f90
        continue
    fi
    printf 'subroutine %s(level)\nuse amr_commons\ninteger level\nevents=10*events+%d\nend subroutine\n' "$name" "$i" >> fixture.f90
done
gfortran -fcheck=all fixture.f90 -o check
./check
