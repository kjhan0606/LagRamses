! Deterministic dispatcher policy for the prelaunch stream-lease test.
module snrt_runtime_backend
  implicit none
  integer :: test_choice=2,test_threads=1
  logical :: lease_enabled=.false., stream_held=.false.
  integer :: leases=0, releases=0, closure_failure_status=0, partial_failure_index=0
contains
  subroutine snrt_runtime_mn_policy(choice,sharing,threads,ierr)
    integer,intent(out) :: choice,sharing,threads,ierr
    choice=test_choice;sharing=1;threads=test_threads;ierr=0
  end subroutine
end module
