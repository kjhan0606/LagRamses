"""Add collective failure propagation to the MPI build of the parent limiter."""

from pathlib import Path
import sys

source, target = map(Path, sys.argv[1:])
text = source.read_text()
serial = """  subroutine fail_face(message)
    character(*),intent(in)::message
    write(error_unit,'(A)') message
    flush(error_unit)
    error stop 1
  end subroutine fail_face"""
parallel = """  subroutine fail_face(message)
    use mpi, only: MPI_Initialized, MPI_Finalized, MPI_Abort, MPI_COMM_WORLD, MPI_SUCCESS
    character(*),intent(in)::message
    logical :: initialized,finalized
    integer :: ierr
    write(error_unit,'(A)') message
    flush(error_unit)
    initialized=.false.
    finalized=.true.
    call MPI_Initialized(initialized,ierr)
    if(ierr==MPI_SUCCESS.and.initialized)then
       call MPI_Finalized(finalized,ierr)
       if(ierr==MPI_SUCCESS.and..not.finalized)call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    error stop 1
  end subroutine fail_face"""
if text.count(serial) != 1:
    raise ValueError("The serial limiter failure routine changed")
target.write_text(text.replace(serial, parallel))
