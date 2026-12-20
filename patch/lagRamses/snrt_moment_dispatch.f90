! Same compact M_N operator on OMP workers or an available shared CUDA
! stream. Auto mode may retry an unpublished numerical closure failure on CPU;
! device/lease errors and forced CUDA remain explicit failures.
module snrt_moment_dispatch
  use snrt_moment_transport
  use snrt_runtime_backend, only: snrt_runtime_mn_policy
  use iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer,save::choice=1,sharing=1,threads=1
  integer,public,save::mn_cpu_closures=0,mn_gpu_closures=0,mn_cpu_faces=0,mn_gpu_faces=0
  public::mn_dispatch_cpu_faces,mn_dispatch_cpu_closure,mn_dispatch_flux_cells
  public::mn_dispatch_initialize,mn_dispatch_closure,mn_dispatch_closure_replay,mn_dispatch_project,mn_dispatch_flux
#ifdef HYDRO_CUDA
  interface
     function acquire(bytes,sharers) bind(C,name='snrt_hybrid_try_acquire_c') result(slot)
       import c_long_long,c_int
       integer(c_long_long),value::bytes
       integer(c_int),value::sharers
       integer(c_int)::slot
     end function
     subroutine release(slot) bind(C,name='cuda_release_stream')
       import c_int
       integer(c_int),value::slot
     end subroutine
     function gpu_closure(slot,nc,nm,nq,y,w,dir,input,warm,projected,cache,angular,full_angular) &
          bind(C,name='snrt_mn_cuda_closure_replay_c') result(ierr)
       import c_int,c_double
       integer(c_int),value::slot,nc,nm,nq,full_angular
       real(c_double),intent(in)::y(*),w(*),dir(*),input(*),warm(*)
       real(c_double),intent(out)::projected(*),cache(*),angular(*)
       integer(c_int)::ierr
     end function
     function gpu_closure_partial(slot,nc,nm,nq,y,w,dir,input,warm,projected,cache,angular,full_angular,failed_cells) &
          bind(C,name='snrt_mn_cuda_closure_partial_c') result(ierr)
       import c_int,c_double
       integer(c_int),value::slot,nc,nm,nq,full_angular
       real(c_double),intent(in)::y(*),w(*),dir(*),input(*),warm(*)
       real(c_double),intent(out)::projected(*),cache(*),angular(*)
       integer(c_int),intent(out)::failed_cells(*)
       integer(c_int)::ierr
     end function
     function gpu_project(slot,nc,nm,nq,y,w,angular,moments) bind(C,name='snrt_mn_cuda_project_c') result(ierr)
       import c_int,c_double
       integer(c_int),value::slot,nc,nm,nq
       real(c_double),intent(in)::y(*),w(*),angular(*)
       real(c_double),intent(out)::moments(*)
       integer(c_int)::ierr
     end function
     function gpu_flux(slot,nf,nm,nq,y,w,dir,left,right,geometry,flux) bind(C,name='snrt_mn_cuda_flux_c') result(ierr)
       import c_int,c_double
       integer(c_int),value::slot,nf,nm,nq
       real(c_double),intent(in)::y(*),w(*),dir(*),left(*),right(*),geometry(*)
       real(c_double),intent(out)::flux(*)
       integer(c_int)::ierr
     end function
  end interface
#endif
contains
  subroutine mn_dispatch_initialize(ierr)
    integer,intent(out)::ierr
    call snrt_runtime_mn_policy(choice,sharing,threads,ierr)
    ! Forced CUDA has no OpenMP fallback. One submitting worker per rank
    ! prevents other workers from claiming a tile while its only stream is
    ! leased inside a synchronous closure or projection call.
    if(choice==2)threads=1
    mn_cpu_closures=0;mn_gpu_closures=0;mn_cpu_faces=0;mn_gpu_faces=0
  end subroutine

  subroutine mn_dispatch_closure(b,input,projected,cache,warm,ierr,angular_out)
    type(mn_basis),intent(in)::b
    real(mn_dp),intent(in)::input(:,:)
    real(mn_dp),intent(out)::projected(:,:),cache(:,:)
    real(mn_dp),intent(inout)::warm(:,:)
    integer,intent(out)::ierr
    real(mn_dp),optional,intent(out)::angular_out(:,:)
    call mn_dispatch_closure_replay(b,input,projected,cache,warm,ierr,angular_out)
  end subroutine

  subroutine mn_dispatch_closure_replay(b,input,projected,cache,warm,ierr,angular_out,replay)
    type(mn_basis),intent(in)::b
    real(mn_dp),intent(in)::input(:,:)
    real(mn_dp),intent(out)::projected(:,:),cache(:,:)
    real(mn_dp),intent(inout)::warm(:,:)
    integer,intent(out)::ierr
    real(mn_dp),optional,intent(out)::angular_out(:,:)
    type(mn_angular_replay),optional,intent(out)::replay
    integer::first,last,i,q,status,slot,cpu,gpu,local_error,nc,next_column,batch_size,diagnostic(2)
    integer(c_int)::retry_cells(256)
    logical::gpu_supported,explicit_replay
    real(mn_dp)::angular(b%nq)
    real(mn_dp)::target(b%nm-1),closure_residual
    real(mn_dp),allocatable::gpu_angular(:,:)
    nc=size(input,2);ierr=0;cpu=0;gpu=0
    if(present(replay))call mn_replay_init(replay,nc)
    ! The live CUDA closure supports the default 384-node M1--M5 bases.
    ! A nondefault quadrature is an auto-dispatch CPU choice, while
    ! force-CUDA must still reject it explicitly.
    gpu_supported=b%nq==384.and.b%nm>=4.and.b%nm<=36
    if(present(angular_out))then
       if(size(angular_out,1)/=b%nq.or.size(angular_out,2)/=nc)then
          ierr=7;return
       endif
    endif
    if(choice/=2.and.all(input==0d0))then
       projected=0d0;cache=0d0
       if(present(angular_out))angular_out=0d0
       mn_cpu_closures=mn_cpu_closures+nc
       return
    endif
    next_column=1
!$omp parallel num_threads(threads) &
!$omp private(first,last,i,q,status,slot,angular,gpu_angular,target,local_error,batch_size,diagnostic, &
!$omp         explicit_replay,closure_residual,retry_cells) &
!$omp reduction(max:ierr) reduction(+:cpu,gpu)
    do
       slot=-1;local_error=0;batch_size=256;retry_cells=1
#ifdef HYDRO_CUDA
       ! The smallest live closure call that beats four CPU workers on A100
       ! for every M1--M5 order is 64 cells. The auto path needs a lease
       ! before claiming work, since it chooses its tile size by backend.
       if(choice==0.and.gpu_supported.and.nc>=64)slot=acquire(33554432_c_long_long+ &
            8_c_long_long*(5*b%nq+5*b%nm)*min(nc,256),sharing)
#endif
       ! All CPU arms, including forced OpenMP and nondefault quadratures,
       ! need work-sharing below 256 cells. GPU leases keep the 256-cell tile.
       if(slot<0.and.choice/=2)batch_size=16
!$omp atomic capture
       first=next_column
       next_column=next_column+batch_size
!$omp end atomic
       if(first>nc)then
#ifdef HYDRO_CUDA
          if(slot>=0)call release(slot)
#endif
          exit
       endif
       last=min(nc,first+batch_size-1)
#ifdef HYDRO_CUDA
       ! The forced arm knows its tile before leasing. Avoid a pointless
       ! extra lease at loop exit and reserve for the actual tile width.
       if(choice==2.and.gpu_supported)slot=acquire(33554432_c_long_long+ &
            8_c_long_long*(5*b%nq+5*b%nm)*(last-first+1),sharing)
       if(choice==0.and.slot>=0.and.last-first+1<64)then
          call release(slot)
          slot=-1
       endif
#endif
       ! Vacuum has an exact closure. Do not allocate/copy/launch a CUDA
       ! batch just to return zeros; forced CUDA still exercises the device.
       if(choice/=2.and.all(input(:,first:last)==0d0))then
#ifdef HYDRO_CUDA
          if(slot>=0)call release(slot)
#endif
          projected(:,first:last)=0d0;cache(:,first:last)=0d0
          if(present(angular_out))angular_out(:,first:last)=0d0
          cpu=cpu+last-first+1
          cycle
       endif
#ifdef HYDRO_CUDA
       if(slot>=0)then
          if(.not.allocated(gpu_angular))allocate(gpu_angular(b%nq,256))
          if(choice==0)then
             status=gpu_closure_partial(slot,last-first+1,b%nm,b%nq,b%harmonic,b%weight,b%direction, &
                  input(:,first:last),warm(:,first:last),projected(:,first:last),cache(:,first:last),gpu_angular, &
                  merge(1_c_int,0_c_int,present(angular_out)),retry_cells)
          else
             status=gpu_closure(slot,last-first+1,b%nm,b%nq,b%harmonic,b%weight,b%direction,input(:,first:last), &
                  warm(:,first:last),projected(:,first:last),cache(:,first:last),gpu_angular, &
                  merge(1_c_int,0_c_int,present(angular_out)))
             retry_cells=0
          endif
          call release(slot)
          gpu=gpu+last-first+1;local_error=status
          if(status==mn_no_closure.and.choice==0)then
             ! The CUDA solver did not publish any result for this batch.
             ! Recompute the original targets with the same entropy closure,
             ! including the extended-precision CPU retry if necessary.
             write(*,*)'M_N GPU numerical closure CPU retry first/last=',first,last
             slot=-1;local_error=0;retry_cells=1
          else if(status/=0)then
             write(*,*)'M_N GPU closure rejected first/last/status/M0minmax=', &
                  first,last,status,minval(input(1,first:last)),maxval(input(1,first:last))
          endif
          if(status==0)then
             do i=first,last
                if(retry_cells(i-first+1)/=0)cycle
                warm(:,i)=cache(1:b%nm-1,i)
                if(present(angular_out))angular_out(:,i)=gpu_angular(:,i-first+1)
                if(cache(b%nm+1,i)>=0)cycle
                if(present(replay))then
                   call mn_replay_store(replay,i,gpu_angular(:,i-first+1))
                else if(.not.present(angular_out))then
                   local_error=mn_no_closure
                endif
             enddo
             ! A converged cell owns its validated GPU result. Only marked
             ! numerical failures are sent to the CPU closure below.
             if(any(retry_cells(1:last-first+1)/=0))then
                write(*,*)'M_N GPU numerical closure CPU retry cells/batch=', &
                     count(retry_cells(1:last-first+1)/=0),last-first+1
                slot=-1
             endif
          endif
       endif
       if(slot<0)then
#endif
          ! Forced CUDA must not silently turn into an OpenMP operator when
          ! the basis is unsupported or no stream/memory lease is available.
          if(choice==2)then
             local_error=7
          else
             ! Exact vacuum state: mn_reconstruct returns zero angular/cache
             ! and leaves the warm hint unchanged; projecting zero is zero.
             ! Avoid a 36x384 projection for every dark cell in the live
             ! source-free material sweep. Nonzero/invalid states retain the
             ! full realizability and finiteness checks below.
             if(all(input(:,first:last)==0d0))then
                projected(:,first:last)=0d0
                cache(:,first:last)=0d0
                if(present(angular_out))angular_out(:,first:last)=0d0
             else
                do i=first,last
                   if(retry_cells(i-first+1)==0)cycle
                   if(all(input(:,i)==0d0))then
                      projected(:,i)=0d0
                      cache(:,i)=0d0
                      if(present(angular_out))angular_out(:,i)=0d0
                      cycle
                   endif
                   explicit_replay=.false.
                   if(present(replay).or.present(angular_out))then
                      call mn_reconstruct_replay(b,input(:,i),angular,status,dual_hint=warm(:,i), &
                           stream_cache=cache(:,i),residual=closure_residual,diagnostic=diagnostic, &
                           explicit_replay=explicit_replay)
                      if(status/=0)call mn_reconstruct_replay(b,input(:,i),angular,status,stream_cache=cache(:,i), &
                           residual=closure_residual,diagnostic=diagnostic,explicit_replay=explicit_replay)
                   else
                      call mn_reconstruct(b,input(:,i),angular,status,dual_hint=warm(:,i), &
                           stream_cache=cache(:,i),residual=closure_residual,diagnostic=diagnostic)
                      if(status/=0)call mn_reconstruct(b,input(:,i),angular,status,stream_cache=cache(:,i), &
                           residual=closure_residual,diagnostic=diagnostic)
                   endif
                   if(status==0.and.explicit_replay.and.present(replay))call mn_replay_store(replay,i,angular)
                   if(status/=0)then
!$omp critical(snrt_mn_closure_diag)
                      write(*,'(A,I0,A,I0,A,ES24.16E3,A,ES24.16E3,A,I0,A,I0)') &
                           'M_N_CPU_CLOSURE_FAIL column=',i,' status=',status,' M0=',input(1,i), &
                           ' maxhigher=',maxval(abs(input(2:,i))),' iterations=',diagnostic(1), &
                           ' reason=',diagnostic(2)
                      write(*,'(A,I0,A,ES25.17E3,*(1X,ES25.17E3))') &
                           'M_N_CPU_FAIL_U column=',i,' residual=',closure_residual,input(:,i)
!$omp end critical(snrt_mn_closure_diag)
                   endif
                   if(status/=0.and.diagnostic(2)==11.and.input(1,i)>0d0)then
                      target=input(2:,i)/input(1,i)
                      q=maxloc(abs(target)-maxval(abs(b%harmonic(2:,:)),dim=2),dim=1)
!$omp critical(snrt_mn_closure_diag)
                      write(*,'(A,I0,A,I0,A,ES24.16E3,A,ES24.16E3,A,ES24.16E3)') &
                           'M_N_BOUND_FAIL column=',i,' component=',q,' target=',target(q), &
                           ' bound=',maxval(abs(b%harmonic(q+1,:))),' excess=', &
                           abs(target(q))-maxval(abs(b%harmonic(q+1,:)))
!$omp end critical(snrt_mn_closure_diag)
                   endif
                   if(status==0)call mn_project(b,angular,projected(:,i),status)
                   if(status==0.and.present(angular_out))angular_out(:,i)=angular
                   local_error=max(local_error,status)
                enddo
             endif
             cpu=cpu+count(retry_cells(1:last-first+1)/=0)
          endif
#ifdef HYDRO_CUDA
       endif
#endif
       ierr=max(ierr,local_error)
    enddo
    ! Release the private CUDA staging buffer before its worker descriptor is lost.
    if(allocated(gpu_angular))deallocate(gpu_angular)
!$omp end parallel
    mn_cpu_closures=mn_cpu_closures+cpu;mn_gpu_closures=mn_gpu_closures+gpu
  end subroutine

  subroutine mn_dispatch_project(b,angular,moments,ierr)
    type(mn_basis),intent(in)::b
    real(mn_dp),intent(in)::angular(:,:)
    real(mn_dp),intent(out)::moments(:,:)
    integer,intent(out)::ierr
    integer::i,status,slot,nc,first,last,local_error
    logical::gpu_supported
    nc=size(angular,2);ierr=7;slot=-1
    if(size(angular,1)/=b%nq.or.size(moments,1)/=b%nm.or.size(moments,2)/=nc)return
    if(any(.not.ieee_is_finite(angular)).or.any(angular<0d0))then
       ierr=1;return
    endif
    if(choice/=2.and.all(angular==0d0))then
       moments=0d0;ierr=0;return
    endif
    gpu_supported=b%nq==384.and.b%nm>=4.and.b%nm<=36
    ierr=0
    ! Material projection batches are cheap compared with the device
    ! allocation/copy/sync: A100 1--256-cell measurements favor four CPU
    ! workers for M1--M4, and give no robust M5 device advantage. The
    ! explicit CUDA arm remains available for controlled comparisons.
    if(choice/=2)then
!$omp parallel do schedule(static) num_threads(threads) private(i,status) reduction(max:ierr)
       do i=1,nc
          if(all(angular(:,i)==0d0))then
             moments(:,i)=0d0
          else
             call mn_project(b,angular(:,i),moments(:,i),status)
             ierr=max(ierr,status)
          endif
       enddo
!$omp end parallel do
       return
    endif
#ifdef HYDRO_CUDA
    if(.not.gpu_supported)then
       ierr=7;return
    endif
!$omp parallel do schedule(dynamic,1) num_threads(threads) private(first,last,i,status,slot,local_error) reduction(max:ierr)
    do first=1,nc,256
       last=min(nc,first+255);slot=-1;local_error=0
       slot=acquire(16777216_c_long_long+ &
            8_c_long_long*(b%nq+b%nm)*(last-first+1),sharing)
       if(slot>=0)then
          local_error=gpu_project(slot,last-first+1,b%nm,b%nq,b%harmonic,b%weight, &
               angular(:,first:last),moments(:,first:last))
          call release(slot)
          if(local_error==0.and.any(.not.ieee_is_finite(moments(:,first:last))))local_error=3
       else
          ! No post-launch replay. Forced CUDA rejects a missing lease.
          local_error=7
       endif
       ierr=max(ierr,local_error)
    enddo
!$omp end parallel do
#else
    ierr=7
#endif
  end subroutine

  logical function mn_dispatch_cpu_closure()
#ifdef HYDRO_CUDA
    mn_dispatch_cpu_closure=choice==1
#else
    mn_dispatch_cpu_closure=choice/=2
#endif
  end function

  logical function mn_dispatch_cpu_faces()
    mn_dispatch_cpu_faces=choice/=2
  end function

  subroutine mn_dispatch_flux_cells(b,first,nq,donor,faces,width,area_distance,integrated,ierr)
    type(mn_basis),intent(in) :: b
    integer,intent(in) :: first,nq,faces(:,:)
    real(mn_dp),intent(in) :: donor(:,:,:),width(:),area_distance
    real(mn_dp),intent(inout) :: integrated(:,:)
    integer,intent(out) :: ierr
    integer :: f,i,r,a,k,q,bad_face
    real(mn_dp) :: sign,mu,il,ir,flow,tile_flux(b%nm)
    ! Faces are independent, including MPI-owned faces. Retain the same
    ! quadrature order and per-angle-tile accumulation as the staged kernel.
    bad_face=0
!$omp parallel do schedule(static) num_threads(threads) &
!$omp private(i,r,a,k,q,sign,mu,il,ir,flow,tile_flux) reduction(max:bad_face)
    do f=1,size(faces,2)
       i=faces(1,f);r=faces(2,f);a=(faces(3,f)+1)/2
       sign=1d0
       if(mod(faces(3,f),2)==1)sign=-1d0
       tile_flux=0d0
       do k=1,nq
          q=first+k-1
          mu=sign*b%direction(a,q)
          il=donor(1,k,i)+sign*.5d0*width(i)*donor(a+1,k,i)
          ir=0d0
          if(r>0)ir=donor(1,k,r)-sign*.5d0*width(r)*donor(a+1,k,r)
          flow=area_distance*(max(mu,0d0)*il+min(mu,0d0)*ir)
          tile_flux=tile_flux+b%harmonic(:,q)*(b%weight(q)*flow)
       enddo
       if(any(.not.ieee_is_finite(tile_flux)))bad_face=max(bad_face,f)
       integrated(:,f)=integrated(:,f)+tile_flux
    enddo
!$omp end parallel do
    mn_cpu_faces=mn_cpu_faces+size(faces,2)
    ierr=0
    if(bad_face>0)then
       ierr=3
       write(*,*)'M_N CPU face flux rejected first/face/cells=',first,bad_face,faces(:,bad_face)
    endif
  end subroutine

  subroutine mn_dispatch_flux(y,w,dir,left,right,geometry,flux,ierr)
    real(mn_dp),intent(in)::y(:,:),w(:),dir(:,:),left(:,:,:),right(:,:,:),geometry(:,:)
    real(mn_dp),intent(out)::flux(:,:)
    integer,intent(out)::ierr
    integer::slot,f,j,q,a,nf,nm,nq,bad_face,bad_moment,bad_q
    logical::gpu_supported
    real(mn_dp)::sign,mu,il,ir,flow,term,partial
    nf=size(left,3);nm=size(y,1);nq=size(w);slot=-1;ierr=0;gpu_supported=.false.
    if(nf==0)return
#ifdef HYDRO_CUDA
    ! The live face kernel is bounded to a 32-node angular tile.  Larger
    ! quadrature sets are still split by the caller; this is not a change to
    ! the angular quadrature itself.
    gpu_supported=nq<=32
    ! A100 same-input batches of 1--256 faces are 10--40x faster on CPU:
    ! this 32-angle kernel pays a full allocation/copy/sync per call. In
    ! hybrid mode, reserve shared GPU streams for expensive closures instead.
    ! Explicit CUDA mode still runs the face kernel for parity/comparison.
    if(choice==2.and.gpu_supported)slot=acquire(16777216_c_long_long+8_c_long_long*nf*(8*nq+nm+5),sharing)
    if(slot>=0)then
       ierr=gpu_flux(slot,nf,nm,nq,y,w,dir,left,right,geometry,flux)
       call release(slot)
       mn_gpu_faces=mn_gpu_faces+nf
       return
    endif
#endif
    if(choice==2)then
       ierr=7;return
    endif
!$omp parallel do num_threads(threads) private(f,j,q,a,sign,mu,il,ir,flow)
    do f=1,nf
       a=nint(geometry(1,f));sign=geometry(2,f);flux(:,f)=0
       do q=1,nq
          mu=sign*dir(a,q)
          il=left(1,q,f)+sign*.5d0*geometry(3,f)*left(a+1,q,f)
          ir=right(1,q,f)-sign*.5d0*geometry(4,f)*right(a+1,q,f)
          flow=geometry(5,f)*(max(mu,0d0)*il+min(mu,0d0)*ir)
          flux(:,f)=flux(:,f)+y(:,q)*(w(q)*flow)
       enddo
    enddo
!$omp end parallel do
    mn_cpu_faces=mn_cpu_faces+nf
    if(any(.not.ieee_is_finite(flux)))then
       ierr=3;bad_face=0;bad_moment=0;bad_q=0
       do f=1,nf
          do j=1,nm
             if(.not.ieee_is_finite(flux(j,f)))then
                bad_face=f;bad_moment=j;exit
             endif
          enddo
          if(bad_face/=0)exit
       enddo
       if(bad_face/=0)then
          a=nint(geometry(1,bad_face));sign=geometry(2,bad_face);partial=0d0
          write(*,*)'M_N_CPU_FLUX_FAIL face/moment/axis/sign/geometry=', &
               bad_face,bad_moment,a,sign,geometry(:,bad_face)
          write(*,*)'M_N_CPU_FLUX_FINITE y/w/dir/left/right/geometry=', &
               all(ieee_is_finite(y)),all(ieee_is_finite(w)),all(ieee_is_finite(dir)), &
               all(ieee_is_finite(left(:,:,bad_face))),all(ieee_is_finite(right(:,:,bad_face))), &
               all(ieee_is_finite(geometry(:,bad_face)))
          do q=1,nq
             mu=sign*dir(a,q)
             il=left(1,q,bad_face)+sign*.5d0*geometry(3,bad_face)*left(a+1,q,bad_face)
             ir=right(1,q,bad_face)-sign*.5d0*geometry(4,bad_face)*right(a+1,q,bad_face)
             flow=geometry(5,bad_face)*(max(mu,0d0)*il+min(mu,0d0)*ir)
             term=y(bad_moment,q)*(w(q)*flow);partial=partial+term
             if(.not.ieee_is_finite(mu).or..not.ieee_is_finite(il).or. &
                  .not.ieee_is_finite(ir).or..not.ieee_is_finite(flow).or. &
                  .not.ieee_is_finite(term).or..not.ieee_is_finite(partial))then
                bad_q=q
                write(*,*)'M_N_CPU_FLUX_BAD_Q q/mu/il/ir/flow/y/w/term/partial=', &
                     q,mu,il,ir,flow,y(bad_moment,q),w(q),term,partial
                exit
             endif
          enddo
          if(bad_q==0)write(*,*)'M_N_CPU_FLUX_INPUT_MAXABS y/w/dir/left/right=', &
               maxval(abs(y)),maxval(abs(w)),maxval(abs(dir)), &
               maxval(abs(left(:,:,bad_face))),maxval(abs(right(:,:,bad_face)))
       endif
    endif
  end subroutine
end module
