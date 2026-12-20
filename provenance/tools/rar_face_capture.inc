  ! RAR CPU diagnostic after the covered faces have been masked. The
  ! coarse projection uses its own lever arm, including across MPI ranks.
  block
    use qumond_composite_runtime, only: rar_flux_face,flux_live
    integer::lane,child,axis,idx3(3),sgn,side,face(3)
    real(dp)::point(3),delta(4),other(3)
    if(flux_live)then
       do lane=1,ngrid
          do child=1,8
             if(son(ICELL_OF(ind_grid(lane),child))>0)cycle
             idx3=[ibits(child-1,0,1),ibits(child-1,1,1),ibits(child-1,2,1)]
             point=xg(ind_grid(lane),1:3)*scale+(real(idx3,dp)-0.5d0)*dx
             do axis=1,3
                do sgn=-1,1,2
                   face=1+idx3
                   if(sgn==1)face(axis)=face(axis)+1
                   delta=-real(sgn,dp)*flux(lane,face(1),face(2),face(3),1:4,axis)
                   call rar_flux_face(point,delta,dx**3,.false.)
                   if(2*idx3(axis)-1/=sgn)cycle
                   side=2*axis-1+idx3(axis)
                   if(morton_nbor_grid(ind_grid(lane),ilevel,side)/=0)cycle
                   other=xg(ind_grid(lane),1:3)*scale
                   other(axis)=other(axis)+real(2*sgn,dp)*dx
                   call rar_flux_face(other,-delta,dx**3,.true.)
                enddo
             enddo
          enddo
       enddo
    endif
  end block
