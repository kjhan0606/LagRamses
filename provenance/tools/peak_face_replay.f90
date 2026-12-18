program replay
  use iso_fortran_env, only: dp=>real64
  use peak_face_kernel
  implicit none
  real(dp)::raw(18),g(3),dt,dx,u(18),other(18),high(18),low(18),limited(18),theta,cfl
  integer::pos(3),d,s,m,io
  character(4)::tag
  do
    read(*,*,iostat=io)tag,pos,dt,dx,raw,g
    if(io<0)exit
    if(io/=0.or.tag/='CELL')error stop 'cell'
    u=kick(raw,g,dt)
    do m=1,6
       read(*,*)tag,d,s,raw,g,high
       if(tag/='FACE'.or.d/=(m+1)/2.or.s/=(-1)**m)error stop 'face'
       other=kick(raw,g,dt)
       if(s==1)then
          call limit_face(u,other,d,dt/dx,high,low,limited,theta,cfl)
       else
          call limit_face(other,u,d,dt/dx,high,low,limited,theta,cfl)
       endif
       write(*,'(5(I3,1X),38(ES26.17E3,1X))')pos,d,s,theta,cfl,low,limited
    enddo
  enddo
end program
