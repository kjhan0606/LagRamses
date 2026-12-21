  ! This private experiment covers only the eight fully leaf level-6 octs.
  ! Each inner face has one flux slot shared by the two adjacent children.
  if(trace_faces)then
     if(any(ok(1:ngrid,1:2,1:2,1:2)))error stop 'expected leaf octs'
     open(newunit=trace_unit,file='oct.tsv',status='unknown',position='append',action='write')
     do i=1,ngrid
        flagged=.false.
        do pass=1,2
           do k3=1,2
           do j3=1,2
           do i3=1,2
              ind_son=1+(i3-1)+2*(j3-1)+4*(k3-1)
              idx=ICELL_OF(ind_grid(i),ind_son)
              trial=unew(idx,:)
              trial=trial+(flux(i,i3,j3,k3,:,1)-flux(i,i3+1,j3,k3,:,1))
              trial=trial+(flux(i,i3,j3,k3,:,2)-flux(i,i3,j3+1,k3,:,2))
              trial=trial+(flux(i,i3,j3,k3,:,3)-flux(i,i3,j3,k3+1,:,3))
              if(.not.(trial(1)>smallr))error stop 'nonpositive trial density'
              heat=trial(5)-0.5d0*sum(trial(2:4)**2)/trial(1)
              if(pass==1)then
                 first_state(:,ind_son)=trial
                 first_heat(ind_son)=heat
                 flagged(i3,j3,k3)=heat<=0.0d0
              else
                 write(trace_unit,'(3(I0,1X),21(ES26.17E3,1X))') nstep_coarse,ind_grid(i),idx, &
                      first_heat(ind_son),heat,trial-first_state(:,ind_son)
                 if(.not.(heat>0.0d0))error stop 'internal face trial insufficient'
              end if
           end do
           end do
           end do
           if(pass==2)exit
           do k3=1,2
           do j3=1,2
              if(any(flagged(:,j3,k3)))flux(i,2,j3,k3,:,1)=low(i,2,j3,k3,:,1)
              if(any(flagged(j3,:,k3)))flux(i,j3,2,k3,:,2)=low(i,j3,2,k3,:,2)
              if(any(flagged(j3,k3,:)))flux(i,j3,k3,2,:,3)=low(i,j3,k3,2,:,3)
           end do
           end do
        end do
     end do
     close(trace_unit)
  end if
