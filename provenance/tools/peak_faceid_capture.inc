        ! One saved wrapper call must correspond to the next active-grid batch.
        ! Inspect only inter-oct faces on the first step. Global coordinates
        ! are coarse-grid coordinates, not physical box-length coordinates.
        if(side/=0.and.nstep_coarse==0)then
           sample_grid=active(8)%igrid(int(grids)+l)
           sample_position=256.d0*(xg(sample_grid,1:3)- &
                [dble(icoarse_min),dble(jcoarse_min),dble(kcoarse_min)])
           sample_center=nint(sample_position)
           if(any(abs(sample_position-dble(sample_center))>1.d-7).or. &
              any(sample_center<1).or.any(sample_center>255).or. &
              any(modulo(sample_center,2)/=1))error stop 'bad face grid center'
           sample_coord=modulo(sample_center+[i,j,k]-2,256)
           sample_id=(d-1)*256**3+sample_coord(1)+256*(sample_coord(2)+256*sample_coord(3))
           if(modulo(sample_id,10007)==0)then
              do sample_ind=1,8
                 sample_i=1+iand(sample_ind-1,1)
                 sample_j=1+iand(ishft(sample_ind-1,-1),1)
                 sample_k=1+iand(ishft(sample_ind-1,-2),1)
                 if(any(raw(l,sample_i,sample_j,sample_k,:)/= &
                    uold(ICELL_OF(sample_grid,sample_ind),1:18)))error stop 'grid batch mismatch'
              enddo
              write(*,'(A,3(1X,I0),19(1X,Z16.16))') 'PEAK_FACE_ID',sample_id,side,myid, &
                   (transfer(limited(sample_v),0_8),sample_v=1,18),transfer(theta,0_8)
           endif
        endif
