program test
real(8) :: mass_tot=0.157d0,epot_tot=-2.05d-9,ekin_tot=1.32d-9,eint_tot=2.59d-13
           write(*,779)mass_tot,epot_tot,ekin_tot,eint_tot
779 format(' Mtot=',1pe9.2,' Epot_tot=',1pe9.2, &
         & ' Ekin_tot=',1pe9.2,' Eint_tot=',1pe9.2)
end program
