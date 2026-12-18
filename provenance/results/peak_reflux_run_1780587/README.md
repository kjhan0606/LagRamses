# First synchronized LCDM zoom step at coarse-fine boundaries

Grammar 1780587 ran eight MPI ranks from revision f929eeff. Each of
L9 through L14 reported all eight ranks. The fine-side counts from L9
up were 5400, 9600, 23712, 66384, 208368 and 726216 subfaces.
None of the 1,039,680 trial fluxes required limiting. The maximum
directional CFL diagnostic was 0.01464474 at L14. The synchronized
code time step was 0.0039562104376678056.

The seven cooling leaf counts agree with eight times the number of
grids minus the next level's grids. L14 has 31,772,728 leaves and
L15 is empty. The 49,970,817 CDM particles cover the entire hierarchy.
No dumps or backups were written. The job compared the first 33 values
in each of eight global inventory records with run 1776256 using
relative tolerance 1e-10 and absolute tolerance 1e-20.

The probe evaluated the limiter without changing the Godunov fluxes.
It leaves the original gravity work in place. This tiny first step
does not test active limiting, reverse-exchange conservation of a
modified flux, subcycling or accuracy of any galaxy rotation curve.
