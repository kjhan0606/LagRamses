! Shared Pop III source parameters; also bound into the checkpoint identity.
! stellar_dp must be the double-precision kind used by these literals.
real(stellar_dp),parameter :: p3_dispatch_metallicity=0d0
integer,parameter :: p3_tracked_elements=11
real(stellar_dp),parameter :: p3_imf_lo=10d0, p3_imf_hi=100d0
real(stellar_dp),parameter :: p3_number_exponent=1.35d0, p3_mass_exponent=0.35d0
real(stellar_dp),parameter :: p3_midpoint_exponent=2.35d0, p3_event_energy=1.2d51
real(stellar_dp),parameter :: p3_gyr_to_myr=1000d0, p3_narrow_limit=1d-7, p3_ledger_tolerance=1d-12
