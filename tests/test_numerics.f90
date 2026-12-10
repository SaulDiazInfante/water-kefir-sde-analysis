program test_numerics
   use numerics, only: cuantil, integrate
   use simulation, only: sim_gom, sim_von, sim_log
   use data_io, only: read_trials
   implicit none
   real(8) :: q, integral, values(3,15), delta, path(3), expected

   call read_trials('data/raw/waterKefirTrialsReferece.csv', values, delta)
   call check_close('CSV spacing', delta, 12d0, 1d-12)
   call check_close('CSV first value', values(1,1), 14.0047d0, 1d-12)
   call check_close('CSV last value', values(3,15), 52.1632d0, 1d-12)
   call cuantil(0.5d0, [4d0, 1d0, 3d0, 2d0], 4, q)
   call check_close('empirical quantile', q, 2d0, 1d-12)
   call integrate(3, [0d0, 1d0, 2d0], 1d0, integral)
   call check_close('trapezoidal integral', integral, 2d0, 1d-12)

   call sim_gom(0.2d0, 0d0, 1d0, 0.4d0, 3, path)
   expected = exp(log(0.4d0)*exp(-0.4d0))
   call check_close('deterministic Gompertz solution', path(3), expected, 1d-12)
   call sim_von(0.2d0, 1d0, 0d0, 1d0, 0.4d0, 3, path)
   expected = 1d0-0.6d0*exp(-0.4d0)
   call check_close('deterministic von Bertalanffy solution', path(3), expected, 1d-12)
   call sim_log(0d0, 0d0, 1d0, 0.4d0, 3, path)
   call check_close('constant logistic solution', path(3), 0.4d0, 1d-12)
   print *, 'Fortran numerical tests passed.'
contains
   subroutine check_close(name, actual, wanted, tolerance)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      character(*), intent(in) :: name
      real(8), intent(in) :: actual, wanted, tolerance
      if (.not. ieee_is_finite(actual)) then
         print *, 'FAIL: ', name, ' is non-finite'
         error stop 1
      end if
      if (abs(actual-wanted) > tolerance) then
         print *, 'FAIL: ', name, actual, wanted
         error stop 1
      end if
   end subroutine check_close
end program test_numerics
