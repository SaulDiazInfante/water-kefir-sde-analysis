program test_numerics
   use numerics, only: cuantil, integrate
   use simulation, only: sim_gom, sim_von, sim_log, advance_log_em, exact_logistic_interval
   use data_io, only: read_trials
   implicit none
   real(8) :: q, integral, values(3,15), delta, path(3), expected
   real(8) :: z(4096), logx, x, errors(2)
   integer :: i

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

   ! Noise-free pathwise solution against the logistic ODE solution.
   z = 0d0
   x = 0.3d0
   call exact_logistic_interval(0.5d0, 0d0, 12d0, z, x)
   call check_close('deterministic logistic solution', x, 1d0/(1d0+(0.7d0/0.3d0)*exp(-6d0)), 1d-6)
   ! Zero growth reduces both schemes to exact geometric Brownian motion.
   z = [(sin(dble(i)), i=1,size(z))]
   expected = 0.3d0*exp(-0.5d0*0.03d0**2*12d0 + 0.03d0*sqrt(12d0/size(z))*sum(z))
   x = 0.3d0
   call exact_logistic_interval(0d0, 0.03d0, 12d0, z, x)
   call check_close('zero-growth pathwise solution', x, expected, 1d-12)
   logx = log(0.3d0)
   call advance_log_em(0d0, 0.03d0, 12d0, z, logx)
   call check_close('zero-growth Euler-Maruyama', exp(logx), expected, 1d-12)
   ! On one fixed noisy path, Euler-Maruyama approaches the pathwise solution at first order.
   z = 0d0
   z(1:size(z):512) = [3d0, -2d0, 5d0, 1d0, -4d0, 2d0, 6d0, -3d0]
   x = 0.3d0
   call exact_logistic_interval(0.04d0, 0.03d0, 12d0, z, x)
   logx = log(0.3d0)
   call advance_log_em(0.04d0, 0.03d0, 12d0, z, logx)
   errors(1) = abs(exp(logx)-x)
   call check_close('noisy Euler-Maruyama versus pathwise', errors(1), 0d0, 1d-4)
   logx = log(0.3d0)
   call advance_log_em(0.04d0, 0.03d0, 12d0, &
      [(sum(z(64*(i-1)+1:64*i))/8d0, i=1,size(z)/64)], logx)
   errors(2) = abs(exp(logx)-x)
   if (errors(2) <= errors(1)) error stop 'Coarse logistic path should have the larger error'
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
