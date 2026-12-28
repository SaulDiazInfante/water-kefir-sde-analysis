module simulation
   use numerics, only: normalvar, cuantil
   implicit none
   private
   public :: mean_paths_gom, mean_paths_von, mean_paths_log, sim_gom, sim_von, sim_log
   public :: advance_log_em, exact_logistic_interval, logistic_substeps

   ! Euler-Maruyama substeps per observation interval in the logistic simulation.
   integer, parameter :: logistic_substeps = 16
contains

subroutine DriftParameter(beta, x, y)
   implicit none

   real*8, intent(in)  :: beta, x
   real*8, intent(out) :: y

   y = -beta * x * log(x)

   return
end subroutine DriftParameter


subroutine DiffusionParameter(sigma, x, y)
   implicit none

   real*8, intent(in)  :: sigma, x
   real*8, intent(out) :: y

   y = sigma * x

   return
end subroutine DiffusionParameter


subroutine BrownianStep(delta, startx, endx)
   implicit none

   real*8, intent(in)  :: delta, startx
   real*8, intent(out) :: endx

   real*8 :: var

   call NormalVar(var)

   endx = startx + sqrt(delta) * var

   return
end subroutine BrownianStep


subroutine MilsteinStep(delta, startx, drix, difx, sigma, endx)
   implicit none

   real*8, intent(in)  :: delta, startx
   real*8, intent(in)  :: drix, difx, sigma
   real*8, intent(out) :: endx

   real*8 :: W, brow

   ! Generate Brownian increment
   call BrownianStep(delta, 0.0d0, brow)
   W = brow

   ! Milstein update
   endx = startx                             &
        + drix * delta                       &
        + difx * W                           &
        + 0.5d0 * difx * sigma * (W*W - delta)

   return
end subroutine MilsteinStep


subroutine SIM_GOM(beta, sigma, delta, x, npoints, path)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: beta, sigma, delta, x
   real*8,  intent(out) :: path(npoints)

   integer :: i
   real*8 :: z, decay, variance, logx

   ! Exact OU transition for log(X), including the Ito correction.
   ! dX = -beta X log(X) dt + sigma X dW.
   if (x <= 0.0d0 .or. beta <= 0.0d0) error stop "Invalid Gompertz simulation parameters"
   decay = exp(-beta * delta)
   variance = sigma*sigma * (1.0d0-decay*decay) / (2.0d0*beta)
   path(1) = x
   logx = log(x)
   do i = 2, npoints
      call NormalVar(z)
      logx = decay*logx - sigma*sigma*(1.0d0-decay)/(2.0d0*beta) + sqrt(variance)*z
      path(i) = exp(logx)
   end do
end subroutine SIM_GOM

subroutine MEAN_PATHS_GOM(b, sigma, delta, x0, npro, npoints, dpath, meanpath, upath, paths)
   implicit none

   integer, intent(in)  :: npro, npoints
   real*8,  intent(in)  :: b, sigma, delta, x0
   real*8,  intent(out) :: dpath(npoints), meanpath(npoints), upath(npoints)

   integer :: i, j
   real*8, intent(out) :: paths(npro, npoints)
   real*8  :: AUX(npoints)
   real*8  :: q1, q2

   q1 = 0.025d0
   q2 = 0.975d0


   ! Initialize mean path
   meanpath = 0.0d0

   ! Monte Carlo simulation
   do i = 1, npro
      call SIM_GOM(b, sigma, delta, x0, npoints, AUX)

      meanpath = meanpath + AUX

     paths(i,:) =AUX 

   end do

   ! Compute mean
   meanpath = meanpath / npro

   ! Pointwise empirical quantiles
   do j = 1, npoints
      call cuantil(q1, paths(:,j), npro, dpath(j))
      call cuantil(q2, paths(:,j), npro, upath(j))
   end do

   return
end subroutine MEAN_PATHS_GOM




subroutine MEAN_PATHS_VON(b, sigma, delta, linf, x0, npro, npoints, dpath, meanpath, upath, paths)
   implicit none

   integer, intent(in)  :: npro, npoints
   real*8,  intent(in)  :: b, sigma, delta, linf, x0
   real*8,  intent(out) :: dpath(npoints), meanpath(npoints), upath(npoints)

   integer :: i, j
   real*8, intent(out) :: paths(npro, npoints)
   real*8  :: AUX(npoints)
   real*8  :: q1, q2

   q1 = 0.025d0
   q2 = 0.975d0

   ! Initialize mean path
   meanpath = 0.0d0

   ! Monte Carlo simulation
   do i = 1, npro
      call SIM_VON(b, linf, sigma, delta, x0, npoints,AUX)
      meanpath = meanpath +AUX
      paths(i,:)=AUX
   end do

   ! Compute mean
   meanpath = meanpath / npro

   ! Pointwise empirical quantiles
   do j = 1, npoints
      call cuantil(q1, paths(:,j), npro, dpath(j))
      call cuantil(q2, paths(:,j), npro, upath(j))
   end do

   return
end subroutine MEAN_PATHS_VON


subroutine SIM_VON(kappa, linf, sigma, delta, x, npoints, path)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: kappa, linf, sigma, delta, x
   real*8,  intent(out) :: path(npoints)

   integer :: i
   real*8 :: z, gap

   ! K-X is geometric Brownian motion. Its exact transition preserves X<K.
   if (x >= linf) error stop "von Bertalanffy initial value must be below K"
   path(1) = x
   gap = linf-x
   do i = 2, npoints
      call NormalVar(z)
      gap = gap*exp((-kappa-0.5d0*sigma*sigma)*delta - sigma*sqrt(delta)*z)
      path(i) = linf-gap
   end do
end subroutine SIM_VON

subroutine DriftParameter_v(kappa, linf, x, y)
   implicit none

   real*8, intent(in)  :: kappa, linf, x
   real*8, intent(out) :: y

   y = kappa * (linf - x)

end subroutine DriftParameter_v




subroutine DiffusionParameter_v(sigma, linf, x, y)
   implicit none

   real*8, intent(in)  :: sigma, linf, x
   real*8, intent(out) :: y

   y = sigma * (linf - x)

   return
end subroutine DiffusionParameter_v



subroutine MEAN_PATHS_LOG(b, sigma, delta, x0, npro, npoints, dpath, meanpath, upath, paths)
   implicit none

   integer, intent(in)  :: npro, npoints
   real*8,  intent(in)  :: b, sigma, delta, x0
   real*8,  intent(out) :: dpath(npoints), meanpath(npoints), upath(npoints)

   integer :: i, j
   real*8, intent(out) :: paths(npro, npoints)
   real*8  :: AUX(npoints)
   real*8  :: q1, q2

   q1 = 0.025d0
   q2 = 0.975d0

   ! Initialize mean path
   meanpath = 0.0d0

   ! Monte Carlo simulation
   do i = 1, npro
      call SIM_LOG(b, sigma, delta, x0, npoints, AUX)
      meanpath = meanpath +AUX
      paths(i,:)=AUX
   end do

   ! Compute mean
   meanpath = meanpath / npro

   ! Pointwise empirical quantiles
   do j = 1, npoints
      call cuantil(q1, paths(:,j), npro, dpath(j))
      call cuantil(q2, paths(:,j), npro, upath(j))
   end do

   return
end subroutine MEAN_PATHS_LOG




subroutine SIM_LOG(r, sigma, delta, x, npoints, path)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: r, sigma, delta, x
   real*8,  intent(out) :: path(npoints)

   integer :: i, j
   real*8 :: z(logistic_substeps), logx

   if (x <= 0.0d0) error stop "Logistic initial value must be positive"
   logx = log(x)
   path(1) = x
   do i = 2, npoints
      do j = 1, logistic_substeps
         call NormalVar(z(j))
      end do
      call advance_log_em(r, sigma, delta, z, logx)
      path(i) = exp(logx)
   end do
end subroutine SIM_LOG


subroutine advance_log_em(r, sigma, delta, z, logx)
   implicit none

   real*8, intent(in)    :: r, sigma, delta, z(:)
   real*8, intent(inout) :: logx

   integer :: j
   real*8 :: h

   ! Advance log(X) over one interval with size(z) Euler-Maruyama substeps.
   ! Working with log(X) preserves positivity at output times.
   ! Substeps reduce, but do not eliminate, time-discretization bias.
   h = delta/size(z)
   do j = 1, size(z)
      logx = logx + (r*(1.0d0-exp(logx))-0.5d0*sigma*sigma)*h + sigma*sqrt(h)*z(j)
   end do
end subroutine advance_log_em


subroutine exact_logistic_interval(r, sigma, delta, z, x)
   implicit none

   real*8, intent(in)    :: r, sigma, delta, z(:)
   real*8, intent(inout) :: x

   integer :: j
   real*8 :: h, a, growth, previous, integral

   ! Pathwise solution of dX = r X(1-X) dt + sigma X dW:
   !   X(t) = X0 G(t) / (1 + r X0 int_0^t G ds),
   !   G(t) = exp((r-sigma^2/2) t + sigma W(t)).
   ! G is exact at the grid points; only the integral (trapezoid) is approximate.
   h = delta/size(z)
   a = 0.0d0
   growth = 1.0d0
   integral = 0.0d0
   do j = 1, size(z)
      previous = growth
      a = a + (r-0.5d0*sigma*sigma)*h + sigma*sqrt(h)*z(j)
      growth = exp(a)
      integral = integral + 0.5d0*h*(previous+growth)
   end do
   x = x*growth/(1.0d0+r*x*integral)
end subroutine exact_logistic_interval


subroutine DriftParameter_logistic(rate, x, drift)
   implicit none
   real*8, intent(in) :: rate, x
   real*8, intent(out) :: drift

   drift = rate*x*(1.0d0-x)
end subroutine DriftParameter_logistic


end module simulation
