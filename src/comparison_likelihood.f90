module comparison_likelihood
   use, intrinsic :: iso_fortran_env, only: real64
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   implicit none
   private
   integer, parameter, public :: dp = real64
   integer, parameter, public :: gompertz = 1, logistic = 2, von_bertalanffy = 3
   real(dp), parameter :: log_sqrt_two_pi = 0.91893853320467274178_dp
   public :: conditional_log_likelihood, coefficient_of_determination
contains
   function conditional_log_likelihood(model, observations, capacity, rate, sigma, measurement_sd, &
                                       cells_per_unit, steps, padding, predicted) result(log_likelihood)
      ! Time is measured in observation intervals. The filter stores cell masses.
      integer, intent(in) :: model, cells_per_unit, steps
      real(dp), intent(in) :: observations(:,:), capacity, rate, sigma, measurement_sd, padding
      real(dp), intent(out), optional :: predicted(size(observations,1),size(observations,2)-1)
      real(dp) :: log_likelihood, lower, upper, dx, edge, drift, diffusion, pe, position, fraction
      real(dp) :: normalizer, offset
      real(dp), allocatable :: mass(:), biomass(:), log_weight(:), up(:), down(:)
      real(dp), allocatable :: pivot_inverse(:), lower_diagonal(:), upper_diagonal(:)
      integer :: n, i, trial, obs, step

      log_likelihood = -huge(1.0_dp)
      if (model < gompertz .or. model > von_bertalanffy) return
      lower = -8.0_dp - padding
      upper = 1.5_dp + padding
      if (model == von_bertalanffy) then
         if (any(observations(:,1) >= capacity)) return
         lower = -14.0_dp - padding
      end if
      n = ceiling((upper-lower)*cells_per_unit)
      dx = (upper-lower)/n
      allocate(mass(n), biomass(n), log_weight(n), up(n), down(n))
      allocate(pivot_inverse(n), lower_diagonal(n), upper_diagonal(n))
      do i = 1, n
         biomass(i) = capacity*exp(lower + (i-0.5_dp)*dx)
      end do
      if (model == von_bertalanffy) biomass = capacity - biomass

      ! Chang–Cooper fluxes at cell faces, with zero flux at the truncated ends.
      ! up(i) moves from cell i to i+1; down(i) moves from i to i-1.
      diffusion = 0.5_dp*sigma**2
      up(n) = 0.0_dp
      down(1) = 0.0_dp
      do i = 1, n-1
         edge = lower + i*dx
         select case (model)
         case (gompertz)
            drift = -rate*edge - diffusion
         case (logistic)
            drift = rate*(1.0_dp-exp(edge)) - diffusion
         case default
            drift = -rate - diffusion
         end select
         pe = drift*dx/diffusion
         up(i) = diffusion/dx**2 * bernoulli(-pe)
         down(i+1) = diffusion/dx**2 * bernoulli(pe)
      end do

      ! Factor the backward-Euler matrix once for all trials and intervals.
      lower_diagonal(1) = 0.0_dp
      lower_diagonal(2:) = -up(:n-1)/steps
      pivot_inverse(1) = 1.0_dp/(1.0_dp + up(1)/steps)
      upper_diagonal(1) = (-down(2)/steps)*pivot_inverse(1)
      do i = 2, n
         pivot_inverse(i) = 1.0_dp/(1.0_dp + (up(i)+down(i))/steps - lower_diagonal(i)*upper_diagonal(i-1))
         if (i < n) upper_diagonal(i) = (-down(i+1)/steps)*pivot_inverse(i)
      end do
      log_likelihood = 0.0_dp
      do trial = 1, size(observations,1)
         position = log(observations(trial,1)/capacity)
         if (model == von_bertalanffy) position = log((capacity-observations(trial,1))/capacity)
         position = (position-lower)/dx + 0.5_dp
         i = floor(position)
         if (i < 1 .or. i >= n) then
            log_likelihood = -huge(1.0_dp)
            return
         end if
         fraction = position-i
         mass = 0.0_dp
         mass(i) = 1.0_dp-fraction
         mass(i+1) = fraction
         do obs = 2, size(observations,2)
            do step = 1, steps
               mass(1) = mass(1)*pivot_inverse(1)
               do i = 2, n
                  mass(i) = (mass(i)-lower_diagonal(i)*mass(i-1))*pivot_inverse(i)
               end do
               do i = n-1, 1, -1
                  mass(i) = mass(i)-upper_diagonal(i)*mass(i+1)
               end do
            end do
            ! The measurement model is centered on latent biomass. Compute the
            ! predictive mean before using this observation to update the mass.
            if (present(predicted)) predicted(trial,obs-1) = dot_product(mass,biomass)/sum(mass)
            log_weight = -0.5_dp*((observations(trial,obs)-biomass)/measurement_sd)**2
            where (mass > 0.0_dp)
               log_weight = log(mass) + log_weight
            elsewhere
               log_weight = -huge(1.0_dp)
            end where
            offset = maxval(log_weight)
            if (offset <= -huge(1.0_dp)) then
               log_likelihood = -huge(1.0_dp)
               return
            end if
            mass = exp(log_weight-offset)
            normalizer = sum(mass)
            if (normalizer <= 0.0_dp) then
               log_likelihood = -huge(1.0_dp)
               return
            end if
            log_likelihood = log_likelihood + offset + log(normalizer) - log(measurement_sd) - log_sqrt_two_pi
            mass = mass/normalizer
         end do
      end do
   end function conditional_log_likelihood

   pure function coefficient_of_determination(observed, predicted) result(r_squared)
      real(dp), intent(in) :: observed(:,:), predicted(size(observed,1),size(observed,2))
      real(dp) :: r_squared, mean, total_sum_squares

      r_squared = ieee_value(0.0_dp, ieee_quiet_nan)
      if (size(observed) == 0) return
      if (maxval(observed) <= minval(observed)) return
      mean = sum(observed)/size(observed)
      total_sum_squares = sum((observed-mean)**2)
      if (total_sum_squares > 0.0_dp) r_squared = 1.0_dp - sum((observed-predicted)**2)/total_sum_squares
   end function coefficient_of_determination

   elemental function bernoulli(x) result(value)
      real(dp), intent(in) :: x
      real(dp) :: value
      if (abs(x) < 1.0e-4_dp) then
         value = 1.0_dp - x/2 + x*x/12
      else if (x > 50.0_dp) then
         value = x*exp(-x)
      else
         value = x/(exp(x)-1.0_dp)
      end if
   end function bernoulli
end module comparison_likelihood
