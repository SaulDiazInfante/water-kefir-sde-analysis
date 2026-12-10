program test_comparison_likelihood
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
   use comparison_likelihood, only: dp, gompertz, logistic, von_bertalanffy, &
      conditional_log_likelihood, coefficient_of_determination
   implicit none
   real(dp), parameter :: capacity = 50.0_dp, sigma = 0.14_dp, measurement_sd = 1.0_dp
   real(dp) :: observations(1,3), rate, analytic, coarse, fine, tail, deterministic_mean
   real(dp) :: predicted(1,2), expected(2), changed(1,2)
   real(dp), parameter :: sample(2,2) = reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [2,2])
   integer :: model

   do model = gompertz, von_bertalanffy
      select case (model)
      case (gompertz)
         observations(1,:) = [36.0_dp, 39.0_dp, 44.5_dp]
         rate = 0.35_dp
      case (logistic)
         ! At zero growth rate, log biomass is exactly Brownian motion with drift.
         observations(1,:) = [36.0_dp, 38.5_dp, 42.0_dp]
         rate = 0.0_dp
      case (von_bertalanffy)
         ! An observation above capacity still has positive density.
         observations(1,:) = [47.0_dp, 49.0_dp, 50.5_dp]
         rate = 0.35_dp
      end select
      analytic = analytic_log_likelihood(model, observations(1,:), rate, expected)
      coarse = conditional_log_likelihood(model, observations, capacity, rate, sigma, measurement_sd, 30, 32, 0.0_dp)
      fine = conditional_log_likelihood(model, observations, capacity, rate, sigma, measurement_sd, &
                                        150, 512, 0.0_dp, predicted)
      if (abs(fine-analytic) > 0.003_dp .or. abs(fine-analytic) >= abs(coarse-analytic)) then
         print *, model, coarse, fine, analytic
         error stop 'Two-interval likelihood disagrees with exact Gaussian transitions'
      end if
      if (maxval(abs(predicted(1,:)-expected)) > 0.015_dp) error stop 'Predictive means disagree with analytic checks'
   end do

   observations(1,:) = [47.0_dp, 49.0_dp, 49.5_dp]
   tail = conditional_log_likelihood(von_bertalanffy, observations, capacity, rate, sigma, measurement_sd, &
                                     150, 512, 0.0_dp, changed)
   if (tail <= fine + 0.15_dp) error stop 'Final observation should change the von Bertalanffy likelihood'
   if (maxval(abs(changed-predicted)) > 1.0e-12_dp) error stop 'A prediction used its own observation'

   if (abs(coefficient_of_determination(sample,sample)-1.0_dp) > 1.0e-12_dp) error stop 'Unexpected perfect-fit R-squared'
   if (abs(coefficient_of_determination(sample,0.0_dp*sample+2.5_dp)) > 1.0e-12_dp) error stop 'Unexpected baseline R-squared'
   if (abs(coefficient_of_determination(sample,5.0_dp-sample)+3.0_dp) > 1.0e-12_dp) error stop 'Negative R-squared lost'
   if (.not. ieee_is_nan(coefficient_of_determination(sample*0.0_dp+0.2_dp,sample))) error stop 'Constant R-squared is undefined'

   ! Small diffusion approaches the closed-form deterministic logistic solution.
   observations(1,1) = 15.0_dp
   rate = 0.45_dp
   deterministic_mean = capacity/(1 + (capacity/observations(1,1)-1)*exp(-rate))
   observations(1,2) = deterministic_mean + 0.5_dp
   analytic = -0.5_dp*((observations(1,2)-deterministic_mean)/measurement_sd)**2 &
              - log(measurement_sd*sqrt(2*acos(-1.0_dp)))
   fine = conditional_log_likelihood(logistic, observations(:,:2), capacity, rate, 0.001_dp, measurement_sd, &
                                     1600, 1600, 0.0_dp)
   if (abs(fine-analytic) > 0.05_dp) then
      print *, fine, analytic
      error stop 'Positive-growth logistic drift disagrees with deterministic limit'
   end if
   print '(a)', 'Common-observation likelihood tests passed.'

contains
   function analytic_log_likelihood(model, observed, rate, predicted_mean) result(value)
      ! Independent two-dimensional integration over the two Gaussian innovations.
      integer, intent(in) :: model
      real(dp), intent(in) :: observed(3), rate
      real(dp), intent(out) :: predicted_mean(2)
      real(dp) :: value, start, y1, y2, x, factor, shift, sd, z1, z2, contribution, evidence, second_mean
      real(dp), parameter :: dz = 0.05_dp, pi = acos(-1.0_dp)
      integer :: i, j

      factor = 1.0_dp
      shift = -0.5_dp*sigma**2
      sd = sigma
      start = log(observed(1)/capacity)
      if (model == gompertz) then
         factor = exp(-rate)
         shift = -sigma**2*(1-factor)/(2*rate)
         sd = sigma*sqrt((1-factor**2)/(2*rate))
      else if (model == von_bertalanffy) then
         start = log(1-observed(1)/capacity)
         shift = shift-rate
      end if
      value = 0.0_dp
      evidence = 0.0_dp
      predicted_mean(1) = capacity*exp(factor*start+shift+0.5_dp*sd**2)
      if (model == von_bertalanffy) predicted_mean(1) = capacity-predicted_mean(1)
      predicted_mean(2) = 0.0_dp
      do i = -160, 160
         z1 = i*dz
         y1 = factor*start + shift + sd*z1
         x = capacity*exp(y1)
         if (model == von_bertalanffy) x = capacity-x
         contribution = exp(-0.5_dp*(z1**2 + ((observed(2)-x)/measurement_sd)**2))
         second_mean = capacity*exp(factor*y1+shift+0.5_dp*sd**2)
         if (model == von_bertalanffy) second_mean = capacity-second_mean
         predicted_mean(2) = predicted_mean(2) + contribution*second_mean
         evidence = evidence + contribution
         do j = -160, 160
            z2 = j*dz
            y2 = factor*y1 + shift + sd*z2
            x = capacity*exp(y2)
            if (model == von_bertalanffy) x = capacity-x
            value = value + contribution*exp(-0.5_dp*(z2**2 + ((observed(3)-x)/measurement_sd)**2))
         end do
      end do
      value = log(value*(dz/(2*pi*measurement_sd))**2)
      predicted_mean(2) = predicted_mean(2)/evidence
   end function analytic_log_likelihood
end program test_comparison_likelihood
