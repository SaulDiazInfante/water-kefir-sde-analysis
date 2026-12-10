program compare_models
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: output_unit
   use data_io, only: read_trials
   use comparison_likelihood, only: dp, conditional_log_likelihood, coefficient_of_determination
   implicit none
   character(len=16), parameter :: names(*) = [character(len=16) :: &
      'gompertz', 'logistic', 'von_bertalanffy']
   real(dp) :: observations(3,15), delta, measurement_sd, padding
   real(dp) :: predicted(size(observations,1),size(observations,2)-1), r_squared
   real(dp) :: lower(3), upper(3), best(3), candidate(3), best_score, score
   real(dp), parameter :: starts(3,3) = reshape([0.25_dp, 0.045_dp, 49.0_dp, &
      0.7_dp, 0.1_dp, 55.0_dp, 0.15_dp, 0.02_dp, 68.0_dp], [3,3])
   integer :: model, cells_per_unit, steps, start, status, n_args, first_arg, r2_unit
   logical :: converged, best_converged, interior, write_r2
   character(len=80) :: arg
   character(len=:), allocatable :: r2_path
   character(len=16) :: fit_status
   character(len=24) :: aic, r2_field

   n_args = command_argument_count()
   call get_command_argument(1, arg)
   write_r2 = arg == '--r2-output'
   first_arg = 1
   if (write_r2) first_arg = 3
   n_args = n_args - first_arg + 1
   if (n_args < 1 .or. n_args > 4) &
      error stop 'Usage: compare_models [--r2-output CSV] MEASUREMENT_SD_G_PER_L [CELLS [STEPS [PADDING]]]'
   call get_command_argument(first_arg, arg, status=status)
   if (status /= 0) error stop 'Invalid measurement SD'
   measurement_sd = 0.0_dp
   read(arg, *, iostat=status) measurement_sd
   if (status /= 0) error stop 'Invalid measurement SD'
   if (.not. ieee_is_finite(measurement_sd) .or. measurement_sd <= 0) error stop 'Measurement SD must be positive'
   cells_per_unit = 100
   steps = 128
   padding = 0.0_dp
   if (n_args >= 2) then
      call get_command_argument(first_arg+1, arg, status=status)
      if (status /= 0) error stop 'Invalid cells per unit'
      cells_per_unit = 0
      read(arg, *, iostat=status) cells_per_unit
      if (status /= 0 .or. cells_per_unit < 10) error stop 'Use at least 10 cells per unit'
   end if
   if (n_args >= 3) then
      call get_command_argument(first_arg+2, arg, status=status)
      if (status /= 0) error stop 'Invalid time steps'
      steps = 0
      read(arg, *, iostat=status) steps
      if (status /= 0 .or. steps < 1) error stop 'Time steps must be positive'
   end if
   if (n_args == 4) then
      call get_command_argument(first_arg+3, arg, status=status)
      if (status /= 0) error stop 'Invalid domain padding'
      padding = -1.0_dp
      read(arg, *, iostat=status) padding
      if (status /= 0) error stop 'Invalid domain padding'
      if (.not. ieee_is_finite(padding) .or. padding < 0 .or. padding > 10) error stop 'Padding must be in [0,10]'
   end if
   call read_trials('data/raw/waterKefirTrialsReferece.csv', observations, delta)
   if (any(.not. ieee_is_finite(observations)) .or. any(observations <= 0)) &
      error stop 'Observations must be finite and positive'
   lower = log([0.0001_dp, 0.003_dp, maxval(observations(:,1)) + 0.001_dp])
   upper = log([3.0_dp, 0.5_dp, 250.0_dp])
   if (write_r2) then
      call get_command_argument(2, length=status)
      allocate(character(len=status) :: r2_path)
      call get_command_argument(2, r2_path, status=status)
      if (status /= 0 .or. len_trim(r2_path) == 0) error stop 'An R-squared CSV path is required'
      open(newunit=r2_unit, file=r2_path, status='new', action='write', iostat=status)
      if (status /= 0) error stop 'Could not create R-squared CSV. Choose a new file in an existing directory.'
      write(r2_unit, '(a)') 'model,measurement_sd_g_per_l,n_scored_observations,interval_hours,' // &
         'cells_per_unit,time_steps,domain_padding,r_squared,fit_status'
   end if
   print '(a)', 'model,measurement_sd_g_per_l,n_trials,n_scored_observations,n_parameters,interval_hours,' // &
      'cells_per_unit,time_steps,domain_padding,capacity_g_per_l,rate_per_hour,diffusion_per_sqrt_hour,' // &
      'conditional_log_likelihood,approximate_aic,fit_status'
   flush(output_unit)
   do model = 1, size(names)
      best_score = huge(1.0_dp)
      best_converged = .false.
      do start = 1, size(starts,2)
         call fit(log(starts(:,start)), candidate, score, converged)
         if (score < best_score) then
            best_score = score
            best = candidate
            best_converged = converged
         end if
      end do
      if (best_score >= huge(1.0_dp)) error stop 'No finite likelihood found'
      interior = all(best-lower > 0.001_dp .and. upper-best > 0.001_dp)
      aic = ''
      fit_status = 'iteration_limit'
      if (best_converged) then
         fit_status = 'search_bound'
         if (interior) then
            fit_status = 'interior'
            write(aic, '(es24.16e3)') 6.0_dp + 2*best_score
         end if
      end if
      best = exp(best)
      print '(a,",",es24.16e3,3(",",i0),",",es24.16e3,2(",",i0),5(",",es24.16e3),2(",",a))', &
         trim(names(model)), measurement_sd, size(observations,1), &
         size(observations,1)*(size(observations,2)-1), size(best), delta, cells_per_unit, steps, padding, &
         best(3), best(1)/delta, best(2)/sqrt(delta), -best_score, trim(adjustl(aic)), trim(fit_status)
      flush(output_unit)
      if (write_r2) then
         score = conditional_log_likelihood(model, observations, best(3), best(1), best(2), &
                                            measurement_sd, cells_per_unit, steps, padding, predicted)
         if (.not. ieee_is_finite(score) .or. score <= -huge(1.0_dp)) error stop 'R-squared predictive pass failed'
         r_squared = coefficient_of_determination(observations(:,2:), predicted)
         r2_field = ''
         if (ieee_is_finite(r_squared)) write(r2_field, '(es24.16e3)') r_squared
         write(r2_unit, '(a,",",es24.16e3,",",i0,",",es24.16e3,2(",",i0),",",es24.16e3,2(",",a))') &
            trim(names(model)), measurement_sd, size(predicted), delta, cells_per_unit, steps, padding, &
            trim(adjustl(r2_field)), trim(fit_status)
      end if
   end do
   if (write_r2) close(r2_unit)
contains
   subroutine evaluate(point, objective)
      real(dp), intent(inout) :: point(3)
      real(dp), intent(out) :: objective
      real(dp) :: parameters(3)
      point = max(lower, min(upper, point))
      parameters = exp(point)
      objective = -conditional_log_likelihood(model, observations, parameters(3), parameters(1), parameters(2), &
                                              measurement_sd, cells_per_unit, steps, padding)
   end subroutine evaluate

   subroutine fit(initial, point, objective, done)
      ! Bounded Nelder–Mead in logs of rate, diffusion, and capacity.
      real(dp), intent(in) :: initial(3)
      real(dp), intent(out) :: point(3), objective
      logical, intent(out) :: done
      real(dp) :: vertices(3,4), costs(4), center(3), reflected(3), trial_point(3), reflected_cost, trial_cost
      integer :: i, iteration, low, high
      vertices(:,1) = initial
      do i = 1, 3
         vertices(:,i+1) = initial
         vertices(i,i+1) = initial(i) + 0.12_dp
      end do
      do i = 1, 4
         call evaluate(vertices(:,i), costs(i))
      end do
      done = .false.
      do iteration = 1, 350
         low = minloc(costs, dim=1)
         high = maxloc(costs, dim=1)
         if (maxval(abs(spread(vertices(:,low),2,4)-vertices)) < 1.0e-4_dp) then
            done = .true.
            exit
         end if
         center = (sum(vertices,dim=2)-vertices(:,high))/3
         reflected = 2*center-vertices(:,high)
         call evaluate(reflected, reflected_cost)
         if (reflected_cost < costs(low)) then
            trial_point = center + 2*(reflected-center)
            call evaluate(trial_point, trial_cost)
            if (trial_cost < reflected_cost) then
               reflected = trial_point
               reflected_cost = trial_cost
            end if
         else if (count(reflected_cost < costs) <= 1) then
            if (reflected_cost < costs(high)) then
               trial_point = (center+reflected)/2
            else
               trial_point = (center+vertices(:,high))/2
            end if
            call evaluate(trial_point, trial_cost)
            if (trial_cost < min(reflected_cost,costs(high))) then
               reflected = trial_point
               reflected_cost = trial_cost
            else
               do i = 1, 4
                  if (i == low) cycle
                  vertices(:,i) = (vertices(:,i)+vertices(:,low))/2
                  call evaluate(vertices(:,i), costs(i))
               end do
               cycle
            end if
         end if
         vertices(:,high) = reflected
         costs(high) = reflected_cost
      end do
      low = minloc(costs, dim=1)
      point = vertices(:,low)
      objective = costs(low)
   end subroutine fit
end program compare_models
