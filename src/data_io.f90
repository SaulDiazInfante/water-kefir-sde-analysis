module data_io
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: read_trials, write_results_csv, write_paths_csv, write_run_metadata, write_trial_estimates
contains
   subroutine read_trials(filename, values, delta)
      character(len=*), intent(in) :: filename
      real(8), intent(out) :: values(:,:), delta
      integer :: unit, status, i
      real(8) :: times(size(values, 2))
      character(len=512) :: line

      open(newunit=unit, file=filename, status='old', action='read', iostat=status)
      if (status /= 0) error stop 'Could not open input CSV'
      read(unit, '(a)', iostat=status) line
      if (status /= 0) error stop 'Could not read CSV header'
      do i = 1, size(values, 2)
         read(unit, *, iostat=status) times(i), values(:, i)
         if (status /= 0) error stop 'Invalid or missing CSV data row'
      end do
      read(unit, '(a)', iostat=status) line
      if (status == 0) error stop 'Unexpected extra CSV data row'
      close(unit)
      if (any(.not. ieee_is_finite(times))) error stop 'Non-finite observation time'
      delta = times(2)-times(1)
      if (delta <= 0.0d0) error stop 'Observation times must increase'
      if (any(abs((times(2:)-times(:size(times)-1))-delta) > 1.0d-10*max(1.0d0,abs(delta)))) &
         error stop 'Observation times must be equally spaced'
   end subroutine read_trials
   subroutine write_results_csv(filename, observations, delta, scale, lower, mean, upper, rates, sigmas)
      character(len=*), intent(in) :: filename
      real(8), intent(in) :: observations(:,:), delta, scale
      real(8), intent(in) :: lower(:,:), mean(:,:), upper(:,:), rates(:), sigmas(:)
      character(len=16), parameter :: names(3) = [character(len=16) :: &
         'gompertz', 'logistic', 'von_bertalanffy']
      integer :: unit, status, i, m
      open(newunit=unit, file=filename, status='replace', action='write', iostat=status)
      if (status /= 0) error stop 'Could not create analysis_results.csv'
      write(unit, '(a)', iostat=status) 'model,time_hours,trial_1,trial_2,trial_3,observed_mean,' // &
         'predicted_mean,lower_95,upper_95,rate_per_hour,diffusion_per_sqrt_hour'
      if (status /= 0) error stop 'Could not write CSV header'
      do m = 1, 3
         do i = 1, size(observations,2)
            write(unit, '(a,10(",",es24.16e3))', iostat=status) trim(names(m)), (i-1)*delta, &
               observations(:,i), sum(observations(:,i))/size(observations,1), &
               scale*mean(m,i), scale*lower(m,i), scale*upper(m,i), rates(m), sigmas(m)
            if (status /= 0) error stop 'Could not write CSV row'
         end do
      end do
      close(unit, iostat=status)
      if (status /= 0) error stop 'Could not close analysis_results.csv'
   end subroutine write_results_csv
   subroutine write_trial_estimates(filename, rates, sigmas, scores, npoints)
      character(len=*), intent(in) :: filename
      real(8), intent(in) :: rates(:,:), sigmas(:,:), scores(:,:)
      integer, intent(in) :: npoints(:,:)
      character(len=16), parameter :: names(3) = [character(len=16) :: &
         'gompertz', 'logistic', 'von_bertalanffy']
      integer :: unit, status, m, trial
      open(newunit=unit, file=filename, status='replace', action='write', iostat=status)
      if (status /= 0) error stop 'Could not open trial estimates CSV'
      write(unit, '(a)', iostat=status) &
         'model,trial,rate_per_hour,diffusion_per_sqrt_hour,legacy_girsanov_score,observations_used'
      if (status /= 0) error stop 'Could not write trial estimates header'
      do m = 1, 3
         do trial = 1, size(rates,2)
            write(unit, '(a,",",i0,3(",",es24.16e3),",",i0)', iostat=status) &
               trim(names(m)), trial, rates(m,trial), sigmas(m,trial), scores(m,trial), npoints(m,trial)
            if (status /= 0) error stop 'Could not write trial estimates'
         end do
      end do
      close(unit, iostat=status)
      if (status /= 0) error stop 'Could not close trial estimates CSV'
   end subroutine write_trial_estimates

   subroutine write_paths_csv(filename, model, paths, delta, scale, first)
      character(len=*), intent(in) :: filename, model
      real(8), intent(in) :: paths(:,:), delta, scale
      logical, intent(in) :: first
      integer :: unit, status, i, j
      if (first) then
         open(newunit=unit, file=filename, status='replace', action='write', iostat=status)
      else
         open(newunit=unit, file=filename, status='old', position='append', action='write', iostat=status)
      end if
      if (status /= 0) error stop 'Could not open simulation paths CSV'
      if (first) then
         write(unit, '(a)', iostat=status) 'model,simulation_id,step,time_hours,biomass_g_per_l'
         if (status /= 0) error stop 'Could not write simulation paths header'
      end if
      do i = 1, size(paths,1)
         do j = 1, size(paths,2)
            write(unit, '(a,",",i0,",",i0,2(",",es24.16e3))', iostat=status) &
               trim(model), i, j-1, (j-1)*delta, scale*paths(i,j)
            if (status /= 0) error stop 'Could not write simulation path'
         end do
      end do
      close(unit, iostat=status)
      if (status /= 0) error stop 'Could not close simulation paths CSV'
   end subroutine write_paths_csv

   subroutine write_run_metadata(filename, delta, scale, x0, nsim, seed)
      use, intrinsic :: iso_fortran_env, only: compiler_version, compiler_options
      character(len=*), intent(in) :: filename
      real(8), intent(in) :: delta, scale, x0
      integer, intent(in) :: nsim, seed
      integer :: unit, status
      open(newunit=unit, file=filename, status='replace', action='write', iostat=status)
      if (status /= 0) error stop 'Could not create run metadata CSV'
      write(unit, '(a)', iostat=status) 'key,value'
      if (status /= 0) error stop 'Could not write run metadata'
      write(unit, '(a,i0)', iostat=status) 'simulation_count_per_model,', nsim
      if (status /= 0) error stop 'Could not write run metadata'
      write(unit, '(a,i0)', iostat=status) 'seed_vector_value,', seed
      if (status /= 0) error stop 'Could not write run metadata'
      write(unit, '(a,es24.16e3)', iostat=status) 'observation_interval_hours,', delta
      if (status /= 0) error stop 'Could not write run metadata'
      write(unit, '(a,es24.16e3)', iostat=status) 'normalization_max_g_per_l,', scale
      if (status /= 0) error stop 'Could not write run metadata'
      write(unit, '(a,es24.16e3)', iostat=status) 'initial_biomass_g_per_l,', x0*scale
      if (status /= 0) error stop 'Could not write run metadata'
      write(unit, '(a)', iostat=status) 'logistic_substeps_per_interval,16', &
         'gompertz_method,exact_log_transition', 'logistic_method,log_euler_maruyama', &
         'von_bertalanffy_method,exact_gap_transition', 'quantile_method,nearest_rank', &
         'lower_probability,0.025', 'upper_probability,0.975', &
         'random_generator,fortran_intrinsic_compiler_dependent', &
         'input_data,data/raw/waterKefirTrialsReferece.csv', &
         'source_original_git_blob_sha,4ece3afbc41c0d88d4f9507c7b91343083014a84'
      if (status /= 0) error stop 'Could not write run metadata'
      write(unit, '(a)', iostat=status) 'compiler_version,"'//compiler_version()//'"', &
         'compiler_options,"'//compiler_options()//'"'
      if (status /= 0) error stop 'Could not write run metadata'
      close(unit, iostat=status)
      if (status /= 0) error stop 'Could not close run metadata CSV'
   end subroutine write_run_metadata
end module data_io
