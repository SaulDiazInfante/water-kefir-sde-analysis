program real_data
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use numerics, only: intervalo_confianza_95
   use estimation, only: ou, mle_gom, est_log, estimate, aic_gom, aic_log, aic_von
   use simulation, only: mean_paths_gom, mean_paths_log, mean_paths_von
   use data_io, only: read_trials, write_results_csv, write_paths_csv, write_run_metadata, write_trial_estimates
   implicit none

   ! ----------------------
   ! Parameters
   ! ----------------------
   real*8, parameter :: linf = 1.0d0
   integer, parameter :: nobs = 15
   integer, parameter :: nproc = 3
   integer, parameter :: nsim = 10000
   integer, parameter :: seed_value = 20261209
   
   ! ----------------------
   ! Variables
   ! ----------------------
   integer :: i, ios, arg_status, seed_size, command_status, attempt
   integer :: clock_values(8)
   integer, allocatable :: seed(:)
   integer :: von_npoints(nproc)
   real*8  :: delta, ma, ini,aics(3,nproc),aic(3)
   real*8  :: icl_g, ich_g, icl_l, ich_l, icl_v, ich_v
   real*8  :: sigmamean, bmean, sigma_log, rmean
   real*8  :: von_s_mean, kappamean

   real*8  :: realdata(nproc,nobs)
   real*8  :: LOG_OU(nobs),AUX(nobs)

   real*8  :: drifts_g(nproc,1), drifts_l(nproc,1), drifts_v(nproc,1)
   real*8  :: diffusions_g(nproc,1), diffusions_l(nproc,1), diffusions_v(nproc,1)

   real*8  :: dpath(nobs), meanpath(nobs), upath(nobs)
   real*8  :: predicted_lower(3,nobs), predicted_mean(3,nobs), predicted_upper(3,nobs)
   character(len=128) :: delta_argument
   character(len=256) :: run_dir, mkdir_command
   character(len=32) :: run_name

   real*8 :: paths(nsim,nobs)

   ! ----------------------
   ! Read real data
   ! ----------------------
   call read_trials('data/raw/waterKefirTrialsReferece.csv', realdata, delta)

   ! An optional argument overrides the spacing read from the CSV.
   if (command_argument_count() > 1) &
      error stop "Usage: three_real_ferme [delta_hours]"
   if (command_argument_count() == 1) then
      call get_command_argument(1, delta_argument, status=arg_status)
      if (arg_status /= 0) error stop "Could not read delta command-line argument"
      read(delta_argument, *, iostat=ios) delta
      if (ios /= 0) error stop "Delta must be a positive number of hours"
   end if
   if (.not. ieee_is_finite(delta) .or. delta <= 0.0d0) &
      error stop "Delta must be finite and positive"
   call execute_command_line("mkdir -p outputs", exitstat=command_status, cmdstat=ios)
   if (ios /= 0 .or. command_status /= 0) error stop "Could not create outputs directory"
   call date_and_time(values=clock_values)
   do attempt = 1, 9999
      write(run_name, '("run_",i4.4,2i2.2,"_",3i2.2,"_",i3.3,"_",i4.4)') &
         clock_values(1), clock_values(2), clock_values(3), clock_values(5), &
         clock_values(6), clock_values(7), clock_values(8), attempt
      run_dir = 'outputs/'//trim(run_name)
      mkdir_command = 'mkdir '//trim(run_dir)//' 2>/dev/null'
      call execute_command_line(trim(mkdir_command), exitstat=command_status, cmdstat=ios)
      if (ios /= 0) error stop 'Could not execute mkdir for run directory'
      if (command_status == 0) exit
   end do
   if (command_status /= 0) error stop 'Could not create a unique run directory'
   print '(2a)', 'Output directory: ', trim(run_dir)

   ! A fixed seed makes repeated runs reproducible with the same compiler/runtime.
   call random_seed(size=seed_size)
   allocate(seed(seed_size))
   seed = seed_value
   call random_seed(put=seed)
   deallocate(seed)

   ! Normalize data
   if (any(.not. ieee_is_finite(realdata))) error stop "Input data contain non-finite values"
   if (any(realdata <= 0.0d0)) error stop "All input observations must be positive"
   ma = maxval(realdata)
   if (ma <= 0.0d0) error stop "Maximum observation must be positive"
   realdata = realdata / ma

   print *, "Max value (before normalization): ", ma
   print *, "Time step (hours): ", delta

   !===============================================================
   ! Parameter estimation for each individual path
   !===============================================================
   do i = 1, nproc

      ! ----------------------
      ! Gompertz model
      ! ----------------------
      AUX=realdata(i,:)

      call OU(nobs,AUX,LOG_OU)
    
      call MLE_GOM(LOG_OU,delta,nobs,sigmamean, bmean)

      drifts_g(i,1)     = bmean
      diffusions_g(i,1)= sigmamean

      ! ----------------------
      ! Logistic model
      ! ----------------------
      call Est_LOG(AUX, delta, nobs, sigma_log, rmean)

      drifts_l(i,1)     = rmean
      diffusions_l(i,1)= sigma_log

      ! ----------------------
      ! von Bertalanffy model
      ! ----------------------
      AUX = realdata(i,:)
      von_npoints(i) = nobs
      ! K=max(data) makes one normalized endpoint equal to one. Omit this
      ! artificial boundary transition instead of replacing it by an
      ! arbitrary value before taking log(1-Y).
      do while (von_npoints(i) > 1 .and. AUX(von_npoints(i)) >= linf)
         von_npoints(i) = von_npoints(i) - 1
      end do
      if (any(AUX(1:von_npoints(i)) >= linf)) &
         error stop "von Bertalanffy data reach K before the final observation"
      call Estimate(AUX(1:von_npoints(i)), delta, linf, von_npoints(i), &
         von_s_mean, kappamean)

      drifts_v(i,1)     = kappamean
      diffusions_v(i,1)= von_s_mean

   end do

   !===============================================================
   ! Averages and confidence intervals
   !===============================================================
   bmean      = sum(drifts_g(:,1)) / nproc
   rmean      = sum(drifts_l(:,1)) / nproc
   kappamean = sum(drifts_v(:,1)) / nproc

   sigmamean = sum(diffusions_g(:,1)) / nproc
   sigma_log = sum(diffusions_l(:,1)) / nproc
   von_s_mean= sum(diffusions_v(:,1)) / nproc

   call intervalo_confianza_95(drifts_g(:,1), bmean, nproc, icl_g, ich_g)
   print *, "Gompertz rate:", bmean,"Gompertz diffusion:", sigmamean
  ! print *, "Gompertz rate 95% CI:", icl_g, ich_g
 

   call intervalo_confianza_95(drifts_l(:,1), rmean, nproc, icl_l, ich_l)
   print *, "Logistic rate:", rmean,"Logistic diffusion:", sigma_log
  ! print *, "Logistic rate 95% CI:", icl_l, ich_l


   call intervalo_confianza_95(drifts_v(:,1), kappamean, nproc, icl_v, ich_v)
   print *, "Von rate:", kappamean, "Von diffusion:", von_s_mean
  ! print *, "Von rate 95% CI:", icl_v, ich_v

   aics=0.0
   ! The PDF gives Table 1 but does not define its finite-sample likelihood.
   ! These are the legacy continuous-time Girsanov scores, evaluated at each
   ! path's own fit and summed (two fitted parameters per path). They are
   ! retained for traceability, but should not be read as validated discrete
   ! observation AICs across models with different diffusion coefficients.
do i = 1, nproc

       AUX=realdata(i,:)
   !===============================================================
  ! AIC: Gompertz
   !===============================================================
   call AIC_GOM(delta, drifts_g(i,1), diffusions_g(i,1), nobs, AUX, aics(1,i))
   

!   ===============================================================
   ! AIC: Logistic
   !===============================================================

  
call AIC_LOG(delta, drifts_l(i,1), diffusions_l(i,1), nobs, AUX, aics(2,i))
 


!===============================================================
  ! AIC: von Bertalanffy
   !===============================================================
   AUX=realdata(i,:)
call AIC_VON(delta, drifts_v(i,1), diffusions_v(i,1), linf, &
   von_npoints(i), AUX(1:von_npoints(i)), aics(3,i))


enddo   
aic=sum(aics, dim=2)

print *, "Legacy scores are not comparable discrete-observation AICs."
print *, "Gompertz legacy Girsanov score:", aic(1)
print *, "Logistic legacy Girsanov score:", aic(2)
print *, "von Bertalanffy legacy Girsanov score:", aic(3)

   ini = sum(realdata(:,1)) / nproc
   call MEAN_PATHS_GOM(bmean, sigmamean, delta, ini, nsim, nobs, dpath, meanpath, upath, paths)
   predicted_lower(1,:) = dpath
   predicted_mean(1,:) = meanpath
   predicted_upper(1,:) = upath
   call write_paths_csv(trim(run_dir)//'/simulation_paths.csv', 'gompertz', paths, delta, ma, .true.)

   call MEAN_PATHS_LOG(rmean, sigma_log, delta, ini, nsim, nobs, dpath, meanpath, upath, paths)
   predicted_lower(2,:) = dpath
   predicted_mean(2,:) = meanpath
   predicted_upper(2,:) = upath
   call write_paths_csv(trim(run_dir)//'/simulation_paths.csv', 'logistic', paths, delta, ma, .false.)

   call MEAN_PATHS_VON(kappamean, von_s_mean, delta, linf, ini, nsim, nobs, dpath, meanpath, upath, paths)
   predicted_lower(3,:) = dpath
   predicted_mean(3,:) = meanpath
   predicted_upper(3,:) = upath
   call write_paths_csv(trim(run_dir)//'/simulation_paths.csv', 'von_bertalanffy', paths, delta, ma, .false.)

   call write_results_csv(trim(run_dir)//'/analysis_results.csv', realdata*ma, delta, ma, &
      predicted_lower, predicted_mean, predicted_upper, &
      [bmean, rmean, kappamean], [sigmamean, sigma_log, von_s_mean])
   call write_run_metadata(trim(run_dir)//'/run_metadata.csv', delta, ma, ini, nsim, seed_value)
   call write_trial_estimates(trim(run_dir)//'/trial_estimates.csv', &
      reshape([drifts_g(:,1), drifts_l(:,1), drifts_v(:,1)], [3,nproc], order=[2,1]), &
      reshape([diffusions_g(:,1), diffusions_l(:,1), diffusions_v(:,1)], [3,nproc], order=[2,1]), &
      aics, reshape([spread(nobs,1,nproc), spread(nobs,1,nproc), von_npoints], [3,nproc], order=[2,1]))
end program real_data
