program refine_logistic
   ! Step-refinement study for the logistic simulation used in the figures.
   ! Every substep level is driven by the same Brownian paths, and errors are
   ! measured against the pathwise closed-form solution on the finest grid.
   use numerics, only: cuantil, normalvar
   use estimation, only: est_log
   use simulation, only: advance_log_em, exact_logistic_interval, logistic_substeps
   use data_io, only: read_trials
   implicit none

   integer, parameter :: nobs = 15, ntrials = 3, nlevels = 6, nstats = 3
   integer, parameter :: levels(nlevels) = [4, 8, 16, 32, 64, 128]
   integer, parameter :: nfine = 1024, seed_value = 20261228
   character(len=5), parameter :: names(nstats) = [character(len=5) :: 'mean', 'q025', 'q975']
   integer :: npaths, nbatches, b, p, i, j, l, s, group, unit, status, seed_size
   integer, allocatable :: seed(:)
   real(8) :: trials(ntrials,nobs), delta, scale, x0, r, sigma, rates(ntrials), sigmas(ntrials), trial(nobs)
   real(8) :: z(nfine), summed(nfine), logx(nlevels), x
   real(8), allocatable :: paths(:,:,:), stats(:,:,:,:)
   real(8) :: bias, bias_se, reference, mc_sd, largest(nlevels,nstats), largest_se(nlevels,nstats)
   real(8) :: largest_mc(nstats)
   character(len=512) :: output

   if (command_argument_count() < 1 .or. command_argument_count() > 3) &
      error stop 'Usage: refine_logistic output.csv [batches] [paths_per_batch]'
   call get_command_argument(1, output)
   nbatches = integer_argument(2, 20)
   npaths = integer_argument(3, 10000)
   if (nbatches < 2 .or. npaths < 40) error stop 'Need at least 2 batches and 40 paths per batch'

   ! Same normalization, estimates and initial value as three_real_ferme.
   call read_trials('data/raw/waterKefirTrialsReferece.csv', trials, delta)
   scale = maxval(trials)
   trials = trials/scale
   do i = 1, ntrials
      trial = trials(i,:)
      call est_log(trial, delta, nobs, sigmas(i), rates(i))
   end do
   r = sum(rates)/ntrials
   sigma = sum(sigmas)/ntrials
   x0 = sum(trials(:,1))/ntrials

   call random_seed(size=seed_size)
   allocate(seed(seed_size))
   seed = seed_value
   call random_seed(put=seed)

   ! Level nlevels+1 holds the pathwise closed-form reference.
   allocate(paths(npaths,2:nobs,nlevels+1), stats(nbatches,nstats,2:nobs,nlevels+1))
   do b = 1, nbatches
      do p = 1, npaths
         logx = log(x0)
         x = x0
         do i = 2, nobs
            do j = 1, nfine
               call normalvar(z(j))
            end do
            call exact_logistic_interval(r, sigma, delta, z, x)
            paths(p,i,nlevels+1) = x
            do l = 1, nlevels
               group = nfine/levels(l)
               do j = 1, levels(l)
                  summed(j) = sum(z(group*(j-1)+1:group*j))/sqrt(dble(group))
               end do
               call advance_log_em(r, sigma, delta, summed(1:levels(l)), logx(l))
               paths(p,i,l) = exp(logx(l))
            end do
         end do
      end do
      do l = 1, nlevels+1
         do i = 2, nobs
            stats(b,1,i,l) = sum(paths(:,i,l))/npaths
            call cuantil(0.025d0, paths(:,i,l), npaths, stats(b,2,i,l))
            call cuantil(0.975d0, paths(:,i,l), npaths, stats(b,3,i,l))
         end do
      end do
   end do
   stats = stats*scale

   open(newunit=unit, file=output, status='replace', action='write', iostat=status)
   if (status /= 0) error stop 'Could not create refinement CSV'
   write(unit, '(a)') 'substeps,time_hours,statistic,reference_g_per_l,bias_g_per_l,' // &
      'bias_se_g_per_l,monte_carlo_sd_g_per_l'
   largest = -1d0
   largest_mc = 0d0
   do l = 1, nlevels
      do i = 2, nobs
         do s = 1, nstats
            reference = sum(stats(:,s,i,nlevels+1))/nbatches
            mc_sd = sample_sd(stats(:,s,i,nlevels+1))
            bias = sum(stats(:,s,i,l)-stats(:,s,i,nlevels+1))/nbatches
            bias_se = sample_sd(stats(:,s,i,l)-stats(:,s,i,nlevels+1))/sqrt(dble(nbatches))
            write(unit, '(i0,",",f0.4,",",a,4(",",es16.8e3))') levels(l), (i-1)*delta, &
               trim(names(s)), reference, bias, bias_se, mc_sd
            if (abs(bias) > largest(l,s)) then
               largest(l,s) = abs(bias)
               largest_se(l,s) = bias_se
            end if
            largest_mc(s) = max(largest_mc(s), mc_sd)
         end do
      end do
   end do
   close(unit)

   print '(a,es14.6,a,es14.6,a,f9.4,a,f9.4)', 'rate/h ', r, '  diffusion/sqrt(h) ', sigma, &
      '  scale g/L ', scale, '  x0 g/L ', x0*scale
   print '(i0,a,i0,a,i0,a,i0)', nbatches, ' batches of ', npaths, ' paths; reference grid ', nfine, &
      ' steps per interval; seed ', seed_value
   print '(a)', 'Largest absolute bias over time, g/L (standard error at that time)'
   print '(a8,3(a14,10x))', 'substeps', 'mean', 'q025', 'q975'
   do l = 1, nlevels
      print '(i8,3(f14.5," (",f7.5,")"),a)', levels(l), (largest(l,s), largest_se(l,s), s=1,nstats), &
         merge('  <- figures', '            ', levels(l) == logistic_substeps)
   end do
   print '(a,i0,a,3f10.5)', 'Largest Monte Carlo SD of one ', npaths, &
      '-path estimate (mean, q025, q975), g/L:', largest_mc
contains
   integer function integer_argument(position, default) result(value)
      integer, intent(in) :: position, default
      character(len=32) :: text
      integer :: ios
      value = default
      if (command_argument_count() < position) return
      call get_command_argument(position, text)
      read(text, *, iostat=ios) value
      if (ios /= 0) error stop 'Batch and path counts must be integers'
   end function integer_argument

   real(8) function sample_sd(values) result(sd)
      real(8), intent(in) :: values(:)
      sd = sqrt(sum((values-sum(values)/size(values))**2)/(size(values)-1))
   end function sample_sd
end program refine_logistic
