module estimation
   use numerics, only: itointegrate, integrate
   implicit none
   private
   public :: ou, mle_gom, aic_gom, aic_von, aic_log, estimate, est_log
contains

subroutine OU(npoints, path, pOU)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(out) :: pOU(npoints)

   pOU(:) = log(path(:))

   return
end subroutine OU







subroutine MLE_GOM(path, delta, npoints, sigmahat, bhat)
   implicit none

   integer :: npoints
   real*8  :: delta, sigmahat, bhat
   real*8  :: j, k, dem, num, h
   real*8  :: path(npoints)

   ! Compute regression coefficients
   num = ((npoints - 1) * sum(path(1:npoints-1) * path(2:npoints)) &
        - sum(path(2:npoints)) * sum(path(1:npoints-1)))

   dem = ((npoints - 1) * sum(path(1:npoints-1)**2) &
        - sum(path(1:npoints-1))**2)
   if (dem <= tiny(dem)) error stop "Gompertz regression is singular"

   j = num / dem
   if (j <= 0.0d0 .or. j >= 1.0d0) &
      error stop "Gompertz estimate requires an AR coefficient in (0,1)"

   k = (j * sum(path(1:npoints-1)) - sum(path(2:npoints))) / (npoints - 1)

   ! Estimate residual variance
   h = sum((path(2:npoints) - j * path(1:npoints-1) + k)**2) / (npoints - 1)

   ! MLEs for GOM parameters
   bhat     = -log(j) / delta
   sigmahat = sqrt((h * 2.0d0 * bhat) / (1.0d0 - exp(-2.0d0 * bhat * delta)))

   return
end subroutine MLE_GOM



subroutine AIC_GOM(delta, b, sigma, npoints, path, aic)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: delta, b, sigma
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(out) :: aic

   real*8 :: I1, I2
   real*8 :: pathint1(npoints), pathint2(npoints)

   ! Ito integrand (vectorized)
   pathint1 = -(b*log(path)) / (sigma*sigma *path)

   ! Time integral integrand (vectorized)
   pathint2 = ((b*b)*(log(path)*log(path)))/ (sigma*sigma)

   call ItoIntegrate(npoints, pathint1, path, I1)
   call Integrate(npoints, pathint2, delta, I2)

   aic = -2.0d0 * (I1 - 0.5d0 * I2)+2.0d0*2.0d0

   return
end subroutine AIC_GOM


subroutine AIC_VON(delta, kappa, sigma, linf, npoints, path, aic)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: delta, kappa, sigma, linf
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(out) :: aic

   real*8 :: I1, I2
   real*8 :: pathint1(npoints), pathint2(npoints)

   ! Ito integrand (vectorized)
   pathint1 = kappa / (sigma*sigma * (linf - path))

   ! Time integral integrand (constant in time)
   pathint2 = (kappa*kappa) / (sigma*sigma)

   call ItoIntegrate(npoints, pathint1, path, I1)
   call Integrate(npoints, pathint2, delta, I2)

   aic = -2.0d0 * (I1 - 0.5d0 * I2)+2.0d0 *2.0d0 

   return
end subroutine AIC_VON


subroutine AIC_LOG(delta, r, sigma, npoints, path, aic)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: delta, r, sigma
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(out) :: aic

   real*8 :: I1, I2
   real*8 :: pathint1(npoints), pathint2(npoints)

   ! Ito integrand (vectorized)
   pathint1 = (r * (1.0d0 - path)) / (sigma*sigma * path)

   ! Time integral integrand (vectorized)
   pathint2 = (r*r * (1.0d0 - path)**2) / (sigma*sigma)

   call ItoIntegrate(npoints, pathint1, path, I1)
   call Integrate(npoints, pathint2, delta, I2)

   aic = -2.0d0 * (I1 - 0.5d0 * I2)+2.0d0*2.0d0  

   return
end subroutine AIC_LOG


subroutine Estimate(path, delta, linf, npoints, sigmahat, kappahat)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(in)  :: delta
   real*8,  intent(in)  :: linf
   real*8,  intent(out) :: sigmahat, kappahat

   integer :: ntransitions
   real*8 :: transformed(npoints), increments(npoints-1)
   real*8 :: total_time, sigma2

   ! Equations (19)-(20) in the manuscript, using Z=linf-Y.
   if (any(linf-path <= 0.0d0)) &
      error stop "von Bertalanffy data must remain strictly below K"
   if (delta <= 0.0d0 .or. npoints < 2) error stop "Invalid von Bertalanffy time grid"
   transformed = log(linf-path)
   increments = transformed(2:npoints) - transformed(1:npoints-1)
   ntransitions = npoints - 1
   total_time = delta*ntransitions
   sigma2 = (sum(increments**2) - sum(increments)**2/ntransitions)/total_time
   if (sigma2 <= 0.0d0) error stop "Nonpositive von Bertalanffy diffusion estimate"
   sigmahat = sqrt(sigma2)
   kappahat = -sum(increments)/total_time - 0.5d0*sigma2

   return
end subroutine Estimate



subroutine Qua_Var(npoints, path, delta, linf, sigmahat)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(in)  :: delta
   real*8,  intent(in)  :: linf
   real*8,  intent(out) :: sigmahat

   real*8 :: num, dem
   real*8 :: pathint(npoints)

   ! Time-integrated denominator (vectorized)
   pathint = (linf - path)**2
   call Integrate(npoints, pathint, delta, dem)

   ! Quadratic variation numerator (vectorized)
   num = sum((path(2:npoints) - path(1:npoints-1))**2)

   sigmahat = sqrt(num / dem)

   return
end subroutine Qua_Var





subroutine MLE_kappa(delta, linf, npoints, pathlam, kappahat)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: delta
   real*8,  intent(in)  :: linf
   real*8,  intent(in)  :: pathlam(npoints)
   real*8,  intent(out) :: kappahat

   real*8 :: I1, time
   real*8 :: pathint(npoints)

   ! Total observation time
   time = delta * (npoints - 1)

   ! Ito integrand (vectorized)
   pathint = 1.0d0 / (linf - pathlam)

   call ItoIntegrate(npoints, pathint, pathlam, I1)

   kappahat = I1 / time

   return
end subroutine MLE_kappa




subroutine Est_LOG(pathsOU, delta, npoints, sigmamean, bmean)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: delta
   real*8,  intent(in)  :: pathsOU(npoints)
   real*8,  intent(out) :: sigmamean, bmean

   ! Diffusion parameter via quadratic variation
   call Qua_Var_log(npoints, pathsOU, delta, sigmamean)

   ! Drift parameter via MLE
   call MLE_r(delta, npoints, pathsOU, bmean)

   return
end subroutine Est_LOG



subroutine MLE_r(delta, npoints, path, rhat)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: delta
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(out) :: rhat

   real*8 :: I1, I2
   integer :: ntransitions

   ! Left-point sums from equation (15), the discrete Ito approximation.
   if (any(path(1:npoints-1) <= 0.0d0)) error stop "Logistic data must be positive"
   ntransitions = npoints - 1
   I1 = sum(((1.0d0-path(1:ntransitions))/path(1:ntransitions)) &
      * (path(2:npoints)-path(1:ntransitions)))
   I2 = delta*sum((1.0d0-path(1:ntransitions))**2)
   if (I2 <= tiny(I2)) error stop "Logistic drift denominator is zero"

   rhat = I1 / I2

   return
end subroutine MLE_r



subroutine Qua_Var_log(npoints, path, delta, sigmahat)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(in)  :: delta
   real*8,  intent(out) :: sigmahat

   real*8 :: num, dem

   num = sum((path(2:npoints) - path(1:npoints-1))**2)
   dem = sum(path(2:npoints)**2 + path(1:npoints-1)**2)

   sigmahat = sqrt(2.0d0 * num / (dem * delta))

   return
end subroutine Qua_Var_log

end module estimation
