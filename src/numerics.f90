module numerics
   implicit none
   private
   public :: cuantil, normalvar, itointegrate, integrate, intervalo_confianza_95
contains

subroutine cuantil(m, x, n, res)
   implicit none

   integer, intent(in)  :: n
   real*8,  intent(in)  :: m
   real*8,  intent(in)  :: x(n)
   real*8,  intent(out) :: res

   integer :: k
   real*8  :: qu
   real*8  :: xs(n)

   ! Position of the quantile
   qu = m * n
   k  = ceiling(qu)

   ! Sort data
   call sort(x, n, xs)

   ! Extract quantile
   res = xs(k)

   return
end subroutine cuantil



subroutine sort(x, n, xs)
   implicit none

   integer, intent(in)  :: n
   real*8,  intent(in)  :: x(n)
   real*8,  intent(out) :: xs(n)

   integer :: i
   real*8  :: temp

   ! Heap sort reduces repeated pointwise quantile sorting from O(n^2)
   ! to O(n log n), which matters for the 10,000 simulated paths.
   xs = x
   do i = n/2, 1, -1
      call sift_down(xs, n, i)
   end do
   do i = n, 2, -1
      temp = xs(1)
      xs(1) = xs(i)
      xs(i) = temp
      call sift_down(xs, i-1, 1)
   end do

   return
end subroutine sort


subroutine sift_down(values, n, root)
   implicit none
   integer, intent(in) :: n, root
   real*8, intent(inout) :: values(n)
   integer :: parent, child
   real*8 :: temp

   parent = root
   do while (2*parent <= n)
      child = 2*parent
      if (child < n) then
         if (values(child) < values(child+1)) child = child + 1
      end if
      if (values(parent) >= values(child)) exit
      temp = values(parent)
      values(parent) = values(child)
      values(child) = temp
      parent = child
   end do
end subroutine sift_down




subroutine NormalVar(x)
   implicit none

   real*8, intent(out) :: x
   real*8 :: u1, u2

   ! Generate two independent uniform(0,1) variables
   do
      call random_number(u1)
      if (u1 > tiny(u1)) exit
   end do
   call random_number(u2)

   ! Box–Muller transform
   x = sqrt(-2.0d0 * log(u1)) * cos(2.0d0 * acos(-1.0d0) * u2)

   return
end subroutine NormalVar



subroutine ItoIntegrate(npoints, path, W, integral)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: path(npoints), W(npoints)
   real*8,  intent(out) :: integral

   integral = 0.5d0 * sum( (W(2:npoints) - W(1:npoints-1)) &
                         * (path(1:npoints-1) + path(2:npoints)) )

   return
end subroutine ItoIntegrate


subroutine Integrate(npoints, path, delta, integral)
   implicit none

   integer, intent(in)  :: npoints
   real*8,  intent(in)  :: path(npoints)
   real*8,  intent(in)  :: delta
   real*8,  intent(out) :: integral

   integral = 0.5d0 * delta * sum(path(1:npoints-1) + path(2:npoints))

   return
end subroutine Integrate




subroutine intervalo_confianza_95(x, media, n, ic_low, ic_high)
   implicit none

   integer, intent(in)  :: n
   real(8), intent(in)  :: x(n)
   real(8), intent(in)  :: media
   real(8), intent(out) :: ic_low, ic_high

   real(8) :: sd, tcrit

   ! Sample standard deviation (vectorized)
   sd = sqrt( sum((x - media)**2) / dble(n - 1) )

   ! Critical value of Student's t distribution (95%)
   call t_critico_95(n - 1, tcrit)

   ! Confidence interval
   ic_low  = media - tcrit * sd / sqrt(dble(n))
   ic_high = media + tcrit * sd / sqrt(dble(n))

   return
end subroutine intervalo_confianza_95




subroutine t_critico_95(df, tcrit)
   implicit none

   integer, intent(in)  :: df
   real(8), intent(out) :: tcrit

   select case (df)
   case (1)
      tcrit = 12.706d0
   case (2)
      tcrit = 4.303d0
   case (3)
      tcrit = 3.182d0
   case (4)
      tcrit = 2.776d0
   case (5)
      tcrit = 2.571d0
   case (6)
      tcrit = 2.447d0
   case (7)
      tcrit = 2.365d0
   case (8)
      tcrit = 2.306d0
   case (9)
      tcrit = 2.262d0
   case (10)
      tcrit = 2.228d0
   case (15)
      tcrit = 2.131d0
   case (20)
      tcrit = 2.086d0
   case (30)
      tcrit = 2.042d0
   case default
      tcrit = 1.96d0   ! Normal approximation for df > 30
   end select

   return
end subroutine t_critico_95



end module numerics
