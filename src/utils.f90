module utils

  use mcfost_env
  use naleat, only : stream
  use constants
  use messages

  implicit none

  real, parameter :: VACUUM_TO_AIR_LIMIT=200.0000
  real, parameter :: AIR_TO_VACUUM_LIMIT=199.9352

!  public :: interp, integrate_trap, span, spanl, in_dir, Blambda, Bpnu, &
!       Bnu, system_call, get_NH, linear_1D_sorted, vacuum2air, is_file, is_dir, &
!       mcfost_update, get_mcfost_utils_version, is_nan_infinity, is_nan_infinity_vector, &
!       is_nan_infinity_matrix, locate, gaussslv, cross_product, &
!       gauss_legendre_quadrature, progress_bar, rotation_3d, cdapres, &
!       mcfost_get_ref_para, mcfost_get_yorick, mcfost_history, mcfost_v, &
!       update_utils, indgen, is_diff, real_equality, span_dp, spanl_dp, bilinear, &
!       read_comments, read_line, Blambda_dp
!
!  private
!
  interface interp
     module procedure  interp_sp
     module procedure  interp_dp
  end interface

  abstract interface
     pure real(8) function func(x)
       real(8), intent(in) :: x
     end function func
  end interface

  interface integrate_trap
     module procedure integrate_trap_func
     module procedure integrate_trap_array
  end interface integrate_trap

contains

function span(xmin,xmax,n)

  implicit none

  real, intent(in) :: xmin, xmax
  integer, intent(in) :: n
  real, dimension(n) :: span

  integer :: i
  real :: delta_x

  delta_x = (xmax-xmin)/real(n-1)
  span(1) = xmin
  do i=2,n
     span(i) = span(i-1) + delta_x
  enddo

  return

end function span

function span_dp(xmin,xmax,n, dk)

  implicit none
  integer, intent(in) ::dk
  real(kind=dp), intent(in) :: xmin, xmax
  integer, intent(in) :: n
  real(kind=dp), dimension(n) :: span_dp
  real(kind=dp) :: x1, x2
  integer :: istart, iend, i0

  integer :: i
  real(kind=dp) :: delta_x

  delta_x = (xmax-xmin)/real(n-1,kind=dp)

  if (dk < 0) then
  	x1 = xmax
  	x2 = xmin
  	istart = N-1
  	iend = 1
  	i0 = N
  else
  	x1 = xmin
  	x2 = xmax
  	istart = 2
  	iend = n
  	i0 = 1
  endif

  span_dp(i0) = x1
  do i=istart,iend,dk
     span_dp(i) = span_dp(i-dk) + dk * delta_x
  enddo

  return

end function span_dp

!************************************************************

function spanl(xmin,xmax,n)

  implicit none

  real, intent(in) :: xmin, xmax
  integer, intent(in) :: n
  real, dimension(n) :: spanl

  spanl = exp(span(log(abs(xmin)), log(abs(xmax)), n))

end function spanl

function spanl_dp(xmin,xmax,n,dk)

  implicit none
  integer, intent(in) :: dk
  real(kind=dp), intent(in) :: xmin, xmax
  integer, intent(in) :: n
  real(kind=dp), dimension(n) :: spanl_dp

  spanl_dp = exp(span_dp(log(abs(xmin)), log(abs(xmax)), n, dk))

end function spanl_dp

!************************************************************

real(kind=sp) function interp_sp(y, x, xp)
! linear interpolation between points
! performs a linear extrapolation between the first 2 or last 2 points
! in case of point cp outside x
! Modification: no extrapolation: returns value at xmin or xmax
! C. Pinte
! 26/01/07

  implicit none

  real(kind=sp), dimension(:), intent(in) :: x, y
  real(kind=sp) :: xp, frac

  integer :: n, j

  n=size(x) !; ny=size(y)

  !if (n /= ny) then
  !   write(*,*) "Error in interp : y and x must have same dim"
  !endif

  ! NO EXTRAPOLATION
  if (xp < minval(x)) then
     if (x(n) > x(1)) then ! x increasing
        interp_sp = y(1)
     else
        interp_sp = y(n)
     endif
     return
  endif
  if (xp > maxval(x)) then
     if (x(n) > x(1)) then ! x increasing
        interp_sp = y(n)
     else
        interp_sp = y(1)
     endif
     return
  endif

  ! Following the increase or decrease of x
  if (x(n) > x(1)) then ! x increasing
     search : do j=2,n-1
        if (x(j) > xp) exit search
     enddo search
     frac = (xp-x(j-1))/(x(j)-x(j-1))
     interp_sp = y(j-1) * (1.-frac)   + y(j) * frac
  else ! x decreasing
     search2 : do j=2,n-1
        if (x(j) < xp) exit search2
     enddo search2
     frac = (xp-x(j))/(x(j-1)-x(j))
     interp_sp = y(j) * (1.-frac)   + y(j-1) * frac
  endif

  return

end function interp_sp

!----------------------------

real(kind=dp) function interp_dp(y, x, xp)
! linear interpolation between points
! performs a linear extrapolation between the first 2 or last 2 points
! in case of point cp outside x
! Modification: no extrapolation: returns value at xmin or xmax
! C. Pinte
! 26/01/07

  implicit none

  real(kind=dp), dimension(:), intent(in) :: x, y
  real(kind=dp) :: xp, frac

  integer :: n, j

  n=size(x) !; ny=size(y)

  !if (n /= ny) then
  !   write(*,*) "Error in interp : y and x must have same dim"
  !endif


  ! NO EXTRAPOLATION
  if (xp < minval(x)) then
     if (x(n) > x(1)) then ! x increasing
        interp_dp = y(1)
     else
        interp_dp = y(n)
     endif
     return
  endif
  if (xp > maxval(x)) then
     if (x(n) > x(1)) then ! x increasing
        interp_dp = y(n)
     else
        interp_dp = y(1)
     endif
     return
  endif

  ! Following the increase or decrease of x
  if (x(n) > x(1)) then ! x increasing
     search : do j=2,n-1
        if (x(j) > xp) exit search
     enddo search
     frac = (xp-x(j-1))/(x(j)-x(j-1))
     interp_dp = y(j-1) * (1.-frac)   + y(j) * frac
  else ! x decreasing
     search2 : do j=2,n-1
        if (x(j) < xp) exit search2
     enddo search2
     frac = (xp-x(j))/(x(j-1)-x(j))
     interp_dp = y(j) * (1.-frac)   + y(j-1) * frac
  endif

  return

end function interp_dp

!**********************************************************************
function matdiag(A,n)
   !return the diagonal of a square matrix A(N,N)
   !as a vector of length n.
   integer, intent(in) :: n
   real(kind=dp), intent(in) :: A(n*n)
   ! real(kind=dp), intent(in) :: A(n,n)
   real(kind=dp) :: matdiag(n)

   ! do i = 1, n
   !    matdiag(i) = A(i,i)
   ! end do
   matdiag(:) = A(1::n+1)

   return
end function matdiag

subroutine Jacobi(a,b,x,n)
!solve a system Ax=b with the iterative jacobi method
   integer, intent(in) :: n
   real(kind=dp) :: a(n,n), b(n)
   real(kind=dp), intent(inout) :: x(n)

   real(kind=dp), parameter :: tol = 1d-10 ! Convergence tolerance
   !eventually, omega would be defined as a function of the eigen values of A
   real(kind=dp), parameter :: omega = 1.0 ! Damping factor (0 < omega < 1)
   integer, parameter :: nIterMax = 20000

   integer :: niter
   real(kind=dp) :: diff

   logical :: lconverged
   real(kind=dp) :: diag(n), x_new(n)

   diff = 0
   niter = 0
   lconverged = .false.
   do while (.not. lconverged)
      niter = niter + 1

      ! Calculate the new x values using the damped Jacobi method
      diag(:) = matdiag(A,n)
      x_new(:) = omega * (b(:) - matmul(A,x) + x(:) * diag(:)) / diag(:) + &
            (1.0_dp - omega) * x(:)

      diff = maxval(abs((x_new - x)/x_new))
      lconverged = (diff < tol)

      x = x_new
      if (niter > nIterMax) exit

   end do

   return
end subroutine jacobi

subroutine Jacobi_sparse(a,b,x,n)
!solve a system Ax=b with the iterative jacobi method for a sparse A matrix.
!This routine only iterates over x where diag(a) is != 0.
   integer, intent(in) :: n
   real(kind=dp) :: a(n,n), b(n)
   real(kind=dp), intent(inout) :: x(n)

   real(kind=dp), parameter :: tol = 1d-10 ! Convergence tolerance
   !eventually, omega would be defined as a function of the eigen values of A
   real(kind=dp), parameter :: omega = 1.0 ! Damping factor (0 < omega < 1)
   integer, parameter :: nIterMax = 20000

   integer :: niter
   real(kind=dp) :: diff

   logical :: lconverged
   real(kind=dp) :: diag(n), x_new(n)

   diff = 0
   niter = 0
   lconverged = .false.
   do while (.not. lconverged)
      niter = niter + 1

      ! Calculate the new x values using the damped Jacobi method
      diag(:) = matdiag(A,n)
      where (diag /= 0.0)
         x_new(:) = omega * (b(:) - matmul(A,x) + x(:) * diag(:)) / diag(:) + &
               (1.0_dp - omega) * x(:)
      endwhere
      diff = maxval(abs((x_new - x)/x_new),x_new > 0.0)
      lconverged = (diff < tol)

      x = x_new
      if (niter > nIterMax) exit

   end do

   return
end subroutine jacobi_sparse

subroutine GaussSlv(a, b, n)
  ! Solving a system of equations using Gauss elimination
  ! Not optimized: no partial pivoting search!!!
  ! C. Pinte
  ! 22/09/07

  implicit none

  integer, intent(in) :: n
  real(kind=dp), dimension(n,n), intent(inout) :: a
  real(kind=dp), dimension(n), intent(inout) :: b

  real(kind=dp) :: factor
  integer :: i, j, k, l

  if (n == 1) then
     b(n) = b(n) / a(n,n)
     return
  end if

  ! Matrix triangulation
  do i=1,n-1 ! Loop over columns
     do k=i+1,n ! Loop over rows
        factor = a(k,i)/a(i,i)
        ! Row operation
        do j=i+1,n
           a(k,j) = a(k,j) - a(i,j) * factor
        end do
        b(k) = b(k) - b(i) * factor
     end do
  end do
  b(n) = b(n) / a(n,n)

  ! Solving the triangular matrix
  do i=1,n-1
     k = n-i
     l = k+1
     do j = l, n
        b(k) = b(k) - b(j)*a(k,j)
     end do
     b(k) = b(k) / a(k,k)
  end do

  return

end subroutine GaussSlv

subroutine solve_lin(A, b, N)
   ! Solve a system Ax=b with minimization of the residual
   ! Wrapper around GaussSlv (any solver works).
   integer, intent(in) :: N
   real(kind=dp), intent(inout) :: A(N,N), b(N)
   real(kind=dp) :: Adag(N,N), bdag(N), res(N)

   bdag = b
   Adag = A

   call GaussSlv(A, b, n)

   !compute the difference (residual) between the new solution and old one (bdag)
   res(:) = bdag(:) - matmul(Adag(:,:),b(:))

   !solve for the residual
   call Gaussslv(Adag, res, N)

   !correct the new solution with the residual
   b(:) = b(:) + res(:)

   return
end subroutine solve_lin


function Ng_accelerate(m,n,x)
!
! Extrapolate a solution x of an iterative system Ax=b based on N previous
! iterations (solutions).
! (m) represents the size of the vector to extrapolate (for instance Nlevel or NlevelxNcells)
! (n) is the number of solutions (Ng_norder) ordered by increasing n : 1 most recent one, n oldest one.
!
! WARNING : dim(x(1,:)) should be n + 2 at least.
!
   integer, intent(in) :: m, n
   logical :: Ng_accelerate
   real(kind=dp), intent(inout) :: x(m,*)
   integer :: i, j, k
   real(kind=dp) :: x0(m), A(n, n), b(n), w, dy, di

   ng_accelerate = .false.

   A(:,:) = 0.0_dp; b(:) = 0.0_dp
   x0(:) = x(:,1)

   ! a test on x0(k) > 0 is not necessary here
   ! the knowledge of the value of x0 passed to the function is sufficient to prevent
   ! division by 0.
   do k=1, m !long loop here
         w = 1.0 / ( 1.0_dp + abs(x0(k)) )
         dy = x(k,2) - x0(k)
         do i=1, n
            di = w * (dy + x(k,i+2) - x(k,i+1))
            b(i) = b(i) + di*dy
            do j=1, n
               A(i,j) = A(i,j) + di * (dy + x(k,j+2) - x(k,j+1))
            enddo
         enddo
   enddo

   call solve_lin(A,b,n)

   !recombine into first (current) index.
   do i=1,n
      x0(:) = x0(:) + b(i) * ( x(:,i+1) - x(:,1) )
   enddo
   x(:,1) = x0(:)

   ng_accelerate = .true.

   return
end function Ng_accelerate


subroutine Accelerate(m,n,x)
!$ use omp_lib
!
! Parallel version of Ng_accelerate that works for all cells
! at the same time.
!
   integer, intent(in) :: m, n
   real(kind=dp), intent(inout) :: x(m,*)
   integer :: i, j, k
   real(kind=dp) :: x0(m), A(n, n), b(n), w, dy, di

   A(:,:) = 0.0_dp; b(:) = 0.0_dp
   x0(:) = x(:,1)

   !$omp parallel &
   !$omp default(none) &
   !$omp private(i,j,k)&
   !$omp private(w,dy,di)&
   !$omp shared(m,n,x,A,b,x0)
   !$omp do schedule(dynamic,1)
   do k=1, m
      ! w = 1.0 / ( 1.0_dp + abs(x0(k)) )
      if (x0(k) > 0.0) then
         ! w = 1.0 / ( x0(k)**2 )
         w = 1.0 / ( 1 + abs(x0(k)) )
         ! w = 1.0 / x0(k)
         dy = x(k,2) - x0(k)
         do i=1, n
            di = w * (dy + x(k,i+1) - x(k,i+2))
            b(i) = b(i) + di*dy
            do j=1, n
               A(i,j) = A(i,j) + di * (dy + x(k,j+1) - x(k,j+2))
            enddo
         enddo
      endif
   enddo
   !$omp end do
   !$omp end parallel

   call Gaussslv(A, b, n)
   !-> useful to minimise the residual here ? or redundant
   ! call solve_lin(A,b,n)

   !recombine into first (current) index.
   !x0 is needed otherwise x(:,1) is counted multiple time
   do i=1,n
      x0(:) = x0(:) + b(i) * ( x(:,i+1) - x(:,1) )
   enddo
   x(:,1) = x0(:)

   return
end subroutine Accelerate

subroutine check_ng_pops(m,n,o,x,xtot)
!Normalise extrapolated populations x (Nlevels,Ncells,Neq_ng)
!so that sum(x,dim=1) = xtot for each Neq_ng (mass conservation)
!if x < 0; x = abs(0)
   integer, intent(in) :: m,n,o
   real(kind=dp), intent(inout) :: x(m,n,o)
   real(kind=dp), intent(in) :: xtot(n)
   integer :: i, j
   real(kind=dp) :: dum(o)

   !take absolute value

   !$omp parallel &
   !$omp default(none) &
   !$omp private(i,j,dum)&
   !$omp shared(m,n,o,x,xtot)
   !$omp do schedule(dynamic,1)
   do i=1,n
      if (xtot(i) <= 0.0) cycle
      !sum of all levels for all solutions at cell i.
      dum = sum(abs(x(:,i,:)),dim=1)
      do j=1,m
         x(j,i,:) = abs(x(j,i,:)) * xtot(i) / dum(:)
      enddo
   enddo
   !$omp end do
   !$omp end parallel

   return
end subroutine check_ng_pops

!***********************************************************

subroutine rotation(xinit,yinit,zinit,u1,v1,w1,xfin,yfin,zfin)
  ! Performs a rotation of the vector (xinit,yinit,zinit)
  ! The result (xfin,yfin,zfin) is in
  ! le systeme de coordonnees o� le vecteur (u1,v1,w1)=(1,0,0).
  ! i.e. applies the same rotation that transforms
  ! (1,0,0) to (u1,v1,w1) on (xinit,yinit,zinit)
  ! C. Pinte : 1/03/06
  ! Nouvelle version d'une routine de F. M�nard

  implicit none

  real(kind=dp), intent(in) ::  xinit, yinit, zinit, u1, v1, w1
  real(kind=dp), intent(out) :: xfin, yfin, zfin

  real(kind=dp) :: cost, sint, sing, prod, theta

  ! atan2 also handles u1 = 0 (sin(theta) = sign of v1). A special case with
  ! sint = 1 for u1 = 0 used to mirror the frame when v1 < 0 (e.g. observer at azimuth 0).
  ! Directions along +z keep the azimuth of (u1,v1), however small: the ray-tracing
  ! uses (u1,v1) ~ 1e-20 for a face-on observer to set the reference axis of the image.
  ! atan2(0,0) = 0 for an exact +/-z direction.
  theta=atan2(v1,u1)
  cost=cos(theta)
  sint=sin(theta)
  sing = sqrt(max(0.0_dp, 1.0_dp - w1*w1))

  prod=cost*xinit + sint*yinit

  xfin = sing * prod + w1*zinit
  yfin = cost*yinit - sint*xinit
  zfin = sing*zinit - w1 * prod

  return

end subroutine rotation

!***********************************************************

function calc_mu0(mu,a)
  ! Solves the cubic equation: mu0**3 + (a-1)*mu0 - a*mu == 0
  ! Special form of the equation: x**3 + a1*x**2 + a2*x + a3,
  ! Using Tartaglia-Cardan formulas
  ! C. Pinte
  ! 01/09/08

  real(kind=dp), intent(in) :: mu, a
  real(kind=dp) :: calc_mu0

  real(kind=dp) :: a1, a2, a3, q, r, q3, qh, denom, theta, mu01, mu02, mu03, factor, factor3


  a1 = 0.0_dp
  a2 = a - 1.0_dp
  a3 = -a * mu

  q = (a1**2 - 3.0_dp*a2)/9.0_dp
  r = (2.0_dp*a1**3 - 9.0_dp*a1*a2 + 27.0_dp*a3)/54.0_dp
  q3 = q**3

  if ((q3 - r**2) >= 0.0_dp) then
     qh = sqrt(q)
     denom = sqrt(q3)
     theta = acos(r/denom)
     mu01 = -2.0_dp*qh*cos(theta/3.0_dp) - a1/3.0_dp
     mu02 = -2._dp*qh*cos((theta + two_pi)/3.0_dp) - a1/3.0_dp
     mu03 = -2._dp*qh*cos((theta + four_pi)/3.0_dp) - a1/3.0_dp
     if ((mu01 > 0.0_dp).and.(mu02 > 0.0_dp)) then
        call error("calc_mu0: 2 positives roots, mu01, mu02")
     else if ((mu01 > 0.0_dp).and.(mu03 > 0.0_dp)) then
        call error("calc_mu0: 2 positives roots, mu01, mu03")
     elseif ((mu02 > 0.0_dp).and.(mu03 > 0.0_dp)) then
        call error("calc_mu0: 2 positives roots, mu02, mu03")
     endif

     if (mu01 > 0.0_dp) calc_mu0 = mu01
     if (mu02 > 0.0_dp) calc_mu0 = mu02
     if (mu03 > 0.0_dp) calc_mu0 = mu03

  else
     factor = sqrt(r**2 - q3) + abs(r)
     factor3 = factor**one_third
     calc_mu0 = -1.0_dp*sign(1.0_dp,r)*(factor3 + q/factor3) - a1/3.0_dp
  endif

  return

end function calc_mu0

!***********************************************************

function Bnu(nu,T)
! Planck's law
! Bnu in SI: W.m-2.Hz-1.sr-1
! nu in Hz
! C. Pinte
! 17/10/7

  implicit none

  real(kind=dp) ,intent(in) :: nu
  real, intent(in) :: T
  real(kind=dp) :: Bnu

  real(kind=dp) :: hnu_kT

  hnu_kT = (hp * nu) / (kb * T)

  if (hnu_kT > 100._dp) then
     Bnu = 0.0_dp
  else
     Bnu = 2.0_dp*hp/c_light**2 * nu**3 / (exp(hnu_kT)-1.0_dp)
  endif

  return

end function Bnu

!***********************************************************

!-> note. Elemental function are too slow!
Function Bpnu (N,lambda,T)
! -----------------------------------------------------
! Return an array of planck functions at all wavelengths
! for the cell temperature.
! Bnu in W/m2/Hz/sr
! lambda in nm
! -----------------------------------------------------
integer, intent(in) :: N
real(kind=dp), intent(in) :: T, lambda(N)
real(kind=dp) :: hnu_kT, twohnu3_c2, Bpnu(N)
integer la

do la=1, N
   twohnu3_c2 = 2.*HC / (NM_TO_M * lambda(la))**3
   hnu_kT = hc_k / lambda(la) / T

   if (hnu_kT > 100.0) then
      Bpnu(la) = 0.0
   else
      Bpnu(la) = twohnu3_c2 / (exp(hnu_kT)-1.0)
   end if
enddo

return
end function bpnu

!***********************************************************

function Blambda(wl,T)
! Planck's law
! Blambda in SI: W.m-2.m-1.sr-1
! wl in m
! C. Pinte
! 23/05/09

  implicit none

  real ,intent(in) :: wl
  real, intent(in) :: T
  real :: Blambda

  real(kind=dp) :: hnu_kT

  hnu_kT = (hp * c_light)/ (kb * T * wl)

  if (hnu_kT > 100.) then
     Blambda = 0.0
  else
     Blambda = 2.0*hp*c_light**2 / wl**5 / (exp(hnu_kT)-1.0)
  endif

  return

end function Blambda

!******************************************************

function Blambda_dp(wl,T)
! Planck.s law
! Blambda in SI : W.m-2.s-1.sr-1
! wl in m
! C. Pinte
! 23/05/09

  implicit none

  real(kind=dp) ,intent(in) :: wl
  real, intent(in) :: T
  real(kind=dp) :: Blambda_dp

  real(kind=dp) :: hnu_kT

  hnu_kT = (hp * c_light)/ (kb * T * wl)

  if (hnu_kT > 700.) then
     Blambda_dp = 0.0_dp
  else
     Blambda_dp = 2.0_dp*hp*c_light**2 / wl**5 / (exp(hnu_kT)-1.0_dp)
  endif

  return

end function Blambda_dp

!******************************************************

function get_NH(NC)
  ! returns the number of Hydrogen atoms given the number of Carbon
  ! atoms (DL01 eq. 8)
  ! C. Pinte
  ! 30/01/07
  implicit none

  integer, intent(in) :: NC
  integer :: get_NH

  if (NC <= 25) then
     get_NH = floor(0.5*NC+0.5)
  else if (NC <= 100) then
     get_NH = floor(2.5*sqrt(real(NC))+0.5)
  else
     get_NH = floor(0.25*NC+0.5)
  endif

  return

end function get_NH

!***********************************************************

subroutine mcfost_setup()

  character(len=512) :: s
  integer ::  mcfost_git

  ! Utils: downloaded if missing or not the required version. If the required version is
  ! installed (e.g. restored from a CI cache), only a new release is downloaded, and the
  ! installed utils are kept with a warning if no source answers. The data directory is
  ! checked too: make writes utils/Version alone (Makefile, mcfost_env.o)
  if ((abs(installed_utils_version() - required_utils_version) < 1e-3) .and. &
       is_dir(trim(mcfost_utils)//"/Dust")) then
     call update_utils(.false., ltolerant=.true.)
  else
     call get_utils()
  endif
  ! Write date of the last time an update was searched for
  call write_last_update(0_8)

  ! We do not need to download the parameter files if we use the sources
  call get_environment_variable('MCFOST_GIT',s)
  if (s/="") then
     read(s,*) mcfost_git
     if (mcfost_git /= 1) call mcfost_get_ref_para()
  endif

  write(*,*) "MCFOST set-up was successful"

  write(*,*) "You can find the full documentation at:"
  write(*,*) trim(doc_webpage)

  return

end subroutine mcfost_setup

!***********************************************************

function mcfost_update(lforce_update, lmanual, n_days)

  use os

  logical, intent(in) :: lforce_update, lmanual
  integer, intent(in), optional :: n_days
  logical :: lupdate, mcfost_update

  character(len=512) :: cmd, url, url_sha1, last_version, current_binary
  character(len=40) :: mcfost_sha1, mcfost_update_sha1
  character(len=:), allocatable :: version_tmp, binary_tmp
  integer ::  syst_status, ios

  version_tmp = tmp_filename("version.txt")
  binary_tmp = tmp_filename("which_mcfost_binary.txt")

  ! Last version
  write(*,*) "Checking last version ..."
  syst_status = 0
  !cmd = "wget "//trim(webpage)//"/version.txt -q -T 5 -t 3"
  !cmd = "curl "//trim(webpage)//"version.txt -O -s"
  cmd = "curl "//trim(raw_webpage)//trim(version_file)//&
       ' -s | grep mcfost_release | awk ''NF>1{print $NF}'' | sed s/\"//g > '//shell_quote(version_tmp)
  call system_call(cmd, syst_status)
  if (syst_status/=0) then
     write(*,*) "ERROR: Cannot connect to MCFOST server."
     call exit_update(lmanual, n_days, lupdate)
     return
  endif

  ios=0
  open(unit=1, file=version_tmp, status='old',iostat=ios)
  read(1,*,iostat=ios) last_version
  close(unit=1,status="delete",iostat=ios)
  if ( (ios/=0) .or. (.not.is_digit(last_version(1:1)))) then
     write(*,*) "ERROR: Cannot get MCFOST last version number."
     write(*,*) "Cannot read version file."
     write(*,*) trim(webpage)
     call exit_update(lmanual, n_days, lupdate)
     return
  endif

  ! Do we need to update ? Only to a newer version: a development binary
  ! (version not released yet) is never replaced by the last release
  if (is_newer_version(last_version, mcfost_release)) then
     write(*,*) "New MCFOST version available: ", trim(last_version)
     lupdate = .true.
  else
     write(*,*) "MCFOST is up-to-date"
     lupdate = .false.
  endif
  if (lforce_update) then
     write(*,*) "Forcing update to ", trim(last_version)
     lupdate = .true.
  endif

  if (lupdate) then
     ! get the correct url corresponding to the system
     if (operating_system=="Linux ") then
        url = trim(webpage)//"mcfost_Linux-X64.tar.gz"
        url_sha1 = trim(webpage)//"mcfost_Linux-X64.sha1"
        write(*,*) "Your system is ", operating_system
     else if (operating_system=="Darwin") then
        if (architecture == "arm64") then
           url = trim(webpage)//"mcfost_macOS-ARM64.tar.gz"
           url_sha1 = trim(webpage)//"mcfost_macOS-ARM64.sha1"
        else
           url = trim(webpage)//"mcfost_macOS-X64.tar.gz"
           url_sha1 = trim(webpage)//"mcfost_macOS-X64.sha1"
        endif
             write(*,*) "Your system is ", operating_system, "on ", architecture
     else
        write(*,*) "Unknown operating system : error 2"
        write(*,*) "Cannot download new binary"
        call exit_update(lmanual, n_days, lupdate)
        return
     endif


     ! Download
     write(*,'(a32, $)') "Downloading the new version ..."
     cmd = "curl -L "//trim(url)//" -o mcfost_bin.tgz -s"    ; call system_call(cmd, syst_status)
     cmd = "curl -L "//trim(url_sha1)//" -o mcfost.sha1 -s"  ; call system_call(cmd, syst_status)
     if (syst_status==0) then
        write(*,*) "Done"
     else
        cmd = "rm -rf mcfost_bin.tgz"
        call system_call(cmd, syst_status)
        write(*,*) "ERROR during download. MCFOST has not been updated."
        call exit_update(lmanual, n_days, lupdate)
        return
     endif

     ! check sha
     write(*,'(a20, $)') "Checking binary ..."
     if (operating_system=="Linux ") then
        cmd = "sha1sum  mcfost_bin.tgz > mcfost_update.sha1"
     else if (operating_system=="Darwin") then
        cmd = "openssl sha1 mcfost_bin.tgz | awk '{print $2}' > mcfost_update.sha1"
     endif
     call system_call(cmd, syst_status)

     open(unit=1, file="mcfost.sha1", status='old',iostat=ios)
     read(1,*,iostat=ios) mcfost_sha1
     close(unit=1,status="delete",iostat=ios)

     open(unit=1, file="mcfost_update.sha1", status='old',iostat=ios)
     read(1,*,iostat=ios) mcfost_update_sha1
     close(unit=1,status="delete",iostat=ios)

     if ( (ios/=0) .or. (mcfost_sha1/=mcfost_update_sha1)) then
        !cmd = "rm -rf mcfost_update" ; call system_call(cmd, syst_status)
        write(*,*) " "
        write(*,*) "ERROR: binary sha1 is incorrect. MCFOST has not been updated."
        write(*,*) "The downloaded file has sha1: "
        write(*,*) mcfost_update_sha1
        write(*,*) "It should be:"
        write(*,*) mcfost_sha1
        call exit_update(lmanual, n_days, lupdate)
        return
     else
        write(*,*) "Done"
        write(*,'(a25, $)') "Decompressing binary ..."
        cmd = "mkdir -p mcfost_update ; tar xzf mcfost_bin.tgz -C mcfost_update ; rm -rf mcfost_bin.tgz"
        call system_call(cmd, syst_status)
        write(*,*) "Done"
     endif

     ! check where is the current binary
     call get_command_argument(0,current_binary)
     if (current_binary(1:1)/=".") then
        write(*,'(a28, $)') "Locating current binary ..."
        cmd = "which "//shell_quote(current_binary)// &
             " | awk '{print "//' "\"" $NF "\""'//"}' > "//shell_quote(binary_tmp)
        call system_call(cmd, syst_status)

        ios=0
        open(unit=1, file=binary_tmp, status='old',iostat=ios)
        read(1,*,iostat=ios) current_binary
        close(unit=1,status="delete",iostat=ios)

        if ( (ios/=0) .or. (.not.is_digit(last_version(1:1)))) then
           write(*,*) ""
           write(*,*) "ERROR: Cannot locate current MCFOST binary,"
           write(*,*) "the new binary will downloaded in the current directory."
        else
           write(*,*) "Done"
        endif
     endif

     ! make binary executable and update it
     write(*,'(a20, $)') "Updating binary ..."
     cmd = "chmod a+x mcfost_update/mcfost ; mv mcfost_update/mcfost "//shell_quote(current_binary)//" ; rm -rf mcfost_update"
     call system_call(cmd, syst_status)
     if (syst_status /= 0) then
        write(*,*) "ERROR : the update failed for some unknown reason"
        write(*,*) "You may want to have a look at the file named mcfost_update"
        call exit_update(lmanual, n_days, lupdate)
        return
     endif
     write(*,*) "Done"
     write(*,*) "MCFOST has been updated"
  endif ! lupdate

  ! Write date of the last time an update was searched for
  call write_last_update(0_8)

  mcfost_update = lupdate

  return

end function mcfost_update

!***********************************************************

logical function is_newer_version(version, reference)
  ! true if version (e.g. "4.1.15") is strictly newer than reference

  character(len=*), intent(in) :: version, reference

  integer, dimension(3) :: v, r
  integer :: i

  call parse_version(version, v)
  call parse_version(reference, r)

  is_newer_version = .false.
  do i=1, 3
     if (v(i) /= r(i)) then
        is_newer_version = (v(i) > r(i))
        return
     endif
  enddo

contains

  subroutine parse_version(str, n)
    ! "major.minor.patch", missing or unreadable numbers are 0

    character(len=*), intent(in) :: str
    integer, dimension(3), intent(out) :: n

    character(len=len(str)) :: s
    integer :: k, j, ios

    n = 0
    s = adjustl(str)
    do k=1, 3
       j = index(s, ".")
       if (j == 0) j = len_trim(s) + 1
       if (j > 1) read(s(1:j-1),*,iostat=ios) n(k)
       if (j > len_trim(s)) exit
       s = s(j+1:)
    enddo
  end subroutine parse_version

end function is_newer_version

!***********************************************************

subroutine exit_update(lmanual, n_days, lupdate)
  ! Exit update properly :
  !  - exit mcfost if it is a manual update
  !  - simply return if it is an auto-update

  logical, intent(in) :: lmanual
  integer, intent(in) :: n_days
  logical, intent(out) :: lupdate

  if (lmanual) then
     write(*,*) "Exiting."
     call exit(1)
  else ! if it is an auto-update, we don't exit
     lupdate = .false.
     ! We try again tomorrow : Write date of the last time an update was searched for - (mcfost_auto_update -1) days
     write(*,*) "WARNING: Skipping auto-update. MCFOST will try again tomorrow."
     call write_last_update(int(n_days-1,kind=8) * 86400_8)
  endif

  return

end subroutine exit_update

!***********************************************************

subroutine mcfost_history()

  character(len=512) :: cmd
  integer ::  syst_status

  ! Last version
  write(*,*) "Getting MCFOST history ..."
  cmd = "curl "//trim(webpage)//"history.txt"
  call system_call(cmd, syst_status)
  if (syst_status/=0) call error("Cannot get MCFOST history")
  write(*,*) " "

  return

end subroutine mcfost_history

!***********************************************************

subroutine mcfost_get_ref_para()

  character(len=512) :: cmd
  character(len=*), parameter :: ref_file = "ref"//para_format//".para"
  character(len=*), parameter :: ref_file_multi = "ref"//para_format//"_multi.para"
  character(len=*), parameter :: ref_file_3D = "ref"//para_format//"_3D.para"
  integer ::  syst_status

  ! reference files named after the parameter-file format, not the release

  write(*,*) "Getting MCFOST reference files: "//ref_file//" & "//ref_file_multi//" & "//ref_file_3D
  cmd = "curl "//trim(raw_webpage)//ref_file//" -O -s"
  call system_call(cmd, syst_status)
  cmd = "curl "//trim(raw_webpage)//ref_file_multi//" -O -s"
  call system_call(cmd, syst_status)
  cmd = "curl "//trim(raw_webpage)//ref_file_3D//" -O -s"
  call system_call(cmd, syst_status)
  if (syst_status/=0) call error("Cannot get MCFOST reference file")
  write(*,*) "Done"

  return

end subroutine mcfost_get_ref_para

!***********************************************************

subroutine mcfost_get_yorick()

  character(len=512) :: cmd
  character(len=128) :: yo_dir, yo_file1, yo_file2
  integer ::  syst_status

  yo_dir = "yorick/"
  yo_file1 = "mcfost_struct.i"
  yo_file2 = "mcfost_utils.i"

  write(*,*) "Getting MCFOST yorick files: ", trim(yo_file1), " ", trim(yo_file2)
  cmd = "curl "//trim(webpage)//trim(yo_dir)//trim(yo_file1)//" -O -s ; "//&
       "curl "//trim(webpage)//trim(yo_dir)//trim(yo_file2)//" -O -s"

  call system_call(cmd, syst_status)
  if (syst_status/=0) call error("Cannot get MCFOST yorick package")
  write(*,*) "Done"

  return

end subroutine mcfost_get_yorick

!***********************************************************

subroutine mcfost_v()

  character(len=512) :: cmd, last_version
  integer ::  syst_status, line_number, ios
  character(len=128) :: sline_number
  character(len=:), allocatable :: version_tmp, history_tmp, line_tmp

  syst_status = 0
  version_tmp = tmp_filename("version.txt")
  history_tmp = tmp_filename("history.txt")
  line_tmp = tmp_filename("line_number.txt")

  write(*,*) "Binary compiled the ",__DATE__," at ",__TIME__
#if defined (__INTEL_COMPILER)
  write(*,fmt='(" with INTEL compiler version ",i4)')  __INTEL_COMPILER
#endif
#if defined (__GFORTRAN__)
  write(*,fmt='(" with GFORTRAN compiler version ",i2,".",i1,".",i1)') __GNUC__ , __GNUC_MINOR__,  __GNUC_PATCHLEVEL__
#endif
#if defined (__G95__)
  write(*,fmt='(" with G95 compiler version ",i1,".",i2)') __G95__, __G95_MINOR__
#endif
  write(*,*) " "

  ! Last version
  write(*,*) "Checking last version ..."
  cmd = "curl "//trim(raw_webpage)//trim(version_file)//&
       ' -s | grep mcfost_release | awk ''NF>1{print $NF}'' | sed s/\"//g > '//shell_quote(version_tmp)
  call system_call(cmd, syst_status)
  if (syst_status/=0) &
       call error("Cannot get MCFOST last version number (Error 1)","'"//trim(cmd)//"' did not run as expected.")

  open(unit=1, file=version_tmp, status='old',iostat=ios)
  read(1,*,iostat=ios) last_version
  close(unit=1,status="delete",iostat=ios)

  if ((ios/=0) .or. (.not.is_digit(last_version(1:1)))) &
       call error("Cannot get MCFOST last version number (Error 2)","Cannot read new version file")

  ! Do we have the last version ?
  if (last_version == mcfost_release) then
     write(*,*) "MCFOST is up-to-date"
  else ! Print the history of new version
     write(*,*) "A new version of MCFOST is available: ", trim(last_version)

     ! Last version
     write(*,*)
     write(*,*) "Getting MCFOST history ..."
     cmd = "curl "//trim(webpage)//"history.txt -s -o "//shell_quote(history_tmp)
     call system_call(cmd, syst_status)
     if (syst_status/=0) call error("Cannot get MCFOST history")

     ! Getting line number of current version in history
     cmd = "grep -n "//trim(mcfost_release)//" "//shell_quote(history_tmp)//" | awk -F : '{print $1}' > "//shell_quote(line_tmp)
     call system_call(cmd, syst_status)
     open(unit=1, file=line_tmp, status='old',iostat=ios)
     read(1,*,iostat=ios) line_number
     close(unit=1,status="delete",iostat=ios)

     ! Printing history
     if (ios==0) then
        if (line_number > 1) then
           write(sline_number,*)  line_number-1
           write(*,*) "Changes since your version:"
           cmd = "head -"//trim(adjustl(sline_number))//" "//shell_quote(history_tmp)//" ; rm -f "//shell_quote(history_tmp)
           call system_call(cmd, syst_status)
        else
           write(*,*) "No changes found since your version (?????)"
        endif
        write(*,*) " "
        write(*,*) "Full history is available with mcfost -h"
        write(*,*) "The new version can be downloaded with mcfost -u"
     else
        cmd = "rm -f "//shell_quote(history_tmp)
        call system_call(cmd, syst_status)
        write(*,*) "ERROR: I did not find any modifications in the history"
        write(*,*) "Exiting"
     endif ! ios
  endif ! last_version = mcfost_release

  return

end subroutine mcfost_v

!***********************************************************

subroutine update_utils(lforce_update, ltolerant)
  ! The utils are released per version (utils_sources in mcfost_env: GitHub release
  ! utils-<version>, then the IPAG server), this binary uses the version it requires.
  ! The installed utils are updated if their version is not the required one, or if
  ! the release on the server has changed (sha1 of the tarball, saved by get_utils).
  ! ltolerant: if no source answers and the required version is installed, keep it (warning)

  logical, intent(in) :: lforce_update
  logical, intent(in), optional :: ltolerant

  real :: utils_current_version
  character(len=64) :: sha1_server, sha1_installed
  logical :: lupdate, lok

  sha1_server = ""
  utils_current_version =  get_mcfost_utils_version()
  write(*,*) "Installed MCFOST UTILS version ", utils_current_version
  write(*,*) "Required MCFOST UTILS version  ", required_utils_version

  if (lforce_update) then
     write(*,*) "Forcing update"
     lupdate = .true.
  else if (abs(utils_current_version - required_utils_version) > 1e-3) then
     lupdate = .true.
  else
     write(*,*) "Checking last release of MCFOST UTILS "//trim(utils_version_string())//" ..."
     call get_utils_sha1(sha1_server, lok)
     if (.not.lok) then
        if (present(ltolerant)) then
           if (ltolerant) then
              call warning("Cannot check the MCFOST UTILS release "//trim(utils_version_string())// &
                   ": keeping the installed utils", msg2="tried: "//trim(utils_sources_list()))
              return
           endif
        endif
        call error("Cannot get the MCFOST UTILS release "//trim(utils_version_string()), &
             msg2="tried: "//trim(utils_sources_list()))
     endif
     sha1_installed = read_sha1(trim(mcfost_utils)//"/"//trim(utils_sha1_file))
     lupdate = (sha1_installed /= sha1_server)
     if (.not.lupdate) write(*,*) "MCFOST UTILS is up-to-date"
  endif

  if (lupdate) then
     ! sha1 already known (release check): no second request, same source
     if (len_trim(sha1_server) == 40) then
        call get_utils(sha1_server)
     else
        call get_utils()
     endif
  endif

  return

end subroutine update_utils

!***********************************************************

subroutine get_utils(sha1_release)
  ! Downloads the utils of the required version, checks the sha1 of the tarball
  ! before extracting it and saves the sha1 to detect later releases
  ! sha1_release: sha1 already read by get_utils_sha1 (i_utils_source set), not read again

  character(len=*), intent(in), optional :: sha1_release

  character(len=2048) :: cmd
  character(len=512) :: tarball
  character(len=64) :: sha1_server, sha1_local
  integer :: syst_status, unit
  logical :: lok

  tarball = trim(mcfost_utils)//"/mcfost_utils.tgz.download"

  write(*,*) "Downloading MCFOST UTILS "//trim(utils_version_string())//" (this may take a while) ..."

  ! sha1 of the release, from the first source that answers: the tarball is then taken from it
  if (present(sha1_release)) then
     sha1_server = sha1_release
     lok = .true.
  else
     call get_utils_sha1(sha1_server, lok)
  endif
  if (.not.lok) call error("Cannot get MCFOST UTILS "//trim(utils_version_string()), &
       msg2="tried: "//trim(utils_sources_list()), msg3="this version may not be released yet")
  write(*,*) "from "//trim(utils_url())//"mcfost_utils.tgz"

  cmd = "mkdir -p "//shell_quote(mcfost_utils)//" ; curl -f -s -S -L --retry 3 --retry-delay 5 "// &
       shell_quote(trim(utils_url())//"mcfost_utils.tgz")//" -o "//shell_quote(tarball)
  call system_call(cmd, syst_status)
  if (syst_status /= 0) then
     call system_call("rm -f "//shell_quote(tarball), syst_status)
     call error("Error while downloading MCFOST UTILS")
  endif

  ! Integrity check: sha1sum (linux), shasum (macOS) or openssl
  cmd = "{ sha1sum "//shell_quote(tarball)//" || shasum -a 1 "//shell_quote(tarball)// &
       " || openssl sha1 -r "//shell_quote(tarball)// &
       " ; } 2>/dev/null | awk '{print $1}' > "//shell_quote(trim(tarball)//".sha1")
  call system_call(cmd, syst_status)
  sha1_local = read_sha1(trim(tarball)//".sha1")
  call system_call("rm -f "//shell_quote(trim(tarball)//".sha1"), syst_status)
  if (sha1_local /= sha1_server) then
     call system_call("rm -f "//shell_quote(tarball), syst_status)
     call error("MCFOST UTILS download is corrupted (sha1 does not match)", &
          msg2="downloaded: "//trim(sha1_local)//", expected: "//trim(sha1_server))
  endif

  ! --no-same-owner: files belong to the user even if tar runs as root (e.g. setuid tar)
  cmd = "tar xzf "//shell_quote(tarball)//" --no-same-owner -C "//shell_quote(mcfost_utils)//" && rm -f "//shell_quote(tarball)
  call system_call(cmd, syst_status)
  if (syst_status /= 0) call error("Error while extracting MCFOST UTILS")

  ! sha1 of the installed release
  open(newunit=unit, file=trim(mcfost_utils)//"/"//trim(utils_sha1_file), status="replace")
  write(unit,'(a)') trim(sha1_server)
  close(unit)

  write(*,*) "Done"

  return

end subroutine get_utils

!***********************************************************

function utils_version_string()
  ! Directory of the required utils version on the server, e.g. "4.1"

  character(len=16) :: utils_version_string

  write(utils_version_string,'(f0.1)') required_utils_version

end function utils_version_string

!***********************************************************

function utils_url()
  ! Directory of the required version on the source in use

  character(len=528) :: utils_url ! source (512) and version

  utils_url = trim(utils_sources(i_utils_source))//trim(utils_version_string())//"/"

end function utils_url

!***********************************************************

function utils_sources_list()
  ! URLs of the required version on all the sources, for messages

  character(len=2048) :: utils_sources_list
  integer :: i

  utils_sources_list = ""
  do i=1, n_utils_sources
     if (i > 1) utils_sources_list = trim(utils_sources_list)//", "
     utils_sources_list = trim(utils_sources_list)//trim(utils_sources(i))//trim(utils_version_string())//"/"
  enddo

end function utils_sources_list

!***********************************************************

subroutine get_utils_sha1(sha1, lok)
  ! sha1 of the utils tarball of the required version, from the first source that
  ! answers (utils_sources); that source is then used for the download (i_utils_source)

  character(len=64), intent(out) :: sha1
  logical, intent(out) :: lok

  character(len=512) :: filename
  integer :: syst_status, i

  filename = trim(mcfost_utils)//"/mcfost_utils.sha1.download"
  lok = .false.
  do i=1, n_utils_sources
     i_utils_source = i
     ! --connect-timeout: a server that does not answer is skipped quickly
     call system_call("mkdir -p "//shell_quote(mcfost_utils)//" ; curl -f -s -S -L --connect-timeout 10 "// &
          "--retry 2 --retry-delay 5 "//shell_quote(trim(utils_url())//"mcfost_utils.sha1")//" -o "// &
          shell_quote(filename), syst_status)
     sha1 = ""
     if (syst_status == 0) sha1 = read_sha1(filename)
     call system_call("rm -f "//shell_quote(filename), syst_status)
     lok = (len_trim(sha1) == 40)
     if (lok) exit
     if (i < n_utils_sources) write(*,*) "MCFOST UTILS not available from "//trim(utils_url())//", trying the next source"
  enddo

end subroutine get_utils_sha1

!***********************************************************

function read_sha1(filename)
  ! sha1 in a file: last word of the first line, i.e. the hash alone or the
  ! openssl format "SHA1(file)= hash". Empty if the file cannot be read.

  character(len=*), intent(in) :: filename
  character(len=64) :: read_sha1

  character(len=256) :: line
  integer :: ios, i, unit

  read_sha1 = ""
  open(newunit=unit, file=trim(filename), status="old", iostat=ios)
  if (ios /= 0) return
  read(unit,'(a)',iostat=ios) line
  close(unit)
  if (ios /= 0) return
  line = adjustl(line)
  i = index(trim(line), " ", back=.true.)
  read_sha1 = adjustl(line(i+1:))

end function read_sha1

!***********************************************************

real function installed_utils_version()
  ! Version of the installed utils, 0 if there are none (no error, unlike get_mcfost_utils_version)

  integer :: ios, unit
  logical :: lexist

  installed_utils_version = 0.0
  inquire(file=trim(mcfost_utils)//"/Version", exist=lexist)
  if (.not.lexist) return
  open(newunit=unit, file=trim(mcfost_utils)//"/Version", status='old', iostat=ios)
  if (ios /= 0) return
  read(unit,*,iostat=ios) installed_utils_version
  if (ios /= 0) installed_utils_version = 0.0
  close(unit)

end function installed_utils_version

!***********************************************************

real function get_mcfost_utils_version()

  integer :: ios, unit

  ! Check utils directory
  get_mcfost_utils_version = 0.0
  open(newunit=unit, file=trim(mcfost_utils)//"/Version", status='old',iostat=ios)
  if (ios /= 0) then
     write(*,*) "I could not find the file: "//trim(mcfost_utils)//"/Version"
     call error("I could not find current MCFOST utils version")
  endif
  read(unit,*,iostat=ios) get_mcfost_utils_version
  close(unit)
  if (ios /= 0) then
     write(*,*) "I could not read the version number in file: "//trim(mcfost_utils)//"/Version"
     get_mcfost_utils_version = 0.0
  endif

  if (abs(get_mcfost_utils_version) < 1e-6) call error("I could not find current MCFOST utils version")

  return

end function get_mcfost_utils_version

!***********************************************************

function indgen(n)

  integer, intent(in) :: n
  integer, dimension(n) :: indgen

  integer :: i

  do i=1,n
     indgen(i) = i
  enddo

  return

end function indgen

!************************************************************

function is_digit(ch) result(res)
  ! Returns .true. if ch is a digit (0,1,...,9) and .false. otherwise
  ! From stringmod.f90 by George Benthien
  ! http://www.gbenthien.net/strings/index.html

  character, intent(in) :: ch
  logical :: res

  select case(ch)
  case('0':'9')
     res=.true.
  case default
     res=.false.
  end select

  return

end function is_digit

!************************************************************

function is_diff(a,b)

  logical is_diff
  real(kind=dp), intent(in) :: a,b

  if (abs(a-b) > 0.5e-5 * abs(a+b)) then
     is_diff = .true.
  else
     is_diff = .false.
  endif

end function is_diff

!************************************************************

subroutine lgnd(lmax,x,p)
  ! Subroutine to generate Legendre polynomials P_L(X)
  ! for L = 0,1,...,LMAX with given X.

  ! This computer program is part of the book, "An Introduction to
  ! Computational Physics," written by Tao Pang and published and
  ! copyrighted by Cambridge University Press in 1997.
  ! Program 5.4 : originally named LGND

  ! 29/08/11 : C. Pinte : translated in fortran 90

  integer, intent(in) :: lmax
  real(kind=dp), intent(in) :: x
  real(kind=dp), dimension(0:lmax), intent(out) :: P

  integer :: l

  P(0) = 1._dp
  P(1) = x
  do l = 1, lmax-1
     P(l+1) = ((2.0*l+1)*x*P(l)-l*P(l-1))/(l+1)
  enddo

  return

end subroutine lgnd

!************************************************************

logical function is_dir(filename)

  character(len=*), intent(in) :: filename

#if defined (__INTEL_COMPILER)
  inquire(directory=trim(filename),exist=is_dir)
#else
  inquire(file=trim(filename),exist=is_dir)
#endif

  return

end function is_dir

!************************************************************

logical function is_file(filename)

  character(len=*), intent(in) :: filename

  inquire(file=trim(filename),exist=is_file)

  return

end function is_file

!************************************************************

function in_dir(filename,dir_list, status)

  character(len=*), intent(in) :: filename
  character(len=*), dimension(:), intent(in) :: dir_list
  character(len=128) :: in_dir

  integer, intent(out), optional  :: status

  logical :: is_file
  integer :: i

  in_dir = "None"
  if (present(status)) status = 1
  do i=1,size(dir_list)
     inquire(file=trim(dir_list(i))//"/"//trim(filename),exist=is_file)
     if (is_file) then
        in_dir = dir_list(i)
        if (present(status)) status = 0
        return
     endif
  enddo !i

  return

end function in_dir

!************************************************************

subroutine system_call(cmd, status)
  ! Runs cmd with the shell. Paths and other user strings must be quoted
  ! with shell_quote. status: exit status of the command, or -1 if it could not be run

  implicit none

  character(len=*), intent(in) :: cmd
  integer, intent(out), optional :: status

  integer :: exitstat, cmdstat

  exitstat = 0
  call execute_command_line(cmd, wait=.true., exitstat=exitstat, cmdstat=cmdstat)
  if (cmdstat /= 0) exitstat = -1
  if (present(status)) status = exitstat

  return

end subroutine system_call

!************************************************************

function shell_quote(str) result(quoted)
  ! Quotes str as a single shell word: 'str', with each ' written as '\''.
  ! Nothing inside single quotes is interpreted by the shell (spaces, $, `, ", ;)

  character(len=*), intent(in) :: str
  character(len=:), allocatable :: quoted

  integer :: i

  quoted = "'"
  do i=1, len_trim(str)
     if (str(i:i) == "'") then
        quoted = quoted//"'\''"
     else
        quoted = quoted//str(i:i)
     endif
  enddo
  quoted = quoted//"'"

end function shell_quote

!************************************************************

function tmp_filename(name) result(filename)
  ! Name of a temporary file unique to this process: $TMPDIR/mcfost_<pid>_<name>
  ! ($TMPDIR defaults to /tmp). Jobs running in the same directory no longer
  ! share temporary files, and the working directory may be read-only.

  use iso_c_binding, only : c_int

  character(len=*), intent(in) :: name
  character(len=:), allocatable :: filename

  interface
     function c_getpid() bind(C, name="getpid") result(pid)
       import :: c_int
       integer(c_int) :: pid
     end function c_getpid
  end interface

  character(len=512) :: tmpdir
  character(len=16) :: spid
  integer :: l, status

  call get_environment_variable("TMPDIR", tmpdir, length=l, status=status)
  if ((status /= 0) .or. (l == 0)) tmpdir = "/tmp"
  write(spid,'(i0)') c_getpid()
  filename = trim(tmpdir)//"/mcfost_"//trim(spid)//"_"//trim(name)

end function tmp_filename

!************************************************************

function unix_time()
  ! Current time in seconds since 1970-01-01 UTC (as "date +%s"), from the C library

  use iso_c_binding, only : c_long, c_ptr, c_null_ptr

  integer(kind=8) :: unix_time

  interface
     function c_time(tloc) bind(C, name="time") result(t)
       import :: c_long, c_ptr
       type(c_ptr), value :: tloc
       integer(c_long) :: t
     end function c_time
  end interface

  unix_time = int(c_time(c_null_ptr), kind=8)

end function unix_time

!************************************************************

subroutine write_last_update(offset)
  ! Records the time of the last search for an update in the utils directory,
  ! minus offset seconds (to search again earlier than mcfost_auto_update days)

  integer(kind=8), intent(in) :: offset

  integer :: unit, ios

  open(newunit=unit, file=trim(mcfost_utils)//"/.last_update", status="replace", action="write", iostat=ios)
  if (ios /= 0) then
     call warning("cannot write "//trim(mcfost_utils)//"/.last_update")
     return
  endif
  write(unit,'(i0)') unix_time() - offset
  close(unit)

end subroutine write_last_update

!************************************************************

subroutine Gauss_Legendre_quadrature(x1,x2,n, x,w)
  ! Computes the abscissas and weights of the
  ! Gauss-Legendre n-point quadrature formula.
  !
  ! Inputs :
  ! - x1 and x2 are the lower and upper limits of integration,
  ! - n is the number of points
  !
  ! Outputs :
  !  - arrays x and w of length n, containing abscissas and weights

  ! - 20/06/05 by RGA.
  ! - modified 31/01/13 by C. Pinte

  implicit none

  integer, intent(in) :: n  ! Order of the quadrature

  real(kind=dp), intent(in) :: x1, x2 ! Lower and upper integration limit
  real(kind=dp), dimension(n), intent(out) :: x, w ! abscissas and weights

  real(kind=dp), parameter :: eps = 3.0d-14
  real(kind=dp) :: dn, dj, p1, p2, p3, pp, xl, xm, z, z1
  integer :: i, j, m
  logical :: conv

  ! The roots are symmetric in the interval, so we only have to find half of them.
  m = (n+1)/2
  xm = 0.5_dp * (x2+x1)
  xl = 0.5_dp * (x2-x1)

  dn = real(n,kind=dp)

  do i=1,m ! Loop over the desired roots
     z = cos(pi*(real(i,kind=dp)-0.25_dp)/(dn+0.5_dp))
     ! Starting with the above approximation to the ith root, we
     ! enter the main loop of refinement by Newton's method
     conv = .false.
     do while (.not.conv)
        p1 = 1.0_dp ; p2 = 0.0_dp

        ! Loop up the recurrence relation to get the Legendre polynomial evaluated at z
        do j = 1, n
           dj=real(j,kind=dp)
           p3 = p2
           p2 = p1
           p1 = ((2.0_dp*dj-1.0_dp)*z*p2 - (dj-1.0_dp)*p3)/dj
        enddo ! j

        ! p1 is now the desired Legendre polynomial. We next compute pp, its
        ! derivative, by a standard relation involving also p2, the
        ! polynomial of one lower order.
        pp = dn * (z * p1 - p2) / (z * z - 1.0_dp)

        ! Newton's method.
        z1 = z
        z = z1 - p1 / pp
        conv = abs(z-z1) <= eps
     enddo ! conv

     ! Scale the root to the desired interval, and put in its symmetric counterpart.
     x(i) = xm - xl * z
     x(n+1-i) = xm + xl * z

     ! Compute the weight and its symmetric counterpart.
     w(i) = 2.0_dp * xl / ((1.0_dp - z * z) * pp * pp)
     w(n+1-i) = w(i)
  enddo ! i

  return

end subroutine Gauss_Legendre_quadrature

!************************************************************

logical function real_equality(x,y)

  real, intent(in) :: x, y

  real_equality = .false.
  if (abs(x) < tiny_real) then
     if (abs(y) < tiny_real) then
        real_equality = .true.
     endif
  else
     real_equality = abs(x-y) < 1e-5 * abs(x)
  endif

  return

end function real_equality

!************************************************************

function rotation_3d(axis,angle,v)
  ! Rotates a vector around an axis vector in 3D.
  !
  !  Parameters:
  !    - axis : the axis vector for the rotation. Must be normalized !
  !    - angle :the angle, in degrees, of the rotation.
  !    - v : the vector to be rotated.
  !  Output: the rotated vector.
  !
  ! C. Pinte 17/07/14


  real(kind=dp), dimension(3), intent(in) :: axis, v
  real(kind=dp), intent(in) :: angle
  real(kind=dp), dimension(3) :: rotation_3d

  real(kind=dp), dimension(3) :: vn, vn2, vp
  real(kind=dp) :: norm

  ! Compute the parallel component of the vector.
  vp(:) = dot_product(v, axis) * axis(:)

  ! Compute the normal component of the vector.
  vn(:) = v(:) - vp(:)

  norm = sqrt(sum(vn*vn))
  if (norm < tiny_dp) then
     rotation_3d(:) = vp(:)
     return
  endif
  vn(:) = vn(:)/norm

  ! Compute a second vector, lying in the plane, perpendicular
  ! to vn, and forming a right-handed system.
  vn2(:) = cross_product(axis, vn)

  ! Rotate the normal component by the angle.
  vn(:) = norm * (cos(angle * deg_to_rad) * vn(:) + sin(angle * deg_to_rad) * vn2(:))

  ! The rotated vector is the parallel component plus the rotated component.
  rotation_3d(:) = vp(:) + vn(:)

  return

end function rotation_3d

!************************************************************

function cross_product(v1, v2)

  real(kind=dp), dimension(3), intent(in) :: v1, v2
  real(kind=dp), dimension(3) :: cross_product

  cross_product(1) = v1(2) * v2(3) - v1(3) * v2(2)
  cross_product(2) = v1(3) * v2(1) - v1(1) * v2(3)
  cross_product(3) = v1(1) * v2(2) - v1(2) * v2(1)

  return

end function cross_product

!************************************************************

subroutine progress_bar(j)
  ! progress bar with steps of 2%
  ! j must be between 0 and 50

  integer, intent(in) :: j
  integer :: k
  character(len=58) :: bar

  bar = " ???% |                                                  |"
  write(unit=bar(2:4),fmt="(i3)") 2*j
  do k=1,j
     bar(7+k:7+k)="="
  enddo

  ! print the progress bar.
  write(unit=6,fmt="(a1,a58)",advance="no") char(13), bar
  if (j/=50) then
     flush(unit=6)
  else
     write(unit=6,fmt=*)
  endif

  return

end subroutine progress_bar

!************************************************************

subroutine cdapres(cospsi, phi, u0, v0, w0, u1, v1, w1)
!***************************************************
!*--------DIRECTION COSINES AFTER SCATTERING-----
!*
!*        U0,V0 ET W0 ; DIRECTION COSINES BEFORE
!*        U1,v1 and w1 ; DIRECTION COSINES AFTER
!*        U ; ALONG X
!*        V ; ALONG Y    X TOWARDS OBSERVER
!*        W ; ALONG Z
!*
!*        COSPSI = COSINE OF THE SCATTERING ANGLE
!*        PHI = AZIMUTH
!*
!*        FRANCOIS MENARD, 21 NOVEMBRE 1988, UDEM
!*
!***************************************************
! 06/12/05 : - double precision due to bug on Icare
!            - reduction nbre d'op�rations
!            (C. Pinte)
!***************************************************

  implicit none

  real(kind=dp), intent(in) :: cospsi, phi, u0, v0, w0
  real(kind=dp), intent(out) :: u1, v1, w1

  real(kind=dp) :: cpsi, spsi, cphi, sphi, a, b,c, Aw0, Cm1

  cpsi = cospsi
  spsi = sqrt(1.0_dp - cpsi*cpsi)
  sphi = sin(phi)
  cphi = cos(phi)

  a = spsi * cphi
  b = spsi * sphi

  ! Calculation of u1,v1 and w1
  if ( abs(w0) <= 0.999999 ) then
     c = sqrt(1.0_dp - w0*w0)
     cm1 = 1.0_dp/c
     aw0 = a*w0
     u1 = ( aw0*u0 - b*v0 ) * cm1 + cpsi*u0
     v1 = ( aw0*v0 + b*u0 ) * cm1 + cpsi*v0
     w1 =  cpsi*w0 - a*c
  else
     u1 = a
     v1 = b
     w1 = cpsi!*w0
  endif

  return

end subroutine cdapres

!***********************************************************

subroutine read_comments(iunit)
  ! Skip comment lines starting with a #

  integer, intent(in) :: iunit
  logical :: comment_found
  character(len=128) :: line

  comment_found = .true.
  do while(comment_found)
     read (iunit, fmt=*) line
     line = adjustl(line)
     if (line(1:1) /= '#') comment_found = .false.
  enddo
  backspace(iunit)

  return

end subroutine read_comments

subroutine read_line(unit,FMT,line,Nread,commentchar)
   !
   !Get next line which is not a comment line nor an empty line
   !return that line and the len of the line Nread

   character(len=*), intent(out) :: line
   character(len=*), optional :: commentchar
   character(len=1) :: com
   integer, intent(out) :: Nread
   integer, intent(in) :: unit
   integer :: EOF
   character(len=*), intent(in) :: FMT

   Nread = 0
   EOF = 0

   com = "#"
   if (present(commentchar)) then
      com = commentchar
   endif

   do while (EOF == 0)
      read(unit, FMT, IOSTAT=EOF) line !'(512A)'
      Nread = len(trim(line))
      !comment or empty ? -> go to next line
      if ((line(1:1).eq.com).or.(Nread==0)) cycle
      ! line read exit ! to process it
      exit
   enddo ! if EOF > 0 reaches end of file, leaving

   return
end subroutine read_line

! NaN and infinity tests on the IEEE 754 bit pattern of a double.
! Comparisons such as y /= y, and the ieee_is_nan / ieee_is_finite
! intrinsics, are folded to constants under -ffinite-math-only (gfortran)
! and -fp-model fast (ifort/ifx), which our release flags use. Integer
! operations on the bits are not affected by these flags.

elemental logical function is_nan_dp(y)
   use, intrinsic :: iso_fortran_env, only : int64
   real(kind=dp), intent(in) :: y
   integer(int64) :: bits

   bits = transfer(y, bits)
   ! exponent bits all set and non-zero mantissa
   is_nan_dp = (iand(shiftr(bits,52), 2047_int64) == 2047_int64) .and. &
        (iand(bits, 4503599627370495_int64) /= 0_int64)
end function is_nan_dp

elemental logical function is_inf_dp(y)
   use, intrinsic :: iso_fortran_env, only : int64
   real(kind=dp), intent(in) :: y
   integer(int64) :: bits

   bits = transfer(y, bits)
   ! exponent bits all set and zero mantissa (either sign)
   is_inf_dp = (iand(shiftr(bits,52), 2047_int64) == 2047_int64) .and. &
        (iand(bits, 4503599627370495_int64) == 0_int64)
end function is_inf_dp

elemental logical function is_finite_dp(y)
   use, intrinsic :: iso_fortran_env, only : int64
   real(kind=dp), intent(in) :: y
   integer(int64) :: bits

   bits = transfer(y, bits)
   is_finite_dp = (iand(shiftr(bits,52), 2047_int64) /= 2047_int64)
end function is_finite_dp

function is_nan_infinity(y)
   ! 0 : finite, 1 : NaN, 2 : +/- infinity
   real(kind=dp), intent(in) :: y
   integer :: is_nan_infinity

   is_nan_infinity = 0
   if (is_nan_dp(y)) then
      write(*,*) "(Nan):", y
      is_nan_infinity = 1
      return
   else if (is_inf_dp(y)) then
      write(*,*) "(infinity):", y
      is_nan_infinity = 2
      return
   end if

   return
end function is_nan_infinity

function is_nan_infinity_matrix(y)
    ! 0 : all finite, 1 : NaN found, 2 : +/- infinity found (first offending element is printed)
    real(kind=dp), intent(in) :: y(:,:)
    integer :: is_nan_infinity_matrix, i, j

    is_nan_infinity_matrix = 0
    do j=1, size(y,2)
       do i=1, size(y,1)
          if (is_nan_dp(y(i,j))) then
             write(*,*) "(Nan):", y(i,j), " i=", i, " j=",j
             is_nan_infinity_matrix = 1
             return
          else if (is_inf_dp(y(i,j))) then
             write(*,*) "(infinity):", y(i,j), " i=", i, " j=",j
             is_nan_infinity_matrix = 2
             return
          end if
       end do
    end do
    return
end function is_nan_infinity_matrix

function is_nan_infinity_vector(y)
    ! 0 : all finite, 1 : NaN found, 2 : +/- infinity found (first offending element is printed)
    real(kind=dp), intent(in) :: y(:)
    integer :: is_nan_infinity_vector, i

    is_nan_infinity_vector = 0
    do i=1,size(y)
       if (is_nan_dp(y(i))) then
          write(*,*) "(Nan):", y(i), " i=", i
          is_nan_infinity_vector = 1
          return
       else if (is_inf_dp(y(i))) then
          write(*,*) "(infinity):", y(i), " i=", i
          is_nan_infinity_vector = 2
          return
       end if
    end do
    return
end function is_nan_infinity_vector

function vacuum2air(Nlambda, lambda_vac) result(lambda_air)
   !wavelength in nm
   integer, intent(in) :: Nlambda
   real(kind=dp), dimension(Nlambda), intent(in) :: lambda_vac
   real(kind=dp), dimension(Nlambda) :: lambda_air
   real(kind=dp), dimension(Nlambda) :: sqwave, reduction

   where (lambda_vac >= VACUUM_TO_AIR_LIMIT)
      sqwave = 1.0_dp /(lambda_vac**2)
      reduction = 1.0_dp + 2.735182d-4 + &
           (1.314182 + 2.76249d4 * sqwave) * sqwave
      lambda_air = lambda_vac / reduction
   elsewhere(lambda_vac < VACUUM_TO_AIR_LIMIT)
      lambda_air = lambda_vac
   end where

   return
 end function vacuum2air

 function air2vacuum(Nlambda, lambda_air) result(lambda_vac)
   !wavelength in nm
   integer, intent(in) :: Nlambda
   real(kind=dp), dimension(Nlambda), intent(in) :: lambda_air
   real(kind=dp), dimension(Nlambda) :: lambda_vac
   real(kind=dp), dimension(Nlambda) :: sqwave, increase

   where (lambda_air >= AIR_TO_VACUUM_LIMIT)
      sqwave = (1.0d7 / lambda_air)**2
      increase = 1.0000834213d+00 + &
           2.406030d6/(1.30d10 - sqwave) + &
           1.5997d4/(3.89d9 - sqwave)
      lambda_vac = lambda_air * increase
   else where(lambda_air < AIR_TO_VACUUM_LIMIT)
      lambda_vac = lambda_air
   end where

   return
 end function air2vacuum


function locate(xx,x,mask)
   ! wrapper function to locate the position of x in array xx.
   ! the closest position is returned.
   real(kind=dp), dimension(:), intent(in) :: xx
   real(kind=dp), intent(in) :: x
   logical, intent(in), dimension(:), optional :: mask
   integer :: locate

   if (present(mask)) then
      locate = minloc((xx-x)**2,1,mask=mask)
   else
      ! 1D array
      locate = minloc((xx-x)**2,1) !(xx(:)-x)*(xx(:)-x)
   end if

   return
end function locate

 function bilinear(N,xi,i0,M,yi,j0,f,xo,yo)
   !bilinear interpolation of the function f(N,M)
   !defined on points xi(N), yi(M) at real xo, real yo.
   !TO DO: add automatic finding of i0 and j0
   real(kind=dp) :: bilinear
   integer, intent(in) :: N, M
   real(kind=dp), intent(in) :: xi(N),yi(M),f(N,M)
   real(kind=dp), intent(in) :: xo,yo
   integer, intent(in) :: i0, j0
   real(kind=dp) :: norm, f11, f21, f12, f22

   norm = ((xi(i0) - xi(i0-1)) * (yi(j0) - yi(j0-1)))
   f11 = f(i0-1,j0-1)
   f21 = f(i0,j0-1)
   f12 = f(i0-1,j0)
   f22 = f(i0,j0)

   bilinear = ((f11 * (xi(i0) - xo) * (yi(j0) - yo) + &
      f21 * (xo - xi(i0-1)) * (yi(j0) - yo) + &
      f12 * (xi(i0) - xo) * (yo - yi(j0-1)) + &
      f22 * (xo - xi(i0-1)) * (yo - yi(j0-1)))) / norm

   return
 end function bilinear

 function linear_1D_sorted(n,x,y, np,xp)
   ! assumes that both x and xp are in increasing order
   ! We only loop once over the initial array, and we only perform 1 test per element
   ! TO DO:
   !  - the bounds are not well handled

   integer, intent(in)                      :: n, np
   real(kind=dp), dimension(n),  intent(in) :: x,y
   real(kind=dp), dimension(np), intent(in) :: xp
   real(kind=dp), dimension(np)             :: linear_1D_sorted

   real(kind=dp) :: t
   integer :: i, j, i0, j0

   linear_1D_sorted(:) = 0.0_dp

   j0=np+1
   do j=1, np
      if (xp(j) > x(1)) then
         j0 = j
         exit
      endif
   enddo
   !write(*,*) "jstar=",j0, xp(j0), x(1)

   ! We perform the 2nd pass where we do the actual interpolation
   ! For points larger than x(n), value will stay at 0
   i0 = 2
   do j=j0, np
      loop_i : do i=i0, n
         if (x(i) > xp(j)) then
            t = (xp(j) - x(i-1)) / (x(i) - x(i-1))
            !write(*,*) j,i, t
            linear_1D_sorted(j) = (1.0_dp - t) * y(i-1)  + t * y(i)
            i0 = i
            exit loop_i
         endif
      enddo loop_i
   enddo


   return
 end function linear_1D_sorted

 function E1 (x)
   !First exponential integral
   real(kind=dp), dimension(6) :: a6
   real(kind=dp), dimension(4) :: a4, b4
   real(kind=dp), intent(in) :: x
   real(kind=dp) :: E1

   a6(:) = 1.0_dp * (/-0.57721566,  0.99999193, -0.24991055,0.05519968, -0.00976004,  0.00107857 /)

   a4(:) = 1.0_dp * (/ 8.5733287401, 18.0590169730, 8.6347608925,  0.2677737343 /)
   b4(:) = 1.0_dp * (/9.5733223454, 25.6329561486, 21.0996530827,  3.9584969228/)

   !Error here, should return an error!
   if (x<=0.0) then
      E1 = 0.0_dp
      return
   else if (x > 0 .and. x <= 1.0_dp) then
      E1 = -log(x) + a6(1) + x*(a6(2) + x*(a6(3) + x*(a6(4) + x*(a6(5) + x*a6(6)))))
   else if (x > 1.0_dp .and. x <= 80.0_dp) then
      E1  = a4(4)/x +  a4(3) + x*(a4(2) + x*(a4(1) + x))
      E1 = E1 / ( b4(4) + x*(b4(3) + x*(b4(2) + x*(b4(1) + x))) )
      E1 = E1 * exp(-x);
   else
      E1 = 0.0_dp
   end if

   return
 end function E1

 function E2(x)
   ! second exponential integral, using recurrence relation
   ! En+1 = 1/n * ( exp(-x) -xEn(x))
   real(kind=dp), intent(in) :: x
   real(kind=dp) :: E2

   if (x <= 0.0) then
      E2 = 0.0_dp
      return
   endif

   if (x > 0.0 .and. x <= 80.0) then
      E2 = 1.0_dp * (exp(-x) - x * E1(x))
   else
      E2 = 0.0_dp
   end if

   return
 end function E2


 pure real function integrate_trap_func(f,xmin,xmax) result(g)
   !-------------------------------------------------------------------
   ! helper routine to integrate a function using the trapezoidal rule
   !-------------------------------------------------------------------
   real(dp), intent(in) :: xmin,xmax
   procedure(func) :: f
   real(dp) :: fx,fprev,dx,x
   integer, parameter :: npts = 128
   integer :: i

   g = 0.
   dx = (xmax-xmin)/(npts)
   fprev = f(xmin)
   do i=2,npts
      x = xmin + i*dx
      fx = f(x)
      g = g + 0.5*dx*(fx + fprev)
      fprev = fx
   enddo

 end function integrate_trap_func

 pure real function integrate_trap_array(n,x,f) result(g)
   !-------------------------------------------------------------------
   ! helper routine to integrate a function using the trapezoidal rule
   !-------------------------------------------------------------------
   integer, intent(in) :: n
   real(dp), intent(in) :: x(n),f(n)
   integer :: i

   g = 0.
   do i=2,n
      g = g + 0.5*(x(i)-x(i-1))*(f(i) + f(i-1))
   enddo

end function integrate_trap_array

   ! function flatten_n1n2(n1, n2, M)
   ! !for each i in n1 write the n2 values of n1(i,:)
   ! !In the flattened array, there are:
   ! ! for each n1
   ! !    write each n2
   !    integer :: n1, n2, i, j
   !    real(kind=dp) :: flatten_n1n2(n1*n2), M(n1,n2)

   !    do i=1, n1
   !       do j=1, n2
   !          flatten_n1n2(n2*(i-1)+j) = M(i,j)
   !       enddo
   !    enddo

   !    return
   ! end function flatten_n1n2

   ! function reform_n1xn2(n1, n2, F)
   ! ! reverse process of flatten_12
   !    integer :: n1, n2, i, j
   !    real(kind=dp) :: F(n1*n2), reform_n1xn2(n1,n2)

   !    do i=1, n1
   !       do j=1, n2
   !          reform_n1xn2(i,j) = F(n2*(i-1)+j)
   !       enddo
   !    enddo

   !    return
   ! end function reform_n1xn2


 function basename(filename)

   character(len=*), intent(in) :: filename
   character(len=512) :: basename

   character(len=1),parameter :: sep ="/"
   integer :: pos

   pos = index(filename, sep, back=.true.)
   if (pos>0) then
      basename = filename(pos+1:)
   else
      basename = filename
   endif

   return

 end function basename

 function dirname(filename)

   character(len=*), intent(in) :: filename
   character(len=512) :: dirname

   character(len=1),parameter :: sep ="/"
   integer :: pos

   pos = index(filename, sep, back=.true.)
   if (pos>0) then
      dirname = filename(:pos)
   else
      dirname = "./"
   endif

   return

 end function dirname


 subroutine split_line(line, tokens, numTokens)
   character(len=*), intent(in) :: line
   character(len=20), intent(out) :: tokens(10)
   integer, intent(out) :: numTokens

   integer :: p1, p2, len_line

   len_line = len_trim(line)
   numTokens = 0
   p1 = 1

   do while (p1 <= len_line)
      ! Skip leading spaces
      do while (p1 <= len_line .and. line(p1:p1) == ' ')
         p1 = p1 + 1
      end do
      if (p1 > len_line) exit

      p2 = p1
      do while (p2 <= len_line .and. line(p2:p2) /= ' ')
         p2 = p2 + 1
      end do

      numTokens = numTokens + 1
      if (numTokens <= 10) then
         tokens(numTokens) = line(p1:p2-1)
      end if

      p1 = p2 + 1
   end do
 end subroutine split_line


end module utils
