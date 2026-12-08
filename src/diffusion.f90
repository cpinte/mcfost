module diffusion

  use parameters
  use constants
  use dust_prop
  use messages
  use wavelengths
  use thermal_emission
  use temperature
  use cylindrical_grid

  implicit none
  save

  contains

subroutine compute_diffusion_approx()
  ! Temperature of the dark zone: 2D (r,z) diffusion approximation, started from the 1+1D
  ! (vertical) solution; 1+1D only with -diff_approx_1D

  call Temp_approx_diffusion_vertical()
  if (.not.ldiff_approx_1D) call Temp_approx_diffusion()

  return

end subroutine compute_diffusion_approx

!************************************************************

subroutine Temp_approx_diffusion()
  ! Temperature of the dark zone from the 2D (r,z) diffusion approximation, started from the current
  ! Tdust (the 1+1D solution): steady state of div(D grad E) = 0, with E = T^4 and the Rosseland
  ! diffusion coefficient D(T) of each cell (Picard iterations on D).
  ! Finite volumes on the cylindrical grid. A radial face couples a cell to every cell of the
  ! neighbouring column that overlaps it in z (the rows of a flared grid are at different heights),
  ! with the area 2 pi r_lim h_overlap; a vertical face couples it to the cells above and below.
  ! Face conductances: distances centre-face divided by D, in series. Zero flux through the mid-plane;
  ! the cells around the domain keep their Monte Carlo temperature (Dirichlet). Domain: the cells of
  ! the 1+1D solver (dark zone + delta_cell_dark_zone). 2D grids only (n_az = 1).
  ! Linear solve for a given D: block Gauss-Seidel over the columns, each column solved exactly
  ! (tridiagonal), alternating the sweep direction, stopped on the residual of the discrete equations.
  ! C. Pinte, 12/2026

  integer, parameter :: n_picard_max = 200, n_sweep_max = 200000
  real(kind=dp), parameter :: tol_res = 1.0e-9_dp, tol_T = 1.0e-6_dp

  real(kind=dp), dimension(:,:), allocatable :: E, D
  real(kind=dp), dimension(nz) :: a, b, c, rhs, cp, dp_, x
  integer, dimension(n_rad) :: jtop
  integer :: i1, i2, i, j, k, ip, jp, jp1, jp2, n_picard, n_sweep, isweep, idir, icell, n_tot
  real(kind=dp) :: zl, zu, h, ov, g, area_z, rf, res, res_max, num, den, dT_max, T_new, m

  if (n_az > 1) call error("2D diffusion approximation: 2D grids only")

  write(*,*) "Computing 2D diffusion approx. in central parts of the disk"

  k = 1
  i1 = max(ri_in_dark_zone(k) - delta_cell_dark_zone, 3)
  i2 = min(ri_out_dark_zone(k) + delta_cell_dark_zone, n_rad-2)
  jtop = 0
  do i=i1,i2
     jtop(i) = min(zj_sup_dark_zone(i,1) + delta_cell_dark_zone, nz-1)
  enddo

  allocate(E(n_rad,nz), D(n_rad,nz))
  do i=1,n_rad
     do j=1,nz
        E(i,j) = real(Tdust(cell_map(i,j,1)),kind=dp)**4
     enddo
  enddo

  n_tot = 0
  picard : do n_picard=1, n_picard_max
     ! Diffusion coefficients at the current temperature (domain and its Dirichlet neighbours)
     do i=max(i1-1,1), min(i2+1,n_rad)
        do j=1,nz
           D(i,j) = diffusion_coeff(cell_map(i,j,1), E(i,j)**0.25_dp)
        enddo
     enddo

     ! Temperatures before the linear solve
     do i=i1,i2
        do j=1,jtop(i)
           Tdust(cell_map(i,j,1)) = real(E(i,j)**0.25_dp)
        enddo
     enddo

     sweeps : do n_sweep=1, n_sweep_max
        idir = merge(1,-1,mod(n_sweep,2)==1)
        do isweep=0, i2-i1
           i = merge(i1+isweep, i2-isweep, idir==1)
           area_z = pi * (r_lim(i)**2 - r_lim(i-1)**2)
           h = cell_height(i,1)
           do j=1,jtop(i)
              a(j) = 0.0_dp ; c(j) = 0.0_dp ; b(j) = 0.0_dp ; rhs(j) = 0.0_dp
              ! vertical faces
              if (j > 1) then
                 g = area_z / (0.5_dp*h/D(i,j) + 0.5_dp*h/D(i,j-1))
                 a(j) = -g ; b(j) = b(j) + g
              endif
              if (j < nz) then
                 g = area_z / (0.5_dp*h/D(i,j) + 0.5_dp*h/D(i,j+1))
                 b(j) = b(j) + g
                 if (j < jtop(i)) then
                    c(j) = -g
                 else
                    rhs(j) = rhs(j) + g * E(i,j+1) ! Dirichlet
                 endif
              endif
              ! radial faces: overlapping cells of the columns i-1 and i+1 (lagged values)
              zl = z_lim(i,j) ; zu = z_lim(i,j+1)
              do ip=i-1,i+1,2
                 rf = r_lim(min(i,ip))
                 jp1 = max(int(zl/cell_height(ip,1))+1, 1)
                 jp2 = min(int(zu/cell_height(ip,1))+1, nz)
                 do jp=jp1,jp2
                    ov = min(zu, z_lim(ip,jp+1)) - max(zl, z_lim(ip,jp))
                    if (ov <= 0.0_dp) cycle
                    g = 2.0_dp*pi*rf*ov / (abs(rf - r_grid(cell_map(i,j,1)))/D(i,j) + &
                         abs(r_grid(cell_map(ip,jp,1)) - rf)/D(ip,jp))
                    b(j) = b(j) + g
                    rhs(j) = rhs(j) + g * E(ip,jp)
                 enddo
              enddo
           enddo
           ! Thomas algorithm
           cp(1) = c(1)/b(1) ; dp_(1) = rhs(1)/b(1)
           do j=2,jtop(i)
              m = b(j) - a(j)*cp(j-1)
              cp(j) = c(j)/m
              dp_(j) = (rhs(j) - a(j)*dp_(j-1))/m
           enddo
           x(jtop(i)) = dp_(jtop(i))
           do j=jtop(i)-1,1,-1
              x(j) = dp_(j) - cp(j)*x(j+1)
           enddo
           E(i,1:jtop(i)) = x(1:jtop(i))
        enddo

        ! Residual of the discrete equations, relative to the total conductance x E
        if (mod(n_sweep,20) == 0) then
           res_max = 0.0_dp
           do i=i1,i2
              area_z = pi * (r_lim(i)**2 - r_lim(i-1)**2)
              h = cell_height(i,1)
              do j=1,jtop(i)
                 num = 0.0_dp ; den = 0.0_dp
                 if (j > 1) then
                    g = area_z / (0.5_dp*h/D(i,j) + 0.5_dp*h/D(i,j-1))
                    num = num + g*(E(i,j-1)-E(i,j)) ; den = den + g
                 endif
                 if (j < nz) then
                    g = area_z / (0.5_dp*h/D(i,j) + 0.5_dp*h/D(i,j+1))
                    num = num + g*(E(i,j+1)-E(i,j)) ; den = den + g
                 endif
                 zl = z_lim(i,j) ; zu = z_lim(i,j+1)
                 do ip=i-1,i+1,2
                    rf = r_lim(min(i,ip))
                    jp1 = max(int(zl/cell_height(ip,1))+1, 1)
                    jp2 = min(int(zu/cell_height(ip,1))+1, nz)
                    do jp=jp1,jp2
                       ov = min(zu, z_lim(ip,jp+1)) - max(zl, z_lim(ip,jp))
                       if (ov <= 0.0_dp) cycle
                       g = 2.0_dp*pi*rf*ov / (abs(rf - r_grid(cell_map(i,j,1)))/D(i,j) + &
                            abs(r_grid(cell_map(ip,jp,1)) - rf)/D(ip,jp))
                       num = num + g*(E(ip,jp)-E(i,j)) ; den = den + g
                    enddo
                 enddo
                 res_max = max(res_max, abs(num)/(den*E(i,j)))
              enddo
           enddo
           if (res_max < tol_res) exit sweeps
        endif
     enddo sweeps
     n_tot = n_tot + n_sweep

     ! Change of temperature over this Picard iteration
     dT_max = 0.0_dp
     do i=i1,i2
        do j=1,jtop(i)
           icell = cell_map(i,j,1)
           T_new = E(i,j)**0.25_dp
           dT_max = max(dT_max, abs(T_new/Tdust(icell) - 1.0_dp))
           Tdust(icell) = real(T_new)
        enddo
     enddo
     write(*,*) "Picard iteration", n_picard, ":", n_sweep, "sweeps, residual", real(res_max), &
          ", max dT/T", real(dT_max)
     if (dT_max < tol_T) exit picard
  enddo picard

  if (dT_max >= tol_T) call warning("2D diffusion approximation: Picard iterations did not converge")
  write(*,*) "Temperature computed with 2D diffusion approximation:", n_tot, "sweeps"

  deallocate(E, D)

  return

end subroutine Temp_approx_diffusion

!************************************************************

function diffusion_coeff(icell, Temp)
  ! Rosseland diffusion coefficient of a cell, D = c / (3 chi_R), up to a constant factor

  integer, intent(in) :: icell
  real(kind=dp), intent(in) :: Temp
  real(kind=dp) :: diffusion_coeff

  real(kind=dp) :: wl, delta_wl, cst, cst_wl, coeff_exp, dB_dT, total_sum
  integer :: lambda, p_icell

  p_icell = icell1
  if (lvariable_dust) p_icell = icell

  cst = thermal_const/Temp
  total_sum = 0.0_dp
  do lambda=1, n_lambda
     wl = tab_lambda(lambda)*1.e-6
     delta_wl = tab_delta_lambda(lambda)*1.e-6
     cst_wl = cst/wl
     if (cst_wl < 200.0) then
        coeff_exp = exp(cst_wl)
        dB_dT = cst_wl*coeff_exp/((wl**5)*(coeff_exp-1.0)**2)
     else
        dB_dT = 0.0_dp
     endif
     total_sum = total_sum + dB_dT/(kappa(p_icell,lambda)*kappa_factor(icell)) * delta_wl
  enddo
  diffusion_coeff = pi/(12.*sigma) * total_sum/Temp**3

  return

end function diffusion_coeff

!************************************************************

subroutine Temp_approx_diffusion_vertical()
  ! Temperature of the dark zone from the 1+1D vertical diffusion approximation.
  ! In each column, the steady state of d/dz(D dE/dz) = 0 with zero flux through the mid-plane
  ! and no sources is D dE/dz = 0: the column is isothermal at the temperature of the first cell
  ! above the domain (Monte Carlo temperature). It is set directly, for any D(T).
  ! Domain: dark zone + delta_cell_dark_zone cells, as in the 2D solver.
  ! C. Pinte

  integer :: i, j, k, jtop
  real :: T_b

  write(*,*) "Computing 1+1D diffusion approx. in central parts of the disk"

  k=1
  do i=max(ri_in_dark_zone(k) - delta_cell_dark_zone,3) , min(ri_out_dark_zone(k) + delta_cell_dark_zone,n_rad-2)
     jtop = min(zj_sup_dark_zone(i,k) + delta_cell_dark_zone, nz-1)
     T_b = Tdust(cell_map(i,jtop+1,k))
     do j=1,jtop
        Tdust(cell_map(i,j,k)) = T_b
     enddo
  enddo

  write(*,*) "Done"

  return

end subroutine Temp_approx_diffusion_vertical

!***********************************************************

subroutine diffusion_approx_nLTE_nRE()

  integer :: i,j,k, icell

  if (lRE_nLTE) then
     do k=1,n_az
        do i=ri_in_dark_zone(k), ri_out_dark_zone(k)
           do j=1,zj_sup_dark_zone(i,1)
              icell = cell_map(i,j,k)
              Tdust_1grain(:,icell) = Tdust(icell)
           enddo !j
        enddo !j
     enddo !k
  endif

  if (lnRE) then
      do k=1,n_az
        do i=ri_in_dark_zone(k), ri_out_dark_zone(k)
           do j=1,zj_sup_dark_zone(i,1)
              icell = cell_map(i,j,k)
              Tdust_1grain_nRE(:,icell) = Tdust(icell)
              l_RE(:,icell) = .true.
           enddo !j
        enddo !j
     enddo !k
  endif

  return

end subroutine diffusion_approx_nLTE_nRE

!************************************************************

subroutine compute_Planck_opacities(icell, Planck_opacity,rec_Planck_opacity)
  ! Compute current Planck reciprocal mean opacity for all cells
  ! (note : diffusion coefficient needs to be defined with Rosseland opacity
  ! in B&W mode)
  ! Diffusion coefficient is D = 1/(rho * opacity)
  ! This opacity/diffusion coefficient includes scattering
  ! See Min et al 2009 and Robitaille et al 2010
  use parameters
  use constants
  use wavelengths, only : n_lambda, tab_lambda, tab_delta_lambda
  use Temperature, only : Tdust
  use dust_prop, only : kappa

  integer,  intent(in)  :: icell
  real(dp), intent(out) :: Planck_opacity,rec_Planck_opacity ! cm2/g (ie per gram of gas)

  integer :: lambda
  real(dp) :: total_sum, somme2, cst, cst_wl, B, coeff_exp, wl, delta_wl, norm, T !dB_dT

  integer, pointer :: p_icell
  integer, target :: icell0

  icell0 = icell

  T = Tdust(icell) ! WARNING : this is 0 until Temp_finale
  T = 20
!  if ((T > 1) .and. (Voronoi(icell)%original_id > 0)) then
  if (T > 1) then
     if (lvariable_dust) then
        p_icell => icell0
     else
        p_icell => icell1
     endif

     total_sum  = 0.0_dp
     somme2 = 0.0_dp
     norm = 0.0_dp
     cst    = thermal_const/T
     do lambda = 1,n_lambda
        ! wavelength in metres
        wl       = tab_lambda(lambda)*1.e-6
        delta_wl = tab_delta_lambda(lambda)*1.e-6
        cst_wl   = cst/wl
        if (cst_wl < 200.0) then
           coeff_exp = exp(cst_wl)
           B = 1.0_dp/((wl**5)*(coeff_exp-1.0))*delta_wl
           !dB_dT = cst_wl*coeff_exp/((wl**5)*(coeff_exp-1.0)**2)
        else
           B = 0.0_dp
           !dB_dT = 0.0_dp
        endif
        total_sum  = total_sum  + B/kappa(p_icell,lambda)
        somme2  = somme2  + B * kappa(p_icell,lambda)
        norm = norm + B*delta_wl
     enddo
     rec_Planck_opacity = norm/total_sum * kappa_factor(icell)
     Planck_opacity = somme2/norm * kappa_factor(icell)
  else
     rec_Planck_opacity = 1e-30
     Planck_opacity = 1e-30
  endif

end subroutine compute_Planck_opacities

!************************************************************

end module diffusion
