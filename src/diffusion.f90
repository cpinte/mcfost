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
  ! diffusion coefficient D(T) of each cell. Picard iterations on D, each with the linear solve of
  ! solve_diffusion_2D. The cells around the domain keep their Monte Carlo temperature (Dirichlet).
  ! Domain: the cells of the 1+1D solver (dark zone + delta_cell_dark_zone). 2D grids only (n_az = 1).
  ! C. Pinte, 12/2026

  integer, parameter :: n_picard_max = 200
  real(kind=dp), parameter :: tol_T = 1.0e-6_dp
  ! floor of E = T^4: T >= 1e-10 K, as in diffusion_coeff. The deferred correction of the radial fluxes
  ! (diffusion_couplings) can make the right-hand side negative in extreme gradients, so E > 0 is not guaranteed
  real(kind=dp), parameter :: E_min = 1.0e-40_dp

  real(kind=dp), dimension(:,:), allocatable :: E, D
  integer, dimension(n_rad) :: jtop
  integer :: i1, i2, i, j, n_picard, n_sweep, n_tot, icell
  real(kind=dp) :: res_max, dT_max, T_new

  if (n_az > 1) call error("2D diffusion approximation: 2D grids only")

  write(*,*) "Computing 2D diffusion approx. in central parts of the disk"

  call diffusion_domain(i1, i2, jtop)

  allocate(E(n_rad,nz), D(n_rad,nz))
  do i=1,n_rad
     do j=1,nz
        E(i,j) = real(Tdust(cell_map(i,j,1)),kind=dp)**4
     enddo
  enddo

  n_tot = 0
  dT_max = huge(1.0_dp)
  picard : do n_picard=1, n_picard_max
     ! Diffusion coefficients at the current temperature (domain and its Dirichlet neighbours)
     do i=max(i1-1,1), min(i2+1,n_rad)
        do j=1,nz
           D(i,j) = diffusion_coeff(cell_map(i,j,1), max(E(i,j),E_min)**0.25_dp)
        enddo
     enddo

     call solve_diffusion_2D(E, D, i1, i2, jtop, res_max, n_sweep)
     n_tot = n_tot + n_sweep

     ! Change of temperature over this Picard iteration
     dT_max = 0.0_dp
     do i=i1,i2
        do j=1,jtop(i)
           icell = cell_map(i,j,1)
           T_new = max(E(i,j),E_min)**0.25_dp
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

subroutine diffusion_domain(i1, i2, jtop)
  ! Cells of the diffusion approximation: radial indices i1 to i2, rows 1 to jtop(i) in each column
  ! (dark zone + delta_cell_dark_zone cells, below the top row of the grid)

  integer, intent(out) :: i1, i2
  integer, dimension(n_rad), intent(out) :: jtop
  integer :: i

  i1 = max(ri_in_dark_zone(1) - delta_cell_dark_zone, 3)
  i2 = min(ri_out_dark_zone(1) + delta_cell_dark_zone, n_rad-2)
  jtop = 0
  do i=i1,i2
     jtop(i) = min(zj_sup_dark_zone(i,1) + delta_cell_dark_zone, nz-1)
  enddo

  return

end subroutine diffusion_domain

!************************************************************

subroutine solve_diffusion_2D(E, D, i1, i2, jtop, res_max, n_sweep)
  ! Steady state of div(D grad E) = 0 in the cells (i,j), i1 <= i <= i2, 1 <= j <= jtop(i), for a given D.
  ! Finite volumes on the 2D cylindrical grid. A radial face couples a cell to every cell of the
  ! neighbouring column that overlaps it in z (the rows of a flared grid are at different heights),
  ! with the area 2 pi r_lim h_overlap; a vertical face couples it to the cells above and below, with
  ! the area pi (r_lim(i)^2 - r_lim(i-1)^2). Face conductances: distances centre-face divided by D, in
  ! series. Zero flux through the mid-plane; the other cells keep their value of E (Dirichlet).
  ! Block Gauss-Seidel over the columns, each column solved exactly (tridiagonal), alternating the sweep
  ! direction, stopped when the residual of the discrete equations, relative to the total conductance
  ! times E, is below tol_res.
  ! E: initial guess in the domain, boundary values outside; solution on output.

  real(kind=dp), dimension(n_rad,nz), intent(inout) :: E
  real(kind=dp), dimension(n_rad,nz), intent(in) :: D
  integer, intent(in) :: i1, i2
  integer, dimension(n_rad), intent(in) :: jtop
  real(kind=dp), intent(out) :: res_max
  integer, intent(out) :: n_sweep

  integer, parameter :: n_sweep_max = 200000
  real(kind=dp), parameter :: tol_res = 1.0e-9_dp

  real(kind=dp), dimension(nz) :: a, b, c, rhs, cp, dp_, x
  real(kind=dp) :: gm, gp, gr, grE, m
  integer :: i, j, isweep

  res_max = huge(1.0_dp)
  do n_sweep=1, n_sweep_max
     do isweep=0, i2-i1
        i = merge(i1+isweep, i2-isweep, mod(n_sweep,2)==1)
        if (jtop(i) < 1) cycle   ! not reached while delta_cell_dark_zone >= 1 (cylindrical_grid.f90)
        do j=1,jtop(i)
           call diffusion_couplings(E, D, i, j, gm, gp, gr, grE)
           a(j) = -gm ; b(j) = gm + gp + gr ; rhs(j) = grE
           if (j < jtop(i)) then
              c(j) = -gp
           else
              c(j) = 0.0_dp ; rhs(j) = rhs(j) + gp * E(i,j+1) ! Dirichlet
           endif
        enddo
        ! Thomas algorithm (a(1) = 0: zero flux through the mid-plane)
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

     ! Residual of the discrete equations
     if (mod(n_sweep,20) == 0) then
        res_max = 0.0_dp
        do i=i1,i2
           do j=1,jtop(i)
              call diffusion_couplings(E, D, i, j, gm, gp, gr, grE)
              res_max = max(res_max, abs(gm*E(i,max(j-1,1)) + gp*E(i,j+1) + grE - (gm+gp+gr)*E(i,j)) / &
                   ((gm+gp+gr)*E(i,j)))
           enddo
        enddo
        if (res_max < tol_res) return
     endif
  enddo
  n_sweep = n_sweep_max
  call warning("2D diffusion approximation: linear solve did not converge")

  return

end subroutine solve_diffusion_2D

!************************************************************

subroutine diffusion_couplings(E, D, i, j, gm, gp, gr, grE)
  ! Face conductances of cell (i,j) of a 2D cylindrical grid: to the cells below (gm, 0 for j = 1:
  ! zero flux through the mid-plane) and above (gp) in the same column, and the sum over the cells of
  ! the columns i-1 and i+1 that overlap it in z (gr), with the sum of conductance x E of these cells
  ! (grE). In a flared grid, the two cells of a radial face have their centres at different heights:
  ! E of each cell is extrapolated to the middle of the overlap with its vertical gradient (deferred
  ! correction, included in grE), so that the radial flux does not pick up the vertical gradient.

  real(kind=dp), dimension(n_rad,nz), intent(in) :: E, D
  integer, intent(in) :: i, j
  real(kind=dp), intent(out) :: gm, gp, gr, grE

  real(kind=dp) :: area_z, h, zl, zu, rf, ov, g, zm, dEdz_ij
  integer :: ip, jp

  area_z = pi * (r_lim(i)**2 - r_lim(i-1)**2)
  h = cell_height(i,1)
  gm = 0.0_dp
  if (j > 1) gm = area_z / (0.5_dp*h/D(i,j) + 0.5_dp*h/D(i,j-1))
  gp = area_z / (0.5_dp*h/D(i,j) + 0.5_dp*h/D(i,j+1))

  dEdz_ij = dE_dz(E, i, j)
  gr = 0.0_dp ; grE = 0.0_dp
  zl = z_lim(i,j) ; zu = z_lim(i,j+1)
  do ip=i-1,i+1,2
     rf = r_lim(min(i,ip))
     do jp=max(int(zl/cell_height(ip,1))+1, 1), min(int(zu/cell_height(ip,1))+1, nz)
        ov = min(zu, z_lim(ip,jp+1)) - max(zl, z_lim(ip,jp))
        if (ov <= 0.0_dp) cycle
        zm = max(zl, z_lim(ip,jp)) + 0.5_dp*ov
        g = 2.0_dp*pi*rf*ov / (abs(rf - r_grid(cell_map(i,j,1)))/D(i,j) + abs(r_grid(cell_map(ip,jp,1)) - rf)/D(ip,jp))
        gr = gr + g
        grE = grE + g * (E(ip,jp) + dE_dz(E, ip, jp) * (zm - z_grid(cell_map(ip,jp,1))) &
             - dEdz_ij * (zm - z_grid(cell_map(i,j,1))))
     enddo
  enddo

  return

end subroutine diffusion_couplings

!************************************************************

real(kind=dp) function dE_dz(E, i, j)
  ! Vertical gradient of E in cell (i,j): centred difference, mirror at the mid-plane, one-sided at the top

  real(kind=dp), dimension(n_rad,nz), intent(in) :: E
  integer, intent(in) :: i, j

  if (j == 1) then
     dE_dz = (E(i,2) - E(i,1)) / (z_grid(cell_map(i,2,1)) + z_grid(cell_map(i,1,1)))
  else if (j == nz) then
     dE_dz = (E(i,nz) - E(i,nz-1)) / (z_grid(cell_map(i,nz,1)) - z_grid(cell_map(i,nz-1,1)))
  else
     dE_dz = (E(i,j+1) - E(i,j-1)) / (z_grid(cell_map(i,j+1,1)) - z_grid(cell_map(i,j-1,1)))
  endif

  return

end function dE_dz

!************************************************************

function diffusion_coeff(icell, Temp)
  ! Rosseland diffusion coefficient of a cell, D = 1 / (3 chi_R), with
  ! 1/chi_R = sum(dB/dT / kappa dlambda) / sum(dB/dT dlambda) on the wavelength grid
  ! (the ratio of the two sums is exact for a grey opacity). Units of 1/kappa.

  integer, intent(in) :: icell
  real(kind=dp), intent(in) :: Temp
  real(kind=dp) :: diffusion_coeff

  real(kind=dp) :: wl, x, coeff_exp, dB_dT, sum_k, sum_B
  integer :: lambda, p_icell

  p_icell = icell1
  if (lvariable_dust) p_icell = icell

  sum_k = 0.0_dp ; sum_B = 0.0_dp
  do lambda=1, n_lambda
     wl = tab_lambda(lambda)*1.e-6_dp
     x = thermal_const/(max(Temp, 1.0e-10_dp)*wl) ! T <= 0: x > 200 everywhere, low-temperature limit below
     if (x < 200.0_dp) then
        coeff_exp = exp(x)
        dB_dT = x*coeff_exp/((wl**5)*(coeff_exp-1.0_dp)**2) * tab_delta_lambda(lambda) ! up to a constant
        sum_B = sum_B + dB_dT
        sum_k = sum_k + dB_dT/(kappa(p_icell,lambda)*kappa_factor(icell))
     endif
  enddo
  if (sum_B > 0.0_dp) then
     diffusion_coeff = sum_k/(3.0_dp*sum_B)
  else ! T too low for the wavelength grid (x > 200 everywhere): opacity at the longest wavelength
     diffusion_coeff = 1.0_dp/(3.0_dp*kappa(p_icell,n_lambda)*kappa_factor(icell))
  endif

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

  integer :: i, j, i1, i2
  integer, dimension(n_rad) :: jtop
  real :: T_b

  write(*,*) "Computing 1+1D diffusion approx. in central parts of the disk"

  call diffusion_domain(i1, i2, jtop)
  do i=i1,i2
     T_b = Tdust(cell_map(i,jtop(i)+1,1))
     do j=1,jtop(i)
        Tdust(cell_map(i,j,1)) = T_b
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
           do j=1,zj_sup_dark_zone(i,k)
              icell = cell_map(i,j,k)
              Tdust_1grain(:,icell) = Tdust(icell)
           enddo !j
        enddo !j
     enddo !k
  endif

  if (lnRE) then
      do k=1,n_az
        do i=ri_in_dark_zone(k), ri_out_dark_zone(k)
           do j=1,zj_sup_dark_zone(i,k)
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
