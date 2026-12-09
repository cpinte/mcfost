program test_diffusion
  ! Unit test: diffusion approximation in the dark zone (diffusion.f90) on a flared 2D cylindrical grid
  !  - 1+1D solver: each column of the domain at the temperature of the cell above it
  !  - 2D linear solve (solve_diffusion_2D) against analytic solutions of div(D grad E) = 0 with a
  !    zero-flux mid-plane: E = E0 + c (z^2 - r^2/2) and E = a + b ln r (uniform D), and a radial
  !    profile across a jump of D by a factor 100 (flux continuity); convergence with the grid, which
  !    needs the vertical-offset correction of the radial fluxes in a flared grid
  !  - Rosseland diffusion coefficient (diffusion_coeff): 1/(3 kappa) for a grey opacity, decreasing
  !    with T for kappa decreasing with wavelength
  !  - full 2D solver (Temp_approx_diffusion): isothermal boundary, and the analytic solution with a
  !    grey opacity
  ! Built by "make unit_tests" in src/ and run by test_suite/test_unit.py.
  ! Exits with status 1 on failure.

  use mcfost_env, only : dp
  use parameters
  use wavelengths, only : n_lambda, tab_lambda, tab_delta_lambda
  use dust_prop, only : kappa, kappa_factor
  use temperature, only : Tdust
  use cylindrical_grid, only : build_cylindrical_cell_mapping, define_cylindrical_grid, cell_map, cell_map_i, &
       cell_map_j, cell_map_k, lexit_cell, r_lim, r_lim_2, r_lim_3, cell_height, r_grid, z_grid, phi_grid, &
       region_map, z_lim, w_lim, theta_lim, tan_theta_lim, cos_theta_lim, tan_phi_lim, cos_phi_lim, &
       sin_phi_lim, volume, zmax, ri_in_dark_zone, ri_out_dark_zone, zj_sup_dark_zone, zj_inf_dark_zone
  use diffusion, only : diffusion_coeff, diffusion_domain, solve_diffusion_2D, Temp_approx_diffusion_vertical, &
       Temp_approx_diffusion

  implicit none

  integer :: n_fail, n_test
  real(dp) :: err1, err2

  n_fail = 0 ; n_test = 0

  call test_vertical()

  ! 2D linear solve, uniform D: E = E0 + c (z^2 - r^2/2), and second-order convergence
  err1 = quadratic_error(1)
  err2 = quadratic_error(2)
  call check("2D solve, E = E0 + c (z^2 - r^2/2), uniform D", err1 < 3.0e-4_dp, err1)
  call check("2D solve, error / 4 when the grid is refined by 2 (ratio < 0.35)", err2 < 0.35_dp*err1, err2/err1)

  err1 = log_error(1, 1.0_dp)
  call check("2D solve, E = a + b ln r, uniform D", err1 < 2.0e-3_dp, err1)
  err1 = log_error(1, 100.0_dp)
  call check("2D solve, radial profile across a jump of D by 100", err1 < 5.0e-3_dp, err1)

  call test_rosseland()
  call test_full_solver()

  write(*,*) n_test - n_fail, "/", n_test, "tests passed"
  if (n_fail > 0) stop 1

contains

  subroutine check(name, ok, val)
    character(len=*), intent(in) :: name
    logical, intent(in) :: ok
    real(dp), intent(in), optional :: val
    n_test = n_test + 1
    if (ok) then
       if (present(val)) then
          write(*,'(a,a,a,es10.3)') "PASS ", name, " : ", val
       else
          write(*,'(a,a)') "PASS ", name
       endif
    else
       n_fail = n_fail + 1
       if (present(val)) then
          write(*,'(a,a,a,es10.3)') "FAIL ", name, " : ", val
       else
          write(*,'(a,a)') "FAIL ", name
       endif
    endif
  end subroutine check

  !--------------------------------------------------------------------------------------------------

  subroutine init_grid(refine)
    ! Flared 2D cylindrical grid, 40 x 30 cells (x refine), 1 to 20 au; dark zone: radial indices
    ! 10-30 and rows 1-12 (x refine), i.e. a domain of radial indices 7-33 and rows 1-15 at refine = 1
    integer, intent(in) :: refine

    call free_grid()
    lcylindrical = .true. ; lspherical = .false. ; lVoronoi = .false. ; l3D = .false.
    llinear_rgrid = .false. ; lregular_theta = .false. ; lidefix = .false. ; lsphere_model = .false.
    lmodel_1d = .false. ; lfargo3d = .false. ; lSeb_Charnoz = .false.
    n_rad = 40*refine ; n_rad_in = 1 ; nz = 30*refine ; n_az = 1
    j_start = 1 ; n_cells = n_rad * nz

    n_zones = 1 ; n_regions = 1
    allocate(disk_zone(1), regions(1))
    allocate(regions(1)%zones(1))
    regions(1)%n_zones = 1 ; regions(1)%zones(1) = 1
    Rmin = 1.0_dp ; Rmax = 20.0_dp
    regions(1)%Rmin = Rmin ; regions(1)%Rmax = Rmax
    disk_zone(1)%region = 1
    disk_zone(1)%Rin = Rmin ; disk_zone(1)%Rmin = Rmin
    disk_zone(1)%Rout = Rmax ; disk_zone(1)%Rmax = Rmax
    disk_zone(1)%Rref = 5.0_dp ; disk_zone(1)%sclht = 0.8_dp ; disk_zone(1)%exp_beta = 1.15_dp
    disk_zone(1)%surf = -1.0_dp
    cutoff = 3.0

    call build_cylindrical_cell_mapping()
    call define_cylindrical_grid()

    allocate(ri_in_dark_zone(1), ri_out_dark_zone(1), zj_sup_dark_zone(n_rad,1), zj_inf_dark_zone(n_rad,1))
    ri_in_dark_zone(1) = 10*refine ; ri_out_dark_zone(1) = 30*refine
    zj_sup_dark_zone(:,1) = 12*refine
    zj_inf_dark_zone = 0
  end subroutine init_grid

  subroutine free_grid()
    if (allocated(cell_map)) deallocate(cell_map)
    if (allocated(cell_map_i)) deallocate(cell_map_i)
    if (allocated(cell_map_j)) deallocate(cell_map_j)
    if (allocated(cell_map_k)) deallocate(cell_map_k)
    if (allocated(lexit_cell)) deallocate(lexit_cell)
    if (allocated(r_lim)) deallocate(r_lim)
    if (allocated(r_lim_2)) deallocate(r_lim_2)
    if (allocated(r_lim_3)) deallocate(r_lim_3)
    if (allocated(cell_height)) deallocate(cell_height)
    if (allocated(r_grid)) deallocate(r_grid)
    if (allocated(z_grid)) deallocate(z_grid)
    if (allocated(phi_grid)) deallocate(phi_grid)
    if (allocated(region_map)) deallocate(region_map)
    if (allocated(z_lim)) deallocate(z_lim)
    if (allocated(w_lim)) deallocate(w_lim)
    if (allocated(theta_lim)) deallocate(theta_lim)
    if (allocated(tan_theta_lim)) deallocate(tan_theta_lim)
    if (allocated(cos_theta_lim)) deallocate(cos_theta_lim)
    if (allocated(tan_phi_lim)) deallocate(tan_phi_lim)
    if (allocated(cos_phi_lim)) deallocate(cos_phi_lim)
    if (allocated(sin_phi_lim)) deallocate(sin_phi_lim)
    if (allocated(volume)) deallocate(volume)
    if (allocated(zmax)) deallocate(zmax)
    if (allocated(disk_zone)) deallocate(disk_zone)
    if (allocated(regions)) deallocate(regions)
    if (allocated(ri_in_dark_zone)) deallocate(ri_in_dark_zone, ri_out_dark_zone, zj_sup_dark_zone, zj_inf_dark_zone)
    if (allocated(Tdust)) deallocate(Tdust)
  end subroutine free_grid

  !--------------------------------------------------------------------------------------------------

  subroutine test_vertical()
    ! 1+1D: each column of the domain at the temperature of the cell above it, other cells unchanged
    integer :: i, j, i1, i2, icell
    integer, dimension(:), allocatable :: jtop
    real, dimension(:), allocatable :: T0
    logical :: ok_dom, ok_out

    call init_grid(1)
    allocate(Tdust(n_cells), jtop(n_rad))
    do icell=1,n_cells
       Tdust(icell) = 50.0 + mod(37*icell, 101)
    enddo
    T0 = Tdust
    call diffusion_domain(i1, i2, jtop)
    call check("domain: radial indices 7-33, rows 1-15", (i1 == 7) .and. (i2 == 33) .and. all(jtop(i1:i2) == 15))
    call Temp_approx_diffusion_vertical()
    ok_dom = .true. ; ok_out = .true.
    do i=1,n_rad
       do j=1,nz
          icell = cell_map(i,j,1)
          if ((i >= i1) .and. (i <= i2) .and. (j <= jtop(i))) then
             if (Tdust(icell) /= T0(cell_map(i,jtop(i)+1,1))) ok_dom = .false.
          else
             if (Tdust(icell) /= T0(icell)) ok_out = .false.
          endif
       enddo
    enddo
    call check("1+1D: columns at the temperature of the cell above the domain", ok_dom)
    call check("1+1D: cells outside the domain unchanged", ok_out)
    deallocate(jtop, T0)
  end subroutine test_vertical

  !--------------------------------------------------------------------------------------------------

  real(dp) function quadratic_error(refine)
    ! uniform D, E = E0 + c (z^2 - r^2/2): max error in the domain relative to the range of E
    integer, intent(in) :: refine
    real(dp), parameter :: E0 = 100.0_dp, c = 0.2_dp
    real(dp), dimension(:,:), allocatable :: E, Ea, D

    call init_grid(refine)
    allocate(E(n_rad,nz), Ea(n_rad,nz), D(n_rad,nz))
    call fill(Ea, "quadratic", 1.0_dp, D)
    quadratic_error = solve_and_compare(E, Ea, D)
    deallocate(E, Ea, D)
  end function quadratic_error

  real(dp) function log_error(refine, D_ratio)
    ! E = a + b ln r with D = 1 inside r_s = r_lim(20) and D_ratio outside (flux continuity at r_s)
    integer, intent(in) :: refine
    real(dp), intent(in) :: D_ratio
    real(dp), dimension(:,:), allocatable :: E, Ea, D

    call init_grid(refine)
    allocate(E(n_rad,nz), Ea(n_rad,nz), D(n_rad,nz))
    call fill(Ea, "log", D_ratio, D)
    log_error = solve_and_compare(E, Ea, D)
    deallocate(E, Ea, D)
  end function log_error

  subroutine fill(Ea, kind, D_ratio, D)
    ! analytic solution at the cell centres, and D
    real(dp), dimension(n_rad,nz), intent(out) :: Ea, D
    character(len=*), intent(in) :: kind
    real(dp), intent(in) :: D_ratio
    real(dp) :: r, z, rs, b1, b2
    integer :: i, j

    rs = r_lim(20*n_rad/40)
    b1 = -10.0_dp ; b2 = b1 / D_ratio ! D b continuous
    do i=1,n_rad
       do j=1,nz
          r = r_grid(cell_map(i,j,1)) ; z = z_grid(cell_map(i,j,1))
          if (kind == "quadratic") then
             Ea(i,j) = 100.0_dp + 0.2_dp * (z**2 - 0.5_dp*r**2)
             D(i,j) = 1.0_dp
          else
             if (r < rs) then
                Ea(i,j) = 100.0_dp + b1*log(r)
                D(i,j) = 1.0_dp
             else
                Ea(i,j) = 100.0_dp + b1*log(rs) + b2*log(r/rs)
                D(i,j) = D_ratio
             endif
          endif
       enddo
    enddo
  end subroutine fill

  real(dp) function solve_and_compare(E, Ea, D)
    real(dp), dimension(n_rad,nz), intent(inout) :: E
    real(dp), dimension(n_rad,nz), intent(in) :: Ea, D
    integer :: i1, i2, i, n_sweep
    integer, dimension(n_rad) :: jtop
    real(dp) :: res, e_max, e_min, e_lo, e_hi

    call diffusion_domain(i1, i2, jtop)
    E = Ea
    e_lo = huge(1.0_dp) ; e_hi = -huge(1.0_dp)
    do i=i1,i2
       e_lo = min(e_lo, minval(Ea(i,1:jtop(i)))) ; e_hi = max(e_hi, maxval(Ea(i,1:jtop(i))))
    enddo
    do i=i1,i2
       E(i,1:jtop(i)) = 0.5_dp*(e_lo + e_hi) ! uniform initial guess
    enddo
    call solve_diffusion_2D(E, D, i1, i2, jtop, res, n_sweep)
    e_max = 0.0_dp
    do i=i1,i2
       e_max = max(e_max, maxval(abs(E(i,1:jtop(i)) - Ea(i,1:jtop(i)))))
    enddo
    e_min = e_hi - e_lo
    solve_and_compare = e_max / e_min
  end function solve_and_compare

  !--------------------------------------------------------------------------------------------------

  subroutine init_opacity(slope)
    ! 200 wavelengths, 0.05 um to 5 mm; kappa = 2.5 (lambda / 1 um)^-slope in every cell
    real(dp), intent(in) :: slope
    integer :: l
    real(dp) :: lmin, lmax, f

    if (allocated(tab_lambda)) deallocate(tab_lambda, tab_delta_lambda)
    if (allocated(kappa)) deallocate(kappa)
    if (allocated(kappa_factor)) deallocate(kappa_factor)
    n_lambda = 200
    allocate(tab_lambda(n_lambda), tab_delta_lambda(n_lambda), kappa(1,n_lambda), kappa_factor(n_cells))
    lmin = 0.05_dp ; lmax = 5000.0_dp
    f = (lmax/lmin)**(1.0_dp/n_lambda)
    do l=1,n_lambda
       tab_lambda(l) = lmin * f**(l-0.5_dp)
       tab_delta_lambda(l) = lmin * (f**l - f**(l-1))
       kappa(1,l) = 2.5_dp * tab_lambda(l)**(-slope)
    enddo
    kappa_factor = 1.0_dp
    lvariable_dust = .false.
  end subroutine init_opacity

  subroutine test_rosseland()
    real(dp) :: d10, d100, d1000, d3000

    call init_grid(1)
    call init_opacity(0.0_dp)
    d10 = diffusion_coeff(1, 10.0_dp) ; d100 = diffusion_coeff(1, 100.0_dp)
    d1000 = diffusion_coeff(1, 1000.0_dp) ; d3000 = diffusion_coeff(1, 3000.0_dp)
    call check("Rosseland D = 1/(3 kappa) for a grey opacity, 10-3000 K", &
         maxval(abs([d10, d100, d1000, d3000]*7.5_dp - 1.0_dp)) < 1.0e-12_dp, &
         maxval(abs([d10, d100, d1000, d3000]*7.5_dp - 1.0_dp)))
    ! T too low for the wavelength grid (x > 200 at all wavelengths): opacity at the longest wavelength
    d10 = diffusion_coeff(1, 1.0e-3_dp)
    call check("Rosseland D at T below the wavelength grid: finite, 1/(3 kappa)", abs(d10*7.5_dp - 1.0_dp) < 1.0e-12_dp, &
         d10*7.5_dp - 1.0_dp)
    d10 = diffusion_coeff(1, 0.0_dp)
    call check("Rosseland D at T = 0: finite, 1/(3 kappa)", abs(d10*7.5_dp - 1.0_dp) < 1.0e-12_dp, d10*7.5_dp - 1.0_dp)
    d10 = diffusion_coeff(1, -5.0_dp)
    call check("Rosseland D at T < 0: finite, 1/(3 kappa)", abs(d10*7.5_dp - 1.0_dp) < 1.0e-12_dp, d10*7.5_dp - 1.0_dp)
    call init_opacity(1.0_dp)
    d10 = diffusion_coeff(1, 10.0_dp) ; d100 = diffusion_coeff(1, 100.0_dp) ; d1000 = diffusion_coeff(1, 1000.0_dp)
    call check("Rosseland D decreases with T for kappa ~ 1/lambda", (d10 > d100) .and. (d100 > d1000))
    ! kappa ~ 1/lambda: 1/chi_R ~ <lambda>_R ~ 1/T, so D x T is close to constant
    call check("Rosseland D x T constant for kappa ~ 1/lambda (5 %)", abs(d10*10.0_dp/(d1000*1000.0_dp) - 1.0_dp) < 0.05_dp, &
         d10*10.0_dp/(d1000*1000.0_dp))
  end subroutine test_rosseland

  !--------------------------------------------------------------------------------------------------

  subroutine test_full_solver()
    ! Temp_approx_diffusion with a grey opacity (D independent of T): isothermal boundary, then the
    ! quadratic solution in E = T^4 (same error as the linear solve)
    integer :: i, j, i1, i2
    integer, dimension(:), allocatable :: jtop
    real(dp), dimension(:,:), allocatable :: Ea, D
    real(dp) :: err, e_lo, e_hi

    call init_grid(1)
    call init_opacity(0.0_dp)
    allocate(Tdust(n_cells), jtop(n_rad), Ea(n_rad,nz), D(n_rad,nz))
    call diffusion_domain(i1, i2, jtop)

    Tdust = 300.0
    do i=i1,i2
       do j=1,jtop(i)
          Tdust(cell_map(i,j,1)) = 30.0 + 2.0*j
       enddo
    enddo
    call Temp_approx_diffusion()
    err = 0.0_dp
    do i=i1,i2
       do j=1,jtop(i)
          err = max(err, abs(Tdust(cell_map(i,j,1))/300.0 - 1.0))
       enddo
    enddo
    call check("full 2D solver: isothermal boundary gives an isothermal domain", err < 1.0e-5_dp, err)

    call fill(Ea, "quadratic", 1.0_dp, D)
    do i=1,n_rad
       do j=1,nz
          Tdust(cell_map(i,j,1)) = real(Ea(i,j)**0.25_dp)
       enddo
    enddo
    call Temp_approx_diffusion()
    err = 0.0_dp ; e_lo = huge(1.0_dp) ; e_hi = -huge(1.0_dp)
    do i=i1,i2
       do j=1,jtop(i)
          err = max(err, abs(real(Tdust(cell_map(i,j,1)),dp)**4 - Ea(i,j)))
          e_lo = min(e_lo, Ea(i,j)) ; e_hi = max(e_hi, Ea(i,j))
       enddo
    enddo
    err = err / (e_hi - e_lo)
    call check("full 2D solver: E = E0 + c (z^2 - r^2/2) with a grey opacity", err < 3.0e-4_dp, err)
    deallocate(jtop, Ea, D)
  end subroutine test_full_solver

end program test_diffusion
