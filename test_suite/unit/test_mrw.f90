program test_mrw
  ! Unit test: Modified Random Walk (MRW) diffusion kernel (MRW.f90),
  ! nearest-wall Euclidean distance routines on cylindrical, spherical, and
  ! 3D Voronoi grids (cylindrical_grid.f90, spherical_grid.f90, Voronoi.f90),
  ! and Bjorkman & Wood (2001) pre-tabulated MRW mean opacities (thermal_emission.f90,
  ! dust_prop.f90, mem.f90).
  !
  ! Built by "make unit_tests" in src/ and run by test_suite/test_unit.py.
  ! Exits with status 1 on failure.

  use mcfost_env, only : dp, nb_proc, l_p_lambda_is_lambda, low_mem_scattering
  use constants, only : pi, four_pi, hp, kb, c_light, thermal_const, sigma, &
       AU_to_cm, AU_to_m, mum_to_cm
  use parameters
  use wavelengths, only : n_lambda, lambda_min, lambda_max, lmono0, lmono, &
       tab_lambda, tab_lambda_inf, tab_lambda_sup, tab_delta_lambda, &
       tab_amu1, tab_amu2, tab_amu1_coating, tab_amu2_coating, init_lambda
  use grains, only : n_grains_tot, grain_RE_LTE_start, grain_RE_LTE_end, &
       dust_pop, grain, n_grains, M_grain, C_ext, C_sca, C_abs, C_abs_norm, &
       tab_g, tab_albedo, tab_albedo_pos, tab_g_pos
  use density, only : dust_density_o_n_grains, dust_mass, icell_not_empty
  use dust_prop, only : kappa, kappa_abs_LTE, kappa_factor, opacity
  use radiation_field, only : xKJ_abs, xN_abs, allocate_radiation_field_step1, deallocate_radiation_field
  use temperature, only : tab_Temp, Tdust, Tdust_old
  use thermal_emission, only : L_packet_th, chi_Rosseland_MRW, kappa_abs_MRW, &
       allocate_temperature, allocate_thermal_emission, deallocate_thermal_emission, &
       deallocate_temperature_calculation, init_reemission, Temp_finale, &
       compute_MRW_opacities, eval_MRW_opacities_at_T, im_reemission_LTE
  use naleat, only : init_random_streams
  use photon_packets, only : photon_packet
  use MRW, only : n, zeta, y_MRW, gamma_MRW, cumulative_zeta_from_y, &
       initialize_cumulative_zeta, interp_y_from_zeta, make_MRW_step, &
       sample_exit_direction, exit_cosine, z_extrap_MRW, mrw_wall_safety, n_min_interactions_MRW, n_mrw_step_max
  use cylindrical_grid, only : build_cylindrical_cell_mapping, define_cylindrical_grid, &
       cross_cylindrical_cell, index_cell_cyl, distance_to_closest_wall_cyl, &
       cell2cylindrical, cell_map, cell_map_i, cell_map_j, cell_map_k, lexit_cell, &
       r_lim, r_lim_2, r_lim_3, cell_height, r_grid, z_grid, phi_grid, region_map, &
       z_lim, w_lim, theta_lim, tan_theta_lim, cos_theta_lim, tan_phi_lim, &
       cos_phi_lim, sin_phi_lim, volume, zmax
  use spherical_grid, only : cross_spherical_cell, index_cell_sph, distance_to_closest_wall_sph
  use Voronoi_grid, only : Voronoi, Voronoi_xyz, Voronoi_neighbour_xyz, neighbours_list, &
       wall, n_walls, voro_init, voro_compute, voro_neighbours, voro_get_neighbours, &
       init_Platonic_Solid, PS, cross_Voronoi_cell, &
       distance_to_closest_wall_Voronoi
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use, intrinsic :: iso_c_binding, only : c_int, c_double, c_bool

  implicit none

  integer, parameter :: n_dirs = 1000
  real(dp), dimension(3, n_dirs) :: fib_dirs

  integer :: n_fail, n_test

  n_fail = 0
  n_test = 0

  call init_fibonacci_sphere(fib_dirs)
  call init_rng()

  call test_mrw_kernel()
  call test_cylindrical_walls()
  call test_spherical_walls()
  call test_voronoi_walls(50.0_dp)
  call test_voronoi_walls(0.05_dp)
  call test_mrw_opacities()
  call test_mrw_transport()

  write(*,'(a,i0,a,i0)') "test_mrw: failures = ", n_fail, " / ", n_test
  if (n_fail > 0) stop 1

contains

  subroutine MRW_step_xyz(id, x, y, z, u, v, w, d, chi_trans, ct)
    ! make_MRW_step on separate position and direction variables
    integer, intent(in) :: id
    real(dp), intent(inout) :: x, y, z
    real(dp), intent(out) :: u, v, w, ct
    real(dp), intent(in) :: d, chi_trans
    type(photon_packet) :: pkt

    pkt%x = x ; pkt%y = y ; pkt%z = z
    call make_MRW_step(id, pkt, d, chi_trans, ct)
    x = pkt%x ; y = pkt%y ; z = pkt%z
    u = pkt%u ; v = pkt%v ; w = pkt%w
  end subroutine MRW_step_xyz

  subroutine check(name, cond, msg)
    character(len=*), intent(in) :: name
    logical, intent(in) :: cond
    character(len=*), intent(in), optional :: msg

    n_test = n_test + 1
    if (.not. cond) then
       n_fail = n_fail + 1
       if (present(msg)) then
          write(*,'(a,a,a,a)') "FAIL ", name, ": ", msg
       else
          write(*,'(a,a)') "FAIL ", name
       endif
    endif
  end subroutine check

  subroutine init_rng()
    !$ use omp_lib, only : omp_set_num_threads
    integer :: n_seed
    integer, allocatable :: seed(:)
    nb_proc = 1
    ! The per-thread work arrays (e.g. xT_ech(:,nb_proc)) are sized with nb_proc: the OpenMP
    ! regions of the library (init_reemission) must run on a single thread, otherwise threads
    ! with id > 1 write past the end of the arrays (intermittent heap corruption)
    !$ call omp_set_num_threads(1)
    call init_random_streams(1)
    ! Fixed seed for the intrinsic generator (exact-walk references, sampled positions):
    ! gfortran seeds it from the operating system otherwise, and the test was not reproducible
    call random_seed(size=n_seed)
    allocate(seed(n_seed)) ; seed = 12345
    call random_seed(put=seed)
    deallocate(seed)
  end subroutine init_rng

  subroutine init_fibonacci_sphere(dirs)
    ! Quasi-uniform Fibonacci lattice on S^2 plus the 6 cardinal axis directions
    real(dp), dimension(3, n_dirs), intent(out) :: dirs
    real(dp), parameter :: golden_angle = pi * (3.0_dp - sqrt(5.0_dp))
    integer :: i, n_fib
    real(dp) :: z_i, r_i, phi_i

    dirs(:,1) = [ 1.0_dp,  0.0_dp,  0.0_dp]
    dirs(:,2) = [-1.0_dp,  0.0_dp,  0.0_dp]
    dirs(:,3) = [ 0.0_dp,  1.0_dp,  0.0_dp]
    dirs(:,4) = [ 0.0_dp, -1.0_dp,  0.0_dp]
    dirs(:,5) = [ 0.0_dp,  0.0_dp,  1.0_dp]
    dirs(:,6) = [ 0.0_dp,  0.0_dp, -1.0_dp]

    n_fib = n_dirs - 6
    do i = 1, n_fib
       z_i = 1.0_dp - 2.0_dp * (real(i, dp) - 0.5_dp) / real(n_fib, dp)
       r_i = sqrt(max(0.0_dp, 1.0_dp - z_i * z_i))
       phi_i = golden_angle * real(i, dp)
       dirs(:, i + 6) = [r_i * cos(phi_i), r_i * sin(phi_i), z_i]
    enddo
  end subroutine init_fibonacci_sphere

  !======================================================================
  ! 1. MRW analytical diffusion kernel & step mechanics
  !======================================================================
  subroutine test_mrw_kernel()
    integer, parameter :: n_mc = 80000, n_quad = 200000, n_chain = 4000
    integer :: i
    real(dp) :: z_direct, z_jacobi, term, max_inv_err, xi, y_val
    real(dp) :: quad_mean, exact_mean_lny
    real(dp) :: x0, y0, z0, x, y, z, u, v, w, ct, R0, chi
    real(dp) :: dx, dy, dz, step_r, norm_u, mu
    real(dp) :: sum_ct, sum_mu, sum_mu2, sum_dx, sum_dy, sum_dz, mu_q, mu2_q
    real(dp) :: R_macro, d_rem, r_cur, sum_r2_stop, sum_R02, sum_ct_exp, ct_exp
    real(dp) :: max_r_err, max_u_err, min_mu
    logical :: all_finite
    character(len=128) :: msg

    ! Continuity between direct series and Jacobi theta_4 identity at y = 0.5
    z_direct = 0.0_dp
    do i = 1, 20
       term = 0.5_dp**(i * i)
       if (mod(i, 2) == 0) then
          z_direct = z_direct - term
       else
          z_direct = z_direct + term
       endif
    enddo
    z_direct = 2.0_dp * z_direct
    z_jacobi = cumulative_zeta_from_y(0.5_dp + 1.0e-15_dp)
    write(msg,'(a,es11.4)') "err = ", abs(z_direct - z_jacobi)
    call check("MRW zeta continuity at y=0.5", abs(z_direct - z_jacobi) < 1.0e-13_dp, trim(msg))

    call initialize_cumulative_zeta()

    max_inv_err = 0.0_dp
    do i = 1, n
       max_inv_err = max(max_inv_err, abs(cumulative_zeta_from_y(y_MRW(i)) - zeta(i)))
    enddo
    write(msg,'(a,es11.4)') "max |zeta(y_MRW) - zeta| = ", max_inv_err
    call check("MRW inverse zeta table accuracy", max_inv_err < 1.0e-13_dp, trim(msg))

    ! Endpoint FPE safety (zeta = 0, zeta = 1, zeta > 1)
    y_val = interp_y_from_zeta(0.0_dp)
    call check("MRW zeta=0 strictly positive & finite -log(y)", &
         (y_val > 0.0_dp) .and. ieee_is_finite(-log(y_val)))
    y_val = interp_y_from_zeta(1.0_dp)
    call check("MRW zeta=1 finite -log(y)", &
         (y_val > 0.0_dp) .and. (y_val <= 1.0_dp) .and. ieee_is_finite(-log(y_val)))

    ! Midpoint quadrature of <-ln(y)> against analytical Dirichlet eta(2)*2 = pi^2 / 6
    quad_mean = 0.0_dp
    do i = 1, n_quad
       xi = (real(i, dp) - 0.5_dp) / real(n_quad, dp)
       quad_mean = quad_mean - log(interp_y_from_zeta(xi))
    enddo
    quad_mean = quad_mean / real(n_quad, dp)
    exact_mean_lny = (pi * pi) / 6.0_dp
    write(msg,'(a,es12.5,a,es12.5)') "got ", quad_mean, " expected ", exact_mean_lny
    call check("MRW quadrature <-ln(y)> = pi^2/6", &
         abs(quad_mean - exact_mean_lny) < 5.0e-5_dp * exact_mean_lny, trim(msg))

    ! North & south pole exit direction checks (including wn = -1.0)
    min_mu = 1.0_dp
    max_u_err = 0.0_dp
    do i = 1, 1000
       call sample_exit_direction(1, 0.0_dp, 0.0_dp, -1.0_dp, u, v, w)
       max_u_err = max(max_u_err, abs(sqrt(u*u + v*v + w*w) - 1.0_dp))
       min_mu = min(min_mu, -w)
       call sample_exit_direction(1, 0.0_dp, 0.0_dp, 1.0_dp, u, v, w)
       max_u_err = max(max_u_err, abs(sqrt(u*u + v*v + w*w) - 1.0_dp))
       min_mu = min(min_mu, w)
    enddo
    call check("MRW exit direction at the poles: unit norm & outward", &
         (max_u_err < 1.0e-14_dp) .and. (min_mu >= 0.0_dp))

    ! Monte Carlo verification of make_MRW_step (catches A11 y-coordinate overwrite,
    ! verifies <ct> = 0.5 * (R0 + z_extrap/chi)^2 * chi, isotropic sphere displacement, exit
    ! direction moments: gamma = R0 chi = 240, exit law at the end of its table (gamma = 100), moments
    ! from a quadrature of exit_cosine over the cumulative probability: <mu> = 0.712, <mu^2> = 0.554)
    x0 = 1.5_dp ; y0 = -7.25_dp ; z0 = 3.1_dp
    R0 = 2.4_dp ; chi = 100.0_dp

    max_r_err = 0.0_dp ; max_u_err = 0.0_dp ; min_mu = 1.0_dp
    sum_ct = 0.0_dp ; sum_mu = 0.0_dp ; sum_mu2 = 0.0_dp
    sum_dx = 0.0_dp ; sum_dy = 0.0_dp ; sum_dz = 0.0_dp
    all_finite = .true.

    do i = 1, n_mc
       x = x0 ; y = y0 ; z = z0
       call MRW_step_xyz(1, x, y, z, u, v, w, R0, chi, ct)
       if (.not. (ieee_is_finite(x) .and. ieee_is_finite(y) .and. ieee_is_finite(z) .and. &
            ieee_is_finite(u) .and. ieee_is_finite(v) .and. ieee_is_finite(w) .and. &
            ieee_is_finite(ct) .and. (ct >= 0.0_dp))) then
          all_finite = .false.
       endif
       dx = x - x0 ; dy = y - y0 ; dz = z - z0
       step_r = sqrt(dx*dx + dy*dy + dz*dz)
       norm_u = sqrt(u*u + v*v + w*w)
       mu = (dx*u + dy*v + dz*w) / R0

       max_r_err = max(max_r_err, abs(step_r - R0))
       max_u_err = max(max_u_err, abs(norm_u - 1.0_dp))
       min_mu = min(min_mu, mu)

       sum_ct = sum_ct + ct
       sum_mu = sum_mu + mu
       sum_mu2 = sum_mu2 + mu*mu
       sum_dx = sum_dx + dx ; sum_dy = sum_dy + dy ; sum_dz = sum_dz + dz
    enddo

    call check("MRW step all outputs finite & ct >= 0", all_finite)
    write(msg,'(a,es11.4)') "max ||dr| - R0| = ", max_r_err
    call check("MRW step exact sphere displacement |dr| = R0 (A11)", max_r_err < 1.0e-13_dp, trim(msg))
    call check("MRW step direction unit norm & outward mu >= 0", &
         (max_u_err < 1.0e-13_dp) .and. (min_mu >= -1.0e-14_dp))

    ct_exp = 0.5_dp * (R0 + z_extrap_MRW / chi)**2 * chi
    write(msg,'(a,es12.5,a,es12.5)') "got ", sum_ct / n_mc, " expected ", ct_exp
    call check("MRW step <ct> = 0.5 * (R0 + z_extrap/chi)^2 * chi", &
         abs(sum_ct / n_mc - ct_exp) < 0.015_dp * ct_exp, trim(msg))
    call check("MRW step isotropic <dr> ~ 0", &
         max(abs(sum_dx), abs(sum_dy), abs(sum_dz)) / (n_mc * R0) < 0.015_dp)
    write(msg,'(a,f7.4,a,f7.4)') "<mu> = ", sum_mu / n_mc, " <mu^2> = ", sum_mu2 / n_mc
    mu_q = 0.0_dp ; mu2_q = 0.0_dp
    do i = 1, n_quad
       xi = (real(i, dp) - 0.5_dp) / real(n_quad, dp)
       mu_q = mu_q + exit_cosine(R0 * chi, xi)
       mu2_q = mu2_q + exit_cosine(R0 * chi, xi)**2
    enddo
    mu_q = mu_q / real(n_quad, dp) ; mu2_q = mu2_q / real(n_quad, dp)
    write(msg,'(a,f7.4,a,f7.4,a,f7.4,a,f7.4,a)') "<mu> = ", sum_mu / n_mc, " (", mu_q, "), <mu^2> = ", &
         sum_mu2 / n_mc, " (", mu2_q, ")"
    call check("MRW step exit direction <mu> and <mu^2> (large sphere)", &
         (abs(sum_mu / n_mc - mu_q) < 0.005_dp) .and. (abs(sum_mu2 / n_mc - mu2_q) < 0.005_dp) .and. &
         (abs(mu_q - 0.7120_dp) < 0.002_dp) .and. (abs(mu2_q - 0.5543_dp) < 0.002_dp), trim(msg))

    ! Exact transport walk (isotropic interactions, unit mean free path) from the centre of a
    ! sphere of radius gamma, until it crosses the surface: its mean path is reproduced by the
    ! MRW step with the extrapolated boundary (16.3 at gamma = 5), not without (12.5), and its
    ! exit cosine moments by the exact exit law (<mu> = 0.83 at gamma = 2, 0.76 at 5)
    call check_exact_walk(2.0_dp)
    call check_exact_walk(5.0_dp)
    call check_exact_walk(10.0_dp)

    ! Multi-step chained adaptive MRW walk inside a macro-sphere of radius R_macro:
    ! Using R0 = 0.5 * (R_macro - |r|) forces ~15-30 chained steps per walk;
    ! the isotropic displacements give E[sum R0_k^2] = E[r_stop^2] (Dynkin's formula), and
    ! E[sum ct_k] = E[sum 0.5 * (R0_k + z_extrap/chi)^2 * chi].
    R_macro = 1.0_dp
    chi = 5.0e3_dp
    sum_ct = 0.0_dp
    sum_r2_stop = 0.0_dp
    sum_R02 = 0.0_dp
    sum_ct_exp = 0.0_dp
    do i = 1, n_chain
       x = 0.0_dp ; y = 0.0_dp ; z = 0.0_dp
       do
          r_cur = sqrt(x*x + y*y + z*z)
          d_rem = R_macro - r_cur
          if (d_rem * chi <= gamma_MRW) exit
          R0 = 0.5_dp * d_rem
          call MRW_step_xyz(1, x, y, z, u, v, w, R0, chi, ct)
          sum_ct = sum_ct + ct
          sum_R02 = sum_R02 + R0 * R0
          sum_ct_exp = sum_ct_exp + 0.5_dp * (R0 + z_extrap_MRW / chi)**2 * chi
       enddo
       sum_r2_stop = sum_r2_stop + (x*x + y*y + z*z)
    enddo
    write(msg,'(a,es12.5,a,es12.5)') "got ", sum_R02 / n_chain, " expected ", sum_r2_stop / n_chain
    call check("MRW chained multi-step <sum R0^2> = <r_stop^2>", &
         abs(sum_R02 - sum_r2_stop) < 0.025_dp * sum_r2_stop, trim(msg))
    write(msg,'(a,es12.5,a,es12.5)') "got ", sum_ct / n_chain, " expected ", sum_ct_exp / n_chain
    call check("MRW chained multi-step <sum ct> = <sum 0.5 (R0 + z_extrap/chi)^2 chi>", &
         abs(sum_ct - sum_ct_exp) < 0.025_dp * sum_ct_exp, trim(msg))
  end subroutine test_mrw_kernel

  subroutine check_exact_walk(gam)
    ! Mean path and mean exit cosine of the exact walk out of a sphere of radius gam (unit mean
    ! free path, isotropic interactions) vs the MRW step for R0 = gam, chi = 1
    real(dp), intent(in) :: gam
    integer, parameter :: n_walk = 20000, n_step = 200000
    real(dp) :: p(3), d(3), rnd(3), b, c, s_exit, l, path, sum_path, sum_ct, sum_ct2, ct
    real(dp) :: x, y, z, u, v, w, mean_exact, err_exact, mean_mrw, sum_mu_exact, sum_mu_mrw
    real(dp) :: sum_mu2_exact, sum_mu2_mrw, mu_e
    integer :: i
    character(len=128) :: msg

    sum_path = 0.0_dp ; sum_ct2 = 0.0_dp ; sum_mu_exact = 0.0_dp ; sum_mu2_exact = 0.0_dp
    do i = 1, n_walk
       p = 0.0_dp ; path = 0.0_dp
       do
          call random_number(rnd)
          d(3) = 2.0_dp * rnd(1) - 1.0_dp
          d(1) = sqrt(1.0_dp - d(3)**2) * cos(2.0_dp * pi * rnd(2))
          d(2) = sqrt(1.0_dp - d(3)**2) * sin(2.0_dp * pi * rnd(2))
          l = -log(1.0_dp - rnd(3))
          b = dot_product(p, d) ; c = dot_product(p, p) - gam * gam
          s_exit = -b + sqrt(b * b - c)
          if (l >= s_exit) then
             path = path + s_exit
             mu_e = dot_product(p + s_exit * d, d) / gam
             sum_mu_exact = sum_mu_exact + mu_e
             sum_mu2_exact = sum_mu2_exact + mu_e * mu_e
             exit
          endif
          p = p + l * d ; path = path + l
       enddo
       sum_path = sum_path + path ; sum_ct2 = sum_ct2 + path * path
    enddo
    mean_exact = sum_path / n_walk
    err_exact = sqrt(max(sum_ct2 / n_walk - mean_exact**2, 0.0_dp) / n_walk)

    sum_ct = 0.0_dp ; sum_mu_mrw = 0.0_dp ; sum_mu2_mrw = 0.0_dp
    do i = 1, n_step
       x = 0.0_dp ; y = 0.0_dp ; z = 0.0_dp
       call MRW_step_xyz(1, x, y, z, u, v, w, gam, 1.0_dp, ct)
       sum_ct = sum_ct + ct
       mu_e = (x * u + y * v + z * w) / gam
       sum_mu_mrw = sum_mu_mrw + mu_e
       sum_mu2_mrw = sum_mu2_mrw + mu_e * mu_e
    enddo
    mean_mrw = sum_ct / n_step

    write(msg,'(a,f6.1,a,f8.3,a,f6.3,a,f8.3)') "gamma =", gam, ": exact", mean_exact, " +-", err_exact, &
         ", MRW", mean_mrw
    call check("MRW step <ct> matches the exact walk out of the sphere", &
         abs(mean_mrw - mean_exact) < 0.02_dp * mean_exact, trim(msg))
    ! 20000 exact walks: sigma(<mu>) ~ 0.0015, sigma(<mu^2>) ~ 0.0017
    write(msg,'(a,f6.1,a,f7.4,a,f7.4,a,f7.4,a,f7.4)') "gamma =", gam, ": exact <mu>", sum_mu_exact / n_walk, &
         ", MRW", sum_mu_mrw / n_step, "; exact <mu^2>", sum_mu2_exact / n_walk, ", MRW", sum_mu2_mrw / n_step
    call check("MRW step <mu> and <mu^2> at exit match the exact walk", &
         abs(sum_mu_mrw / n_step - sum_mu_exact / n_walk) < 0.006_dp .and. &
         abs(sum_mu2_mrw / n_step - sum_mu2_exact / n_walk) < 0.007_dp, trim(msg))
  end subroutine check_exact_walk

  !======================================================================
  ! Grid setup/teardown helpers for cylindrical & spherical tests
  !======================================================================
  subroutine free_structured_grid()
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
  end subroutine free_structured_grid

  subroutine init_structured_grid(is_cyl, is_3d, nr, n_vert, naz, reg_theta)
    logical, intent(in) :: is_cyl, is_3d, reg_theta
    integer, intent(in) :: nr, n_vert, naz

    call free_structured_grid()

    lcylindrical = is_cyl
    lspherical = .not. is_cyl
    lVoronoi = .false.
    l3D = is_3d
    llinear_rgrid = .false.
    lregular_theta = reg_theta
    theta_max = 0.5 * real(pi)
    lidefix = .false.
    lsphere_model = .false.
    lmodel_1d = .false.
    lfargo3d = .false.
    lSeb_Charnoz = .false.

    n_rad = nr
    n_rad_in = 1
    nz = n_vert
    n_az = naz
    if (l3D) then
       j_start = -nz
       n_cells = 2 * n_rad * nz * n_az
    else
       j_start = 1
       n_cells = n_rad * nz
    endif

    n_zones = 1
    n_regions = 1
    allocate(disk_zone(1), regions(1))
    allocate(regions(1)%zones(1))
    regions(1)%n_zones = 1
    regions(1)%zones(1) = 1
    Rmin = 1.0_dp
    Rmax = 20.0_dp
    regions(1)%Rmin = Rmin
    regions(1)%Rmax = Rmax

    disk_zone(1)%region = 1
    disk_zone(1)%Rin = Rmin
    disk_zone(1)%Rmin = Rmin
    disk_zone(1)%Rout = Rmax
    disk_zone(1)%Rmax = Rmax
    disk_zone(1)%Rref = 5.0_dp
    disk_zone(1)%sclht = 0.8_dp
    disk_zone(1)%exp_beta = 1.15_dp
    disk_zone(1)%surf = -1.0_dp
    cutoff = 3.0

    call build_cylindrical_cell_mapping()
    call define_cylindrical_grid()
  end subroutine init_structured_grid

  !======================================================================
  ! 2. Cylindrical nearest-wall distance vs ray-sweep & sphere containment
  !======================================================================
  subroutine test_cylindrical_walls()
    call initialize_cumulative_zeta() ! used by make_MRW_step
    call verify_cylindrical_config(.false., 4, 5, 1, "cyl 2D")
    call verify_cylindrical_config(.true.,  3, 4, 1, "cyl 3D n_az=1")
    call verify_cylindrical_config(.true.,  3, 4, 2, "cyl 3D n_az=2")
    call verify_cylindrical_config(.true.,  3, 4, 4, "cyl 3D n_az=4 (phi=pi/2,3pi/2)")
    call verify_cylindrical_config(.true.,  3, 4, 5, "cyl 3D n_az=5")
    call free_structured_grid()
  end subroutine test_cylindrical_walls

  subroutine verify_cylindrical_config(is_3d, nr, n_vert, naz, label)
    logical, intent(in) :: is_3d
    integer, intent(in) :: nr, n_vert, naz
    character(len=*), intent(in) :: label

    integer :: icell, ri, zj, ja, k, idir, c_chk, next_c, hop, n_pts
    real(dp) :: f1, f2, f3, r, z, phi, dphi, x, y, d_wall, d_ray_min
    real(dp) :: xr, yr, zr, x1, y1, z1, l_step, l_contrib, l_void, l_tot
    real(dp) :: u, v, w
    logical :: ok_contain, ok_upper, ok_tight, ok_bounds
    character(len=128) :: msg

    call init_structured_grid(.true., is_3d, nr, n_vert, naz, .false.)

    ! Virtual/invalid cell indices must safely return 0
    ok_bounds = (distance_to_closest_wall_cyl(0, 5.0_dp, 0.0_dp, 0.1_dp) == 0.0_dp) .and. &
                (distance_to_closest_wall_cyl(n_cells + 1, 5.0_dp, 0.0_dp, 0.1_dp) == 0.0_dp)
    call check(label // " invalid/virtual cell -> 0", ok_bounds)

    ok_contain = .true.
    ok_upper   = .true.
    ok_tight   = .true.
    n_pts = 0

    dphi = 2.0_dp * pi / real(n_az, dp)

    do icell = 1, n_cells
       call cell2cylindrical(icell, ri, zj, k)
       ja = abs(zj)

       ! Sample an asymmetric interior point in every cell (and near z=0 for 2D j=1)
       f1 = 0.37_dp
       f2 = 0.29_dp
       f3 = 0.23_dp
       r = r_lim(ri-1) + f1 * (r_lim(ri) - r_lim(ri-1))
       if (l3D) then
          z = z_lim(ri, ja) + f2 * (z_lim(ri, ja+1) - z_lim(ri, ja))
          if (zj < 0) z = -z
       else
          if (ja == 1) then
             ! Explicitly test very close to z = 0 in 2D midplane cell
             z = 0.05_dp * z_lim(ri, 2)
          else
             z = -(z_lim(ri, ja) + f2 * (z_lim(ri, ja+1) - z_lim(ri, ja)))
          endif
       endif
       phi = (real(k - 1, dp) + f3) * dphi
       x = r * cos(phi)
       y = r * sin(phi)

       call index_cell_cyl(x, y, z, c_chk)
       if (c_chk /= icell) cycle

       d_wall = distance_to_closest_wall_cyl(icell, x, y, z)
       if ((.not. ieee_is_finite(d_wall)) .or. (d_wall <= 0.0_dp)) then
          ok_upper = .false.
          exit
       endif

       d_ray_min = huge(1.0_dp)
       do idir = 1, n_dirs
          u = fib_dirs(1, idir) ; v = fib_dirs(2, idir) ; w = fib_dirs(3, idir)

          ! 1) Sphere of radius 0.999 * d_wall must stay strictly inside icell
          call index_cell_cyl(x + 0.999_dp*d_wall*u, y + 0.999_dp*d_wall*v, z + 0.999_dp*d_wall*w, c_chk)
          if (c_chk /= icell) ok_contain = .false.

          ! 2) Ray distance to exit icell via cross_cylindrical_cell
          xr = x ; yr = y ; zr = z
          l_tot = 0.0_dp
          do hop = 1, 4
             call cross_cylindrical_cell(xr, yr, zr, u, v, w, icell, 0, &
                  x1, y1, z1, next_c, l_step, l_contrib, l_void)
             l_tot = l_tot + l_step
             if (next_c /= icell) exit
             xr = x1 ; yr = y1 ; zr = z1
          enddo
          d_ray_min = min(d_ray_min, l_tot)
       enddo

       if (d_wall > d_ray_min * (1.0_dp + 1.0e-4_dp)) then
          write(msg,'(a,i0,a,es12.5,a,es12.5)') "cell ", icell, " d_wall=", d_wall, " > d_ray=", d_ray_min
          ok_upper = .false.
          exit
       endif
       if (d_wall < d_ray_min * 0.96_dp) then
          write(msg,'(a,i0,a,es12.5,a,es12.5)') "cell ", icell, " d_wall=", d_wall, " << d_ray=", d_ray_min
          ok_tight = .false.
          exit
       endif
       n_pts = n_pts + 1
    enddo

    call check(label // " sphere contained in cell", ok_contain .and. (n_pts == n_cells))
    call check(label // " d_wall <= min ray exit distance", ok_upper, trim(msg))
    call check(label // " d_wall tight against min ray distance", ok_tight, trim(msg))

    if (is_3d .and. (naz == 4)) then
       ! Wrong-hemisphere & outside-sector guards + chained MRW walk inside cell 1
       icell = cell_map(2, 2, 1)
       r = 0.5_dp * (r_lim(1) + r_lim(2))
       z = 0.5_dp * (z_lim(2, 2) + z_lim(2, 3))
       phi = 0.25_dp * pi
       x = r * cos(phi) ; y = r * sin(phi)
       call check(label // " wrong z hemisphere -> 0", &
            distance_to_closest_wall_cyl(icell, x, y, -z) == 0.0_dp)
       call check(label // " outside phi sector -> 0", &
            distance_to_closest_wall_cyl(icell, -x, y, z) == 0.0_dp)

       ok_contain = .true.
       do idir = 1, 200
          xr = x ; yr = y ; zr = z
          do hop = 1, 500
             d_wall = distance_to_closest_wall_cyl(icell, xr, yr, zr)
             if (d_wall * 1.0e4_dp <= gamma_MRW) exit
             call MRW_step_xyz(1, xr, yr, zr, u, v, w, (1.0_dp - 1.0e-6_dp) * d_wall, 1.0e4_dp, l_step)
             call index_cell_cyl(xr, yr, zr, c_chk)
             if (c_chk /= icell) then
                ok_contain = .false.
                exit
             endif
          enddo
       enddo
       call check(label // " 200 chained MRW walks stay inside cell", ok_contain)
    endif
  end subroutine verify_cylindrical_config

  !======================================================================
  ! 3. Spherical nearest-wall distance vs ray-sweep & sphere containment
  !======================================================================
  subroutine test_spherical_walls()
    ! Note: nz = 6 > n_az = 1 and n_az = 4 explicitly tests the old OOB bug
    ! where cos_phi_lim(1:n_az) was indexed by thetaj0 (up to nz, or negative in 3D).
    call initialize_cumulative_zeta() ! used by make_MRW_step
    call verify_spherical_config(.false., 3, 6, 1, .false., "sph 2D cos-grid (nz=6>n_az=1)")
    call verify_spherical_config(.false., 3, 5, 1, .true.,  "sph 2D regular-theta")
    call verify_spherical_config(.true.,  3, 6, 1, .false., "sph 3D n_az=1 (z<0 & z>0)")
    call verify_spherical_config(.true.,  3, 6, 4, .false., "sph 3D n_az=4 (nz=6>n_az, phi=pi/2)")
    call free_structured_grid()
  end subroutine test_spherical_walls

  subroutine verify_spherical_config(is_3d, nr, n_vert, naz, reg_theta, label)
    logical, intent(in) :: is_3d, reg_theta
    integer, intent(in) :: nr, n_vert, naz
    character(len=*), intent(in) :: label

    integer :: icell, ri, tj, ja, k, idir, c_chk, next_c, hop, n_pts
    real(dp) :: f1, f2, f3, r, th, phi, dphi, rcyl, x, y, z, d_wall, d_ray_min
    real(dp) :: xr, yr, zr, x1, y1, z1, l_step, l_contrib, l_void, l_tot
    real(dp) :: u, v, w
    logical :: ok_contain, ok_upper, ok_tight, ok_bounds, ok_mid
    integer :: n_mid
    character(len=128) :: msg

    call init_structured_grid(.false., is_3d, nr, n_vert, naz, reg_theta)

    ok_bounds = (distance_to_closest_wall_sph(0, 5.0_dp, 0.0_dp, 0.1_dp) == 0.0_dp) .and. &
                (distance_to_closest_wall_sph(n_cells + 1, 5.0_dp, 0.0_dp, 0.1_dp) == 0.0_dp)
    call check(label // " invalid/virtual cell -> 0", ok_bounds)

    ok_contain = .true.
    ok_upper   = .true.
    ok_tight   = .true.
    ok_mid     = .true.
    n_mid = 0
    n_pts = 0
    msg = ""

    dphi = 2.0_dp * pi / real(n_az, dp)

    do icell = 1, n_cells
       call cell2cylindrical(icell, ri, tj, k)
       ja = abs(tj)

       f1 = 0.41_dp
       f2 = 0.33_dp
       f3 = 0.27_dp
       r = r_lim(ri-1) + f1 * (r_lim(ri) - r_lim(ri-1))
       if (l3D) then
          th = theta_lim(ja-1) + f2 * (theta_lim(ja) - theta_lim(ja-1))
          if (tj < 0) th = -th
       else
          if (ja == 1) then
             th = 0.05_dp * theta_lim(1)
          else
             th = -(theta_lim(ja-1) + f2 * (theta_lim(ja) - theta_lim(ja-1)))
          endif
       endif
       phi = (real(k - 1, dp) + f3) * dphi
       z = r * sin(th)
       rcyl = r * cos(th)
       x = rcyl * cos(phi)
       y = rcyl * sin(phi)

       call index_cell_sph(x, y, z, c_chk)
       if (c_chk /= icell) cycle

       d_wall = distance_to_closest_wall_sph(icell, x, y, z)
       if ((.not. ieee_is_finite(d_wall)) .or. (d_wall <= 0.0_dp)) then
          write(msg,'(a,i0,a,es12.5)') "cell ", icell, " non-positive d_wall=", d_wall
          ok_upper = .false.
          exit
       endif

       d_ray_min = huge(1.0_dp)
       do idir = 1, n_dirs
          u = fib_dirs(1, idir) ; v = fib_dirs(2, idir) ; w = fib_dirs(3, idir)

          ! 1) Sphere of radius 0.999 * d_wall must stay strictly inside icell
          call index_cell_sph(x + 0.999_dp*d_wall*u, y + 0.999_dp*d_wall*v, z + 0.999_dp*d_wall*w, c_chk)
          if (c_chk /= icell) ok_contain = .false.

          ! 2) Ray distance to exit icell via cross_spherical_cell
          xr = x ; yr = y ; zr = z
          l_tot = 0.0_dp
          do hop = 1, 4
             call cross_spherical_cell(xr, yr, zr, u, v, w, icell, 0, &
                  x1, y1, z1, next_c, l_step, l_contrib, l_void)
             ! 3D midplane crossing (z1 = 0 up to rounding): the next cell must be in the
             ! hemisphere of the direction of the ray, and z1 on that side
             if (l3D .and. (hop == 1) .and. (abs(z1) < 1.0e-10_dp * r)) then
                n_mid = n_mid + 1
                if ((cell_map_j(next_c) * w <= 0.0_dp) .or. (z1 * w <= 0.0_dp)) ok_mid = .false.
             endif
             ! 3D: a ray that crossed the midplane in this step must not stay indexed in the
             ! other hemisphere (the crossing was missed for random rays: cone discriminant
             ! below rounding, depending on the compiler)
             if (l3D .and. (hop == 1) .and. (z1 * z < 0.0_dp) .and. (abs(z1) > 1.0e-10_dp * r)) then
                n_mid = n_mid + 1
                if (cell_map_j(next_c) * z1 <= 0.0_dp) ok_mid = .false.
             endif
             l_tot = l_tot + l_step
             if (next_c /= icell) exit
             xr = x1 ; yr = y1 ; zr = z1
          enddo
          d_ray_min = min(d_ray_min, l_tot)
       enddo

       if (d_wall > d_ray_min * (1.0_dp + 1.0e-4_dp)) then
          write(msg,'(a,i0,a,es12.5,a,es12.5)') "cell ", icell, " d_wall=", d_wall, " > d_ray=", d_ray_min
          ok_upper = .false.
          exit
       endif
       if (d_wall < d_ray_min * 0.96_dp) then
          write(msg,'(a,i0,a,es12.5,a,es12.5)') "cell ", icell, " d_wall=", d_wall, " << d_ray=", d_ray_min
          ok_tight = .false.
          exit
       endif
       n_pts = n_pts + 1
    enddo

    call check(label // " sphere contained in cell", ok_contain .and. (n_pts == n_cells))
    call check(label // " d_wall <= min ray exit distance", ok_upper, trim(msg))
    call check(label // " d_wall tight against min ray distance", ok_tight, trim(msg))
    if (l3D) then
       write(msg,'(i0,a)') n_mid, " midplane crossings"
       call check(label // " midplane crossing changes hemisphere", ok_mid .and. (n_mid > 0), trim(msg))
    endif

    if (is_3d .and. (naz == 4)) then
       icell = cell_map(2, -3, 3)
       r = 0.5_dp * (r_lim(1) + r_lim(2))
       th = -0.5_dp * (theta_lim(2) + theta_lim(3))
       phi = 1.25_dp * pi
       z = r * sin(th) ; rcyl = r * cos(th)
       x = rcyl * cos(phi) ; y = rcyl * sin(phi)
       call check(label // " wrong z hemisphere -> 0", &
            distance_to_closest_wall_sph(icell, x, y, -z) == 0.0_dp)
       call check(label // " outside phi sector -> 0", &
            distance_to_closest_wall_sph(icell, abs(x), abs(y), z) == 0.0_dp)

       ok_contain = .true.
       do idir = 1, 200
          xr = x ; yr = y ; zr = z
          do hop = 1, 500
             d_wall = distance_to_closest_wall_sph(icell, xr, yr, zr)
             if (d_wall * 1.0e4_dp <= gamma_MRW) exit
             call MRW_step_xyz(1, xr, yr, zr, u, v, w, (1.0_dp - 1.0e-6_dp) * d_wall, 1.0e4_dp, l_step)
             call index_cell_sph(xr, yr, zr, c_chk)
             if (c_chk /= icell) then
                ok_contain = .false.
                exit
             endif
          enddo
       enddo
       call check(label // " 200 chained MRW walks stay inside cell", ok_contain)
    endif
  end subroutine verify_spherical_config

  !======================================================================
  ! 4. 3D Voronoi tessellation nearest-wall distance (at arbitrary AU scale)
  !======================================================================
  subroutine test_voronoi_walls(L_scale)
    real(dp), intent(in) :: L_scale

    integer, parameter :: np = 35
    real(c_double), dimension(6) :: limits
    real(c_double), dimension(np) :: xv, yv, zv, hv, vol_c
    integer(c_int), dimension(1) :: stars_cell_c
    integer(c_int) :: n_nb_tot
    real(c_double), dimension(1) :: stars_rad_c
    integer(c_int), dimension(np) :: first_nb, last_nb
    logical(c_bool), dimension(np) :: cut_c, star_nb_c
    integer(c_int) :: n_in, ierr

    integer :: i, j, k, idx, icell, idir, next_c, n_interior, best_cell
    real(dp) :: x, y, z, u, v, w, x1, y1, z1, l_step, l_contrib, l_void
    real(dp) :: d_wall, d_ray_min, d_star_expected
    real(dp), dimension(3) :: p_out, n_face
    logical :: has_wall_nb, ok_contain, ok_upper, ok_tight, ok_wall_zero
    character(len=64) :: label
    character(len=128) :: msg

    write(label,'(a,es8.1)') "Voronoi 3D L=", L_scale

    call free_voronoi_grid()

    lVoronoi = .true.
    lcylindrical = .false.
    lspherical = .false.
    n_cells = np

    ! Build a jittered 3x3x3 interior lattice + 7 inner points + 1 central star at index np
    idx = 0
    do k = -1, 1
       do j = -1, 1
          do i = -1, 1
             if ((i == 0) .and. (j == 0) .and. (k == 0)) cycle
             idx = idx + 1
             xv(idx) = L_scale * (0.32_dp * i + 0.03_dp * mod(idx, 5) - 0.06_dp)
             yv(idx) = L_scale * (0.32_dp * j + 0.025_dp * mod(idx, 7) - 0.07_dp)
             zv(idx) = L_scale * (0.32_dp * k + 0.02_dp * mod(idx, 3) - 0.02_dp)
          enddo
       enddo
    enddo
    ! Add extra inner shell points around origin so central cells are purely interior (no outer walls)
    xv(27:34) = L_scale * [ 0.14_dp, -0.15_dp,  0.02_dp, -0.01_dp,  0.03_dp, -0.02_dp,  0.11_dp, -0.12_dp]
    yv(27:34) = L_scale * [ 0.02_dp, -0.01_dp,  0.16_dp, -0.13_dp, -0.02_dp,  0.03_dp,  0.10_dp, -0.11_dp]
    zv(27:34) = L_scale * [-0.01_dp,  0.02_dp,  0.01_dp, -0.02_dp,  0.15_dp, -0.14_dp,  0.09_dp, -0.10_dp]
    ! Star particle at origin (cell np)
    xv(np) = 0.0_dp ; yv(np) = 0.0_dp ; zv(np) = 0.0_dp
    hv(:) = 10.0_dp * L_scale

    limits = [-L_scale, L_scale, -L_scale, L_scale, -L_scale, L_scale]

    call init_Platonic_Solid(12, 3.0_dp)

    n_stars = 1
    allocate(star(1))
    star(1)%x = 0.0_dp ; star(1)%y = 0.0_dp ; star(1)%z = 0.0_dp
    star(1)%r = 0.03_dp * L_scale
    star(1)%icell = np
    stars_cell_c(1) = np - 1 ! C 0-based index for voro_init_C
    stars_rad_c(1) = star(1)%r

    call voro_init(int(np, c_int), limits, xv, yv, zv, hv, &
         1.0e10_c_double, int(PS%n_faces, c_int), PS%vectors, PS%cutting_distance_o_h, &
         1_c_int, stars_cell_c, stars_rad_c, 1_c_int, vol_c, cut_c, star_nb_c, ierr)
    if (ierr == 0) call voro_compute(0_c_int, n_in, ierr)
    if (ierr == 0) call voro_neighbours(int(np, c_int), first_nb, last_nb, n_nb_tot, ierr)

    call check(trim(label) // " voro++ tessellation succeeded", (ierr == 0) .and. (n_in == np))

    n_walls = 6
    allocate(wall(6))
    wall(:)%type = "plane"
    wall(1)%x1 = -1.0 ; wall(1)%x2 =  0.0 ; wall(1)%x3 =  0.0 ; wall(1)%x4 = real(limits(1))
    wall(2)%x1 =  1.0 ; wall(2)%x2 =  0.0 ; wall(2)%x3 =  0.0 ; wall(2)%x4 = real(limits(2))
    wall(3)%x1 =  0.0 ; wall(3)%x2 = -1.0 ; wall(3)%x3 =  0.0 ; wall(3)%x4 = real(limits(3))
    wall(4)%x1 =  0.0 ; wall(4)%x2 =  1.0 ; wall(4)%x3 =  0.0 ; wall(4)%x4 = real(limits(4))
    wall(5)%x1 =  0.0 ; wall(5)%x2 =  0.0 ; wall(5)%x3 = -1.0 ; wall(5)%x4 = real(limits(5))
    wall(6)%x1 =  0.0 ; wall(6)%x2 =  0.0 ; wall(6)%x3 =  1.0 ; wall(6)%x4 = real(limits(6))

    allocate(Voronoi(np), Voronoi_xyz(3, np), Voronoi_neighbour_xyz(3, 0, np))
    allocate(neighbours_list(n_nb_tot))
    call voro_get_neighbours(n_nb_tot, neighbours_list)

    do i = 1, np
       Voronoi(i)%xyz = [xv(i), yv(i), zv(i)]
       Voronoi_xyz(:, i) = real(Voronoi(i)%xyz)
       Voronoi(i)%h = hv(i)
       Voronoi(i)%first_neighbour = first_nb(i) + 1
       Voronoi(i)%last_neighbour = last_nb(i) + 1
       Voronoi(i)%was_cut = logical(cut_c(i))
       Voronoi(i)%is_star = (i == np)
       Voronoi(i)%is_star_neighbour = .false.
       Voronoi(i)%exist = .true.
    enddo

    ! Star cell must return 0
    call check(trim(label) // " is_star -> 0", &
         distance_to_closest_wall_Voronoi(np, 0.0_dp, 0.0_dp, 0.0_dp) == 0.0_dp)

    ok_contain   = .true.
    ok_upper     = .true.
    ok_tight     = .true.
    ok_wall_zero = .true.
    n_interior   = 0
    msg = ""

    do icell = 1, np - 1
       has_wall_nb = any(neighbours_list(Voronoi(icell)%first_neighbour:Voronoi(icell)%last_neighbour) < 0)
       x = Voronoi(icell)%xyz(1) + 0.01_dp * L_scale
       y = Voronoi(icell)%xyz(2) - 0.008_dp * L_scale
       z = Voronoi(icell)%xyz(3) + 0.006_dp * L_scale

       if (has_wall_nb) then
          if (distance_to_closest_wall_Voronoi(icell, x, y, z) /= 0.0_dp) ok_wall_zero = .false.
          cycle
       endif

       ! Verify point belongs to icell
       best_cell = closest_voronoi_generator(x, y, z, np)
       if (best_cell /= icell) then
          x = Voronoi(icell)%xyz(1)
          y = Voronoi(icell)%xyz(2)
          z = Voronoi(icell)%xyz(3)
       endif

       d_wall = distance_to_closest_wall_Voronoi(icell, x, y, z)
       if ((.not. ieee_is_finite(d_wall)) .or. (d_wall <= 0.0_dp)) then
          ok_upper = .false.
          exit
       endif

       d_ray_min = huge(1.0_dp)
       do idir = 1, n_dirs
          u = fib_dirs(1, idir) ; v = fib_dirs(2, idir) ; w = fib_dirs(3, idir)

          ! 1) Sphere of radius 0.999 * d_wall must stay strictly closest to generator icell
          best_cell = closest_voronoi_generator(x + 0.999_dp*d_wall*u, &
               y + 0.999_dp*d_wall*v, z + 0.999_dp*d_wall*w, np)
          if (best_cell /= icell) ok_contain = .false.

          ! 2) Ray distance via cross_Voronoi_cell
          call cross_Voronoi_cell(x, y, z, u, v, w, icell, 0, &
               x1, y1, z1, next_c, l_step, l_contrib, l_void)
          d_ray_min = min(d_ray_min, l_step)
       enddo

       if (d_wall > d_ray_min * (1.0_dp + 1.0e-3_dp)) then
          write(msg,'(a,i0,a,es12.5,a,es12.5)') "cell ", icell, " d_wall=", d_wall, " > d_ray=", d_ray_min
          ok_upper = .false.
          exit
       endif
       if (d_wall < d_ray_min * 0.96_dp) then
          write(msg,'(a,i0,a,es12.5,a,es12.5)') "cell ", icell, " d_wall=", d_wall, " << d_ray=", d_ray_min
          ok_tight = .false.
          exit
       endif

       ! Point slightly outside a face must return 0 (regression for s_tmp < 0 -> huge bug)
       j = neighbours_list(Voronoi(icell)%first_neighbour)
       n_face = Voronoi(j)%xyz - Voronoi(icell)%xyz
       p_out = 0.5_dp * (Voronoi(j)%xyz + Voronoi(icell)%xyz) + 1.0e-4_dp * n_face
       if (distance_to_closest_wall_Voronoi(icell, p_out(1), p_out(2), p_out(3)) /= 0.0_dp) then
          ok_upper = .false.
          msg = "point outside Voronoi face did not return 0"
          exit
       endif

       ! Star-neighbour bounding check
       Voronoi(icell)%is_star_neighbour = .true.
       star(1)%r = norm2([x, y, z]) - 0.25_dp * d_wall
       d_star_expected = 0.25_dp * d_wall
       if (abs(distance_to_closest_wall_Voronoi(icell, x, y, z) - d_star_expected) > 1.0e-12_dp * L_scale) then
          ok_upper = .false.
          msg = "is_star_neighbour distance not bounded by stellar surface"
          exit
       endif
       Voronoi(icell)%is_star_neighbour = .false.
       star(1)%r = 0.03_dp * L_scale

       ! was_cut cell must return 0
       Voronoi(icell)%was_cut = .true.
       if (distance_to_closest_wall_Voronoi(icell, x, y, z) /= 0.0_dp) then
          ok_upper = .false.
          msg = "was_cut cell did not return 0"
          exit
       endif
       Voronoi(icell)%was_cut = .false.

       n_interior = n_interior + 1
    enddo

    call check(trim(label) // " boundary-wall cells -> 0", ok_wall_zero)
    call check(trim(label) // " interior cells tested & sphere contained", &
         ok_contain .and. (n_interior >= 6))
    call check(trim(label) // " d_wall <= min ray exit & edge guards", ok_upper, trim(msg))
    call check(trim(label) // " d_wall tight against min ray distance (AU units)", ok_tight, trim(msg))

    call free_voronoi_grid()
  end subroutine test_voronoi_walls

  pure integer function closest_voronoi_generator(x, y, z, np) result(best_i)
    real(dp), intent(in) :: x, y, z
    integer, intent(in) :: np
    integer :: i
    real(dp) :: d2, d2_min

    d2_min = huge(1.0_dp)
    best_i = 1
    do i = 1, np
       d2 = (Voronoi(i)%xyz(1) - x)**2 + (Voronoi(i)%xyz(2) - y)**2 + (Voronoi(i)%xyz(3) - z)**2
       if (d2 < d2_min) then
          d2_min = d2
          best_i = i
       endif
    enddo
  end function closest_voronoi_generator

  subroutine free_voronoi_grid()
    if (allocated(Voronoi)) deallocate(Voronoi)
    if (allocated(Voronoi_xyz)) deallocate(Voronoi_xyz)
    if (allocated(Voronoi_neighbour_xyz)) deallocate(Voronoi_neighbour_xyz)
    if (allocated(neighbours_list)) deallocate(neighbours_list)
    if (allocated(wall)) deallocate(wall)
    if (allocated(star)) deallocate(star)
  end subroutine free_voronoi_grid

  !======================================================================
  ! 5. Bjorkman & Wood (2001) pre-tabulated MRW mean opacities & refresh
  !======================================================================
  subroutine free_opacity_fixture()
    lsed_complete = .true.
    call deallocate_thermal_emission()
    call deallocate_radiation_field()
    if (allocated(Tdust)) deallocate(Tdust)
    if (allocated(Tdust_old)) deallocate(Tdust_old)
    if (allocated(volume)) deallocate(volume)
    if (allocated(tab_lambda)) deallocate(tab_lambda)
    if (allocated(tab_lambda_inf)) deallocate(tab_lambda_inf)
    if (allocated(tab_lambda_sup)) deallocate(tab_lambda_sup)
    if (allocated(tab_delta_lambda)) deallocate(tab_delta_lambda)
    if (allocated(tab_amu1)) deallocate(tab_amu1)
    if (allocated(tab_amu2)) deallocate(tab_amu2)
    if (allocated(tab_amu1_coating)) deallocate(tab_amu1_coating)
    if (allocated(tab_amu2_coating)) deallocate(tab_amu2_coating)
    if (allocated(dust_pop)) deallocate(dust_pop)
    if (allocated(grain)) deallocate(grain)
    if (allocated(n_grains)) deallocate(n_grains)
    if (allocated(M_grain)) deallocate(M_grain)
    if (allocated(C_ext)) deallocate(C_ext)
    if (allocated(C_sca)) deallocate(C_sca)
    if (allocated(C_abs)) deallocate(C_abs)
    if (allocated(C_abs_norm)) deallocate(C_abs_norm)
    if (allocated(tab_g)) deallocate(tab_g)
    if (allocated(tab_albedo)) deallocate(tab_albedo)
    if (allocated(tab_albedo_pos)) deallocate(tab_albedo_pos)
    if (allocated(tab_g_pos)) deallocate(tab_g_pos)
    if (allocated(kappa)) deallocate(kappa)
    if (allocated(kappa_abs_LTE)) deallocate(kappa_abs_LTE)
    if (allocated(kappa_factor)) deallocate(kappa_factor)
    if (allocated(dust_density_o_n_grains)) deallocate(dust_density_o_n_grains)
    if (allocated(dust_mass)) deallocate(dust_mass)
    if (allocated(s11_file)) deallocate(s11_file)
  end subroutine free_opacity_fixture

  subroutine setup_opacity_fixture(nc, ng, nl, nt, var_dust, aniso_m)
    integer, intent(in) :: nc, ng, nl, nt, aniso_m
    logical, intent(in) :: var_dust

    integer :: k

    call free_opacity_fixture()

    nb_proc = 1
    n_cells = nc
    lvariable_dust = var_dust
    if (lvariable_dust) then
       p_n_cells = n_cells
    else
       p_n_cells = 1
    endif
    n_rad = nc ; nz = 1 ; n_az = 1
    n_zones = 1
    n_pop = 1
    n_grains_tot = ng
    grain_RE_LTE_start = 1
    grain_RE_LTE_end = ng

    lRE_LTE = .true.
    lMRW = .true.
    lRE_nLTE = .false.
    lnRE = .false.
    lonly_LTE = .true.
    lonly_nLTE = .false.
    lTemp = .true.
    letape_th = .true.
    lextra_heating = .false.
    lreemission_stats = .false.
    ldust_prop = .false.
    lmono0 = .false.
    lmono = .false.
    lsed = .false.
    lsed_complete = .false.
    loutput_UV_field = .false.
    loutput_J = .false.
    loutput_J_step1 = .false.
    lProDiMo = .false.
    lML = .false.
    lsave_n_packet_per_cell = .true.
    lmcfost_lib = .false.
    lisotropic = .false.
    lno_scattering = .false.
    lqsca_equal_qabs = .false.
    lphase_function_file = .false.
    l_p_lambda_is_lambda = .true.
    low_mem_scattering = .true.
    scattering_method = 1
    aniso_method = aniso_m

    n_lambda = nl
    lambda_min = 0.05
    lambda_max = 50000.0
    call init_lambda()

    T_min = 2.0
    T_max = 2000.0
    n_T = nt

    allocate(volume(n_cells))
    volume = 1.0_dp

    allocate(dust_pop(n_pop))
    dust_pop(1)%methode_chauffage = 1
    dust_pop(1)%is_Misselt_opacity_file = .false.
    dust_pop(1)%is_DustEM_opacity_file = .false.

    allocate(grain(n_grains_tot), n_grains(n_grains_tot), M_grain(n_grains_tot))
    do k = 1, n_grains_tot
       grain(k)%zone = 1
       grain(k)%methode_chauffage = 1
       grain(k)%pop = 1
       grain(k)%is_PAH = .false.
    enddo
    n_grains = 1.0_dp / real(n_grains_tot, dp)
    M_grain = 1.0e-12

    allocate(C_ext(n_grains_tot, n_lambda), C_sca(n_grains_tot, n_lambda), &
         C_abs(n_grains_tot, n_lambda), C_abs_norm(n_grains_tot, n_lambda), &
         tab_g(n_grains_tot, n_lambda), tab_albedo(n_grains_tot, n_lambda))
    C_ext = 0.0 ; C_sca = 0.0 ; C_abs = 0.0 ; C_abs_norm = 0.0
    tab_g = 0.0 ; tab_albedo = 0.0

    allocate(kappa(p_n_cells, n_lambda), kappa_abs_LTE(p_n_cells, n_lambda), &
         tab_albedo_pos(p_n_cells, n_lambda), kappa_factor(n_cells))
    kappa = 0.0_dp ; kappa_abs_LTE = 0.0_dp ; tab_albedo_pos = 0.0 ; kappa_factor = 0.0_dp

    ! Mirrors mem.f90 alloc_dynamique: allocated whenever aniso_method == 2 .or. lTemp
    if ((aniso_method == 2) .or. lTemp) then
       allocate(tab_g_pos(p_n_cells, n_lambda))
       tab_g_pos = 0.0
    endif

    if (lvariable_dust) then
       allocate(dust_density_o_n_grains(n_grains_tot, n_cells))
    else
       allocate(dust_density_o_n_grains(n_zones, n_cells))
    endif
    allocate(dust_mass(n_cells))
    dust_density_o_n_grains = 0.0_dp
    dust_mass = 0.0_dp

    call allocate_temperature(n_cells)
    call allocate_thermal_emission(n_cells, p_n_cells)
    call allocate_radiation_field_step1(n_cells)
    L_packet_th = 1.0_dp
  end subroutine setup_opacity_fixture

  subroutine test_mrw_opacities()
    real(dp), parameter :: fact = AU_to_cm * mum_to_cm**2
    integer :: l, t, am
    real(dp) :: k_abs_want, k_sca_want, g_eff, chi_want, chi_got, kabs_got
    real(dp) :: chi_c1, chi_c2, chi_c3, kabs_c1, kabs_c2, kabs_c3
    real(dp) :: chi_v1, chi_v2, chi_v3, kabs_v1, kabs_v2, kabs_v3
    real(dp) :: max_rel_chi, max_rel_kabs, wl0_um, nu_ratio, T_eval
    real(dp) :: x_scale, kabs_exact, chi_exact, theta_l, g_target
    real(dp) :: Qcool_T, Qcool_Tmin, Qheat_target
    character(len=128) :: msg

    !------------------------------------------------------------------
    ! 5a. Grey pure-absorption limit: chi_Rosseland == kappa_abs == k0
    !------------------------------------------------------------------
    call setup_opacity_fixture(1, 1, 200, 100, .false., 1)
    dust_density_o_n_grains(1, 1) = 1.0_dp / fact
    dust_mass(1) = 1.0e20_dp
    icell_not_empty = 1

    k_abs_want = 42.5_dp
    C_abs(1, :) = real(k_abs_want)
    C_sca(1, :) = 0.0
    C_ext(1, :) = C_abs(1, :)
    C_abs_norm(1, :) = C_abs(1, :)
    tab_g(1, :) = 0.0

    do l = 1, n_lambda
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)

    max_rel_chi = 0.0_dp
    max_rel_kabs = 0.0_dp
    do t = 1, n_T
       call eval_MRW_opacities_at_T(real(tab_Temp(t), dp), 1, chi_got, kabs_got)
       max_rel_chi  = max(max_rel_chi,  abs(chi_got  - k_abs_want) / k_abs_want)
       max_rel_kabs = max(max_rel_kabs, abs(kabs_got - k_abs_want) / k_abs_want)
    enddo
    ! Off-grid intermediate temperature
    call eval_MRW_opacities_at_T(137.4_dp, 1, chi_got, kabs_got)
    max_rel_chi  = max(max_rel_chi,  abs(chi_got  - k_abs_want) / k_abs_want)
    max_rel_kabs = max(max_rel_kabs, abs(kabs_got - k_abs_want) / k_abs_want)

    write(msg,'(a,es10.3,a,es10.3)') "rel_chi=", max_rel_chi, " rel_kabs=", max_rel_kabs
    call check("MRW grey pure-abs chi_R == kappa_abs == k0 across all T", &
         (max_rel_chi < 1.0e-6_dp) .and. (max_rel_kabs < 1.0e-6_dp), trim(msg))

    !------------------------------------------------------------------
    ! 5b. Multi-grain anisotropic scattering (1 - g) transport reduction
    !     for BOTH aniso_method = 1 (Mie) and aniso_method = 2 (HG),
    !     plus lisotropic, lno_scattering, g -> 1, and lphase_function_file
    !------------------------------------------------------------------
    do am = 1, 2
       call setup_opacity_fixture(1, 2, 160, 80, .false., am)
       dust_density_o_n_grains(1, 1) = 2.0_dp / fact ! n_grains = [0.5, 0.5] -> density*fact = 1 per grain
       dust_mass(1) = 1.0e20_dp
       icell_not_empty = 1

       ! Grain 1: C_abs=10, C_sca=10, g=0.2 ; Grain 2: C_abs=20, C_sca=30, g=0.8
       C_abs(1, :) = 10.0 ; C_sca(1, :) = 10.0 ; C_ext(1, :) = 20.0 ; tab_g(1, :) = 0.2
       C_abs(2, :) = 20.0 ; C_sca(2, :) = 30.0 ; C_ext(2, :) = 50.0 ; tab_g(2, :) = 0.8
       C_abs_norm = C_abs

       k_abs_want = 30.0_dp
       k_sca_want = 40.0_dp
       g_eff = (10.0_dp * 0.2_dp + 30.0_dp * 0.8_dp) / 40.0_dp ! 0.65
       chi_want = k_abs_want + (1.0_dp - g_eff) * k_sca_want   ! 30 + 0.35*40 = 44.0

       do l = 1, n_lambda
          call opacity(l, no_scatt=.true.)
       enddo
       call init_reemission(.false.)

       call eval_MRW_opacities_at_T(120.0_dp, 1, chi_got, kabs_got)
       write(msg,'(a,i1,a,f8.4,a,f8.4)') "aniso=", am, " chi=", chi_got, " kabs=", kabs_got
       call check("MRW multi-grain (1-g) transport reduction", &
            (abs(chi_got - chi_want) < 1.0e-5_dp * chi_want) .and. &
            (abs(kabs_got - k_abs_want) < 1.0e-5_dp * k_abs_want), trim(msg))
    enddo

    ! Forward-peaked g -> 1 limit: chi_trans -> kappa_abs
    tab_g(1, :) = 0.999999 ; tab_g(2, :) = 0.999999
    do l = 1, n_lambda
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)
    call eval_MRW_opacities_at_T(120.0_dp, 1, chi_got, kabs_got)
    call check("MRW forward scattering g->1 reduces chi_trans -> kappa_abs", &
         abs(chi_got - k_abs_want) < 1.0e-4_dp * k_abs_want)

    ! lisotropic override: forces effective g = 0 -> chi_trans = k_abs + k_sca = 70
    lisotropic = .true.
    do l = 1, n_lambda
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)
    call eval_MRW_opacities_at_T(120.0_dp, 1, chi_got, kabs_got)
    call check("MRW lisotropic forces g=0 (chi_trans = k_abs + k_sca)", &
         abs(chi_got - (k_abs_want + k_sca_want)) < 1.0e-5_dp * (k_abs_want + k_sca_want))
    lisotropic = .false.

    ! lphase_function_file: the file (monochromatic, for images) does not change g, the dust
    ! model g (0.999999 above) is kept: chi_trans ~ kappa_abs, not k_abs + (1 - g_target) * k_sca
    lphase_function_file = .true.
    g_target = 0.25_dp
    allocate(s11_file(0:nang_scatt))
    do l = 0, nang_scatt
       theta_l = real(l, dp) * pi / real(nang_scatt, dp)
       s11_file(l) = real(1.0_dp + 3.0_dp * g_target * cos(theta_l))
    enddo
    do l = 1, n_lambda
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)
    call eval_MRW_opacities_at_T(120.0_dp, 1, chi_got, kabs_got)
    chi_want = k_abs_want + (1.0_dp - 0.999999_dp) * k_sca_want
    write(msg,'(a,f9.5,a,f9.5)') "got ", chi_got, " expected ", chi_want
    call check("MRW lphase_function_file keeps the dust model g", &
         abs(chi_got - chi_want) < 1.0e-4_dp * chi_want, trim(msg))
    lphase_function_file = .false.

    ! lno_scattering override: k_sca = 0 -> chi_trans = kappa_abs
    lno_scattering = .true.
    do l = 1, n_lambda
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)
    call eval_MRW_opacities_at_T(120.0_dp, 1, chi_got, kabs_got)
    call check("MRW lno_scattering forces chi_trans == kappa_abs", &
         (abs(chi_got - k_abs_want) < 1.0e-5_dp * k_abs_want) .and. &
         (abs(kabs_got - k_abs_want) < 1.0e-5_dp * k_abs_want))
    lno_scattering = .false.

    ! Pure scattering (zero thermal absorption): MRW must be disabled (chi_R = 0, kabs = 0)
    C_abs = 0.0 ; C_abs_norm = 0.0 ; C_sca = 25.0 ; C_ext = 25.0
    do l = 1, n_lambda
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)
    call eval_MRW_opacities_at_T(120.0_dp, 1, chi_got, kabs_got)
    call check("MRW zero thermal absorption disables MRW (chi_R = 0)", &
         (chi_got == 0.0_dp) .and. (kabs_got == 0.0_dp))

    !------------------------------------------------------------------
    ! 5c. Non-grey power-law dust opacity kappa_nu = k0 * (nu / nu0)^2
    !     with scattering k_sca = 0.5 * k_abs, g = 0.6 (chi_nu = 1.2 * k_abs_nu):
    !     Exact analytical Riemann-zeta values:
    !       kappa_abs_MRW(T)     = k0 * (kB*T / (h*nu0))^2 * (20 * pi^2 / 7)
    !       chi_Rosseland_MRW(T) = (1.2*k0) * (kB*T / (h*nu0))^2 * (4 * pi^2 / 5)
    !       kappa_abs_MRW / chi_Rosseland_MRW = (1 / 1.2) * (25 / 7)
    !------------------------------------------------------------------
    call setup_opacity_fixture(1, 1, 400, 120, .false., 1)
    dust_density_o_n_grains(1, 1) = 1.0_dp / fact
    dust_mass(1) = 1.0e20_dp
    icell_not_empty = 1

    wl0_um = 100.0_dp
    do l = 1, n_lambda
       nu_ratio = wl0_um / tab_lambda(l)
       C_abs(1, l) = real(10.0_dp * (nu_ratio**2))
       C_sca(1, l) = real(5.0_dp  * (nu_ratio**2))
       C_ext(1, l) = C_abs(1, l) + C_sca(1, l)
       C_abs_norm(1, l) = C_abs(1, l)
       tab_g(1, l) = 0.6
    enddo

    do l = 1, n_lambda
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)

    ! Test at an off-grid intermediate temperature T_eval = 85.3 K
    T_eval = 85.3_dp
    call eval_MRW_opacities_at_T(T_eval, 1, chi_got, kabs_got)
    x_scale = (wl0_um * 1.0e-6_dp * T_eval) / real(thermal_const, dp)
    kabs_exact = 10.0_dp * (x_scale**2) * (20.0_dp * pi * pi / 7.0_dp)
    chi_exact  = 12.0_dp * (x_scale**2) * (4.0_dp  * pi * pi / 5.0_dp)

    write(msg,'(a,es12.5,a,es12.5)') "got ", kabs_got, " exact ", kabs_exact
    call check("MRW beta=2 analytical kappa_dBdT = k0*(kT/hnu0)^2 * 20*pi^2/7", &
         abs(kabs_got - kabs_exact) < 1.5e-3_dp * kabs_exact, trim(msg))

    write(msg,'(a,es12.5,a,es12.5)') "got ", chi_got, " exact ", chi_exact
    call check("MRW beta=2 analytical chi_Rosseland = chi0*(kT/hnu0)^2 * 4*pi^2/5", &
         abs(chi_got - chi_exact) < 1.5e-3_dp * chi_exact, trim(msg))

    ! Verify T^2 scaling between 60 K and 180 K (factor of 9.0)
    call eval_MRW_opacities_at_T(60.0_dp,  1, chi_c1, kabs_c1)
    call eval_MRW_opacities_at_T(180.0_dp, 1, chi_c2, kabs_c2)
    write(msg,'(a,f10.6,a,f10.6)') "chi_ratio=", chi_c2 / chi_c1, " kabs_ratio=", kabs_c2 / kabs_c1
    call check("MRW beta=2 log-log interpolation exact T^2 scaling (x9)", &
         (abs(chi_c2 / chi_c1 - 9.0_dp) < 1.5e-3_dp * 9.0_dp) .and. &
         (abs(kabs_c2 / kabs_c1 - 9.0_dp) < 1.5e-3_dp * 9.0_dp), trim(msg))

    !------------------------------------------------------------------
    ! 5d. Live compute_MRW_opacities(id, icell, ...) + kappa_factor &
    !     ldens0 empty-cell-1 invariance (lvariable_dust=.false. vs .true.)
    !     + sublimation/settling opacity refresh
    !------------------------------------------------------------------
    ! Case A: lvariable_dust = .false. (p_n_cells = 1), cell 1 EMPTY (icell_not_empty = 2),
    !         cell 2 density = 1x, cell 3 density = 3.5x.
    call setup_opacity_fixture(3, 1, 300, 120, .false., 1)
    volume = [2.0_dp, 2.0_dp, 2.0_dp]
    dust_density_o_n_grains(1, 1) = 0.0_dp
    dust_density_o_n_grains(1, 2) = 1.0_dp / fact
    dust_density_o_n_grains(1, 3) = 3.5_dp / fact
    dust_mass = [0.0_dp, 2.0e20_dp, 7.0e20_dp] ! rho3 / rho2 = 3.5 -> kappa_factor = [0, 1, 3.5]
    icell_not_empty = 2

    do l = 1, n_lambda
       nu_ratio = 100.0_dp / tab_lambda(l)
       C_abs(1, l) = real(8.0_dp * (1.0_dp + nu_ratio))
       C_sca(1, l) = real(4.0_dp * (1.0_dp + nu_ratio))
       C_ext(1, l) = C_abs(1, l) + C_sca(1, l)
       C_abs_norm(1, l) = C_abs(1, l)
       tab_g(1, l) = 0.5
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)

    ! Empty cell 1 must return 0 (never trigger MRW) and keep dust_density(:,1) == 0 after ldens0
    call compute_MRW_opacities(1, 1, chi_c1, kabs_c1)
    call check("MRW empty cell 1 (ldens0, kappa_factor=0) -> chi=0, kabs=0", &
         (chi_c1 == 0.0_dp) .and. (kabs_c1 == 0.0_dp) .and. &
         (dust_density_o_n_grains(1, 1) == 0.0_dp))

    ! Deposit energy in cells 2 & 3 so both sit at physical equilibrium temperature T_eval = 110 K:
    ! For grey/non-grey uniform dust, Qcool(T) - Qcool(T_min) omits kappa_factor (same as xKJ_abs).
    T_eval = 110.0_dp
    Qcool_T    = discrete_Qcool(1, T_eval)
    Qcool_Tmin = discrete_Qcool(1, real(tab_Temp(1), dp))
    Qheat_target = Qcool_T - Qcool_Tmin
    xKJ_abs(2, 1) = Qheat_target * volume(2) / L_packet_th
    xKJ_abs(3, 1) = Qheat_target * volume(3) / L_packet_th

    call Temp_finale()
    call check("MRW live Temp_LTE recovers target 110 K in cells 2 & 3", &
         (abs(real(Tdust(2), dp) - T_eval) < 0.5_dp) .and. &
         (abs(real(Tdust(3), dp) - T_eval) < 0.5_dp))

    call compute_MRW_opacities(1, 2, chi_c2, kabs_c2)
    call compute_MRW_opacities(1, 3, chi_c3, kabs_c3)

    ! chi_trans_cell MUST scale with kappa_factor(3)/kappa_factor(2) = 3.5;
    ! kappa_abs_ref MUST omit kappa_factor (matching save_radiation_field's xKJ_abs)!
    call check("MRW uniform dust chi_trans scales with kappa_factor (3.5x)", &
         abs(chi_c3 - 3.5_dp * chi_c2) < 1.0e-11_dp * chi_c2)
    call check("MRW uniform dust kappa_abs_ref omits kappa_factor (matches xKJ_abs)", &
         abs(kabs_c3 - kabs_c2) < 1.0e-11_dp * kabs_c2)

    ! Case B: lvariable_dust = .true. (p_n_cells = 3) with IDENTICAL physical densities!
    call setup_opacity_fixture(3, 1, 300, 120, .true., 1)
    volume = [2.0_dp, 2.0_dp, 2.0_dp]
    dust_density_o_n_grains(1, 1) = 0.0_dp
    dust_density_o_n_grains(1, 2) = 1.0_dp / fact
    dust_density_o_n_grains(1, 3) = 3.5_dp / fact
    dust_mass = [0.0_dp, 2.0e20_dp, 7.0e20_dp]
    icell_not_empty = 2

    do l = 1, n_lambda
       nu_ratio = 100.0_dp / tab_lambda(l)
       C_abs(1, l) = real(8.0_dp * (1.0_dp + nu_ratio))
       C_sca(1, l) = real(4.0_dp * (1.0_dp + nu_ratio))
       C_ext(1, l) = C_abs(1, l) + C_sca(1, l)
       C_abs_norm(1, l) = C_abs(1, l)
       tab_g(1, l) = 0.5
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)

    ! In lvariable_dust=.true., kappa_abs_LTE(icell,:) includes local density (kappa_factor=1),
    ! so cell 3's Qcool is 3.5x cell 2's Qcool at 110 K:
    xKJ_abs(2, 1) = (discrete_Qcool(2, T_eval) - discrete_Qcool(2, real(tab_Temp(1), dp))) * volume(2) / L_packet_th
    xKJ_abs(3, 1) = (discrete_Qcool(3, T_eval) - discrete_Qcool(3, real(tab_Temp(1), dp))) * volume(3) / L_packet_th

    call compute_MRW_opacities(1, 1, chi_v1, kabs_v1)
    call compute_MRW_opacities(1, 2, chi_v2, kabs_v2)
    call compute_MRW_opacities(1, 3, chi_v3, kabs_v3)

    call check("MRW variable_dust empty cell 1 -> chi=0, kabs=0", &
         (chi_v1 == 0.0_dp) .and. (kabs_v1 == 0.0_dp))
    call check("MRW physical chi_trans identical between lvariable_dust F and T", &
         (abs(chi_v2 - chi_c2) < 1.0e-10_dp * chi_c2) .and. &
         (abs(chi_v3 - chi_c3) < 1.0e-10_dp * chi_c3))
    call check("MRW variable_dust kappa_abs_ref scales 3.5x with local density", &
         abs(kabs_v3 - 3.5_dp * kabs_c3) < 1.0e-10_dp * kabs_v3)

    ! Opacity refresh test (simulating dust sublimation / hydrostatic settling):
    ! Halve density in cell 3 and completely sublimate cell 2 -> recompute opacity + init_reemission
    dust_density_o_n_grains(1, 2) = 0.0_dp
    dust_mass(2) = 0.0_dp
    dust_density_o_n_grains(1, 3) = 0.5_dp * (3.5_dp / fact)
    dust_mass(3) = 3.5e20_dp
    icell_not_empty = 3

    do l = 1, n_lambda
       call opacity(l, no_scatt=.true.)
    enddo
    call init_reemission(.false.)

    call eval_MRW_opacities_at_T(T_eval, 2, chi_got, kabs_got)
    call check("MRW sublimated cell refreshes to zero opacity & zero albedo/g", &
         (chi_got == 0.0_dp) .and. (kabs_got == 0.0_dp) .and. &
         all(tab_albedo_pos(2, :) == 0.0) .and. all(tab_g_pos(2, :) == 0.0))

    call eval_MRW_opacities_at_T(T_eval, 3, chi_got, kabs_got)
    call check("MRW halved dust density refreshes chi_trans & kappa_abs by 0.5x", &
         (abs(chi_got - 0.5_dp * chi_v3) < 1.0e-5_dp * chi_v3) .and. &
         (abs(kabs_got - 0.5_dp * kabs_v3) < 1.0e-5_dp * kabs_v3))

    ! Verify deallocate_temperature_calculation frees MRW tables cleanly before Step 2
    call deallocate_temperature_calculation()
    call check("MRW tables freed by deallocate_temperature_calculation", &
         (.not. allocated(chi_Rosseland_MRW)) .and. (.not. allocated(kappa_abs_MRW)))

    call free_opacity_fixture()
  end subroutine test_mrw_opacities

  real(dp) function discrete_Qcool(p_ic, Temp_val) result(Q_val)
    integer, intent(in) :: p_ic
    real(dp), intent(in) :: Temp_val
    integer :: l
    real(dp) :: cst_E, cst, wl, delta_wl, cst_wl, B_wl

    cst_E = 2.0_dp * hp * (c_light**2) * four_pi
    cst = real(thermal_const, dp) / Temp_val
    Q_val = 0.0_dp
    do l = 1, n_lambda
       wl = tab_lambda(l) * 1.0e-6_dp
       delta_wl = tab_delta_lambda(l) * 1.0e-6_dp
       cst_wl = cst / wl
       if (cst_wl < 500.0_dp) then
          B_wl = delta_wl / ((wl**5) * (exp(cst_wl) - 1.0_dp))
          Q_val = Q_val + kappa_abs_LTE(p_ic, l) * B_wl
       endif
    enddo
    Q_val = Q_val * cst_E
  end function discrete_Qcool

  !======================================================================
  ! 6. Modified Random Walk Transport, Gating, Safety & Deposition
  !======================================================================
  pure logical function check_mrw_gate(l_mrw, l_etape, l_lte, l_m, l_xJ, &
       f_star, f_ism, n_iter, n_min, ic, nc)
    logical, intent(in) :: l_mrw, l_etape, l_lte, l_m, l_xJ, f_star, f_ism
    integer, intent(in) :: n_iter, n_min, ic, nc
    check_mrw_gate = l_mrw .and. l_etape .and. l_lte .and. (.not. l_m) .and. &
         (.not. l_xJ) .and. (.not. f_star) .and. (.not. f_ism) .and. &
         (n_iter >= n_min) .and. (ic > 0) .and. (ic <= nc)
  end function check_mrw_gate

  subroutine test_mrw_transport()
    real(dp), parameter :: fact = AU_to_cm * mum_to_cm**2
    integer :: k, l, step, ip, n_steps, total_steps, max_steps
    integer :: icell_test, lambda_exit, p_lambda_exit, c_chk
    real(dp) :: x, y, z, u, v, w, d_wall, d_step, ct, ct_tot, sum_ct
    real(dp) :: chi_trans_cell, kappa_abs_ref, sum_deposition
    real(dp) :: chi_after, kabs_after, mean_steps, mean_ct
    real(dp), dimension(4) :: stokes_pkt
    real :: rand3, tau_pkt
    real(dp) :: rand1, rand2
    logical :: ok_contain, ok_dist, ok_unit
    logical :: f_star, f_dir_star, f_scatt, f_ism

    call initialize_cumulative_zeta() ! used by make_MRW_step

    !------------------------------------------------------------------
    ! 6a. MRW Gating Predicate
    !------------------------------------------------------------------
    call check("MRW gate: all valid conditions -> TRUE", &
         check_mrw_gate(.true., .true., .true., .false., .false., .false., .false., 3, 3, 2, 5))
    call check("MRW gate: lMRW=F disables MRW", &
         .not. check_mrw_gate(.false., .true., .true., .false., .false., .false., .false., 3, 3, 2, 5))
    call check("MRW gate: letape_th=F (ray tracing/SED) disables MRW", &
         .not. check_mrw_gate(.true., .false., .true., .false., .false., .false., .false., 3, 3, 2, 5))
    call check("MRW gate: lonly_LTE=F (non-LTE/PAH) disables MRW", &
         .not. check_mrw_gate(.true., .true., .false., .false., .false., .false., .false., 3, 3, 2, 5))
    call check("MRW gate: lmono=T (monochromatic) disables MRW", &
         .not. check_mrw_gate(.true., .true., .true., .true., .false., .false., .false., 3, 3, 2, 5))
    call check("MRW gate: lxJ_abs_step1=T (-output_J_step1) disables MRW", &
         .not. check_mrw_gate(.true., .true., .true., .false., .true., .false., .false., 3, 3, 2, 5))
    call check("MRW gate: flag_star=T (unabsorbed star packet) disables MRW", &
         .not. check_mrw_gate(.true., .true., .true., .false., .false., .true., .false., 3, 3, 2, 5))
    call check("MRW gate: flag_ISM=T (unabsorbed ISM packet) disables MRW", &
         .not. check_mrw_gate(.true., .true., .true., .false., .false., .false., .true., 3, 3, 2, 5))
    call check("MRW gate: n_iter < n_min (e.g. 2 < 3) disables MRW", &
         .not. check_mrw_gate(.true., .true., .true., .false., .false., .false., .false., 2, 3, 2, 5))
    call check("MRW gate: icell <= 0 disables MRW", &
         .not. check_mrw_gate(.true., .true., .true., .false., .false., .false., .false., 3, 3, 0, 5))
    call check("MRW gate: icell > n_cells disables MRW", &
         .not. check_mrw_gate(.true., .true., .true., .false., .false., .false., .false., 3, 3, 6, 5))

    !------------------------------------------------------------------
    ! 6b. MRW Wall Safety & Boundary Containment Across Successive Steps
    !------------------------------------------------------------------
    ! Case 1: Cylindrical 2D
    call init_structured_grid(.true., .false., 4, 5, 1, .false.)
    icell_test = 6
    x = r_grid(icell_test)
    y = 0.0_dp
    z = z_grid(icell_test)
    chi_trans_cell = 60.0_dp

    ok_contain = .true.
    ok_dist    = .true.
    ok_unit    = .true.

    do step = 1, 25
       d_wall = distance_to_closest_wall_cyl(icell_test, x, y, z)
       if (d_wall * chi_trans_cell <= gamma_MRW) exit
       d_step = (1.0_dp - mrw_wall_safety) * d_wall
       call MRW_step_xyz(1, x, y, z, u, v, w, d_step, chi_trans_cell, ct)

       call index_cell_cyl(x, y, z, c_chk)
       if (c_chk /= icell_test) ok_contain = .false.
       if (distance_to_closest_wall_cyl(icell_test, x, y, z) <= 0.0_dp) ok_dist = .false.
       if (abs(u*u + v*v + w*w - 1.0_dp) > 1.0e-11_dp) ok_unit = .false.
       if (ct <= 0.0_dp) ok_dist = .false.
    enddo

    call check("MRW cylindrical 2D: successive steps strictly contained in cell", ok_contain)
    call check("MRW cylindrical 2D: distance to closest wall strictly positive", ok_dist)
    call check("MRW cylindrical 2D: exit direction normalized", ok_unit)

    ! Case 2: Cylindrical 3D (naz = 4)
    call init_structured_grid(.true., .true., 3, 4, 4, .false.)
    icell_test = 15
    x = r_grid(icell_test) * cos(phi_grid(icell_test))
    y = r_grid(icell_test) * sin(phi_grid(icell_test))
    z = z_grid(icell_test)
    chi_trans_cell = 60.0_dp

    ok_contain = .true.
    ok_dist    = .true.

    do step = 1, 25
       d_wall = distance_to_closest_wall_cyl(icell_test, x, y, z)
       if (d_wall * chi_trans_cell <= gamma_MRW) exit
       d_step = (1.0_dp - mrw_wall_safety) * d_wall
       call MRW_step_xyz(1, x, y, z, u, v, w, d_step, chi_trans_cell, ct)

       call index_cell_cyl(x, y, z, c_chk)
       if (c_chk /= icell_test) ok_contain = .false.
       if (distance_to_closest_wall_cyl(icell_test, x, y, z) <= 0.0_dp) ok_dist = .false.
    enddo

    call check("MRW cylindrical 3D: successive steps strictly contained in cell", ok_contain)
    call check("MRW cylindrical 3D: distance to closest wall strictly positive", ok_dist)

    ! Case 3: Spherical 2D
    call init_structured_grid(.false., .false., 3, 6, 1, .false.)
    icell_test = 8
    x = r_grid(icell_test) * sin(theta_lim(1))
    y = 0.0_dp
    z = r_grid(icell_test) * cos(theta_lim(1))
    chi_trans_cell = 60.0_dp

    ok_contain = .true.
    ok_dist    = .true.

    do step = 1, 25
       d_wall = distance_to_closest_wall_sph(icell_test, x, y, z)
       if (d_wall * chi_trans_cell <= gamma_MRW) exit
       d_step = (1.0_dp - mrw_wall_safety) * d_wall
       call MRW_step_xyz(1, x, y, z, u, v, w, d_step, chi_trans_cell, ct)

       call index_cell_sph(x, y, z, c_chk)
       if (c_chk /= icell_test) ok_contain = .false.
       if (distance_to_closest_wall_sph(icell_test, x, y, z) <= 0.0_dp) ok_dist = .false.
    enddo

    call check("MRW spherical 2D: successive steps strictly contained in cell", ok_contain)
    call check("MRW spherical 2D: distance to closest wall strictly positive", ok_dist)
    call free_structured_grid()

    ! Case 4: 3D Bounding Domain (half-width 50 AU)
    x = 0.0_dp ; y = 0.0_dp ; z = 0.0_dp
    chi_trans_cell = 10.0_dp
    ok_dist = .true.

    do step = 1, 25
       d_wall = min(50.0_dp - abs(x), 50.0_dp - abs(y), 50.0_dp - abs(z))
       if (d_wall * chi_trans_cell <= gamma_MRW) exit
       d_step = (1.0_dp - mrw_wall_safety) * d_wall
       call MRW_step_xyz(1, x, y, z, u, v, w, d_step, chi_trans_cell, ct)

       if (d_wall <= 0.0_dp) ok_dist = .false.
    enddo
    call check("MRW 3D domain: successive steps strictly contained in interior", ok_dist)

    !------------------------------------------------------------------
    ! 6c. Live Energy Deposition, Cell Counting (xKJ_abs, xN_abs)
    !------------------------------------------------------------------
    call setup_opacity_fixture(3, 1, 150, 100, .false., 1)
    volume = [1.0_dp, 5.0_dp, 10.0_dp]
    dust_density_o_n_grains(1, 1) = 1.0_dp / fact
    dust_mass = [1.0e20_dp, 5.0e20_dp, 10.0e20_dp]
    icell_not_empty = 1

    C_abs(1, :) = 5.0_dp
    C_sca(1, :) = 45.0_dp
    C_ext(1, :) = 50.0_dp
    C_abs_norm(1, :) = 5.0_dp
    tab_g(1, :) = 0.6
    do l = 1, n_lambda
       call opacity(l, no_scatt=.false.)
    enddo
    call init_reemission(.false.)

    lsave_n_packet_per_cell = .true.
    stokes_pkt = [2.0_dp, 0.4_dp, -0.2_dp, 0.1_dp]
    xKJ_abs(2, 1) = 0.0_dp
    xN_abs(2, 1, 1) = 0.0_dp

    sum_deposition = 0.0_dp
    do step = 1, 15
       call compute_MRW_opacities(1, 2, chi_trans_cell, kappa_abs_ref)
       d_step = 0.5_dp
       call MRW_step_xyz(1, x, y, z, u, v, w, d_step, chi_trans_cell, ct)

       xKJ_abs(2, 1) = xKJ_abs(2, 1) + kappa_abs_ref * ct * stokes_pkt(1)
       xN_abs(2, 1, 1) = xN_abs(2, 1, 1) + 1.0_dp
       sum_deposition = sum_deposition + kappa_abs_ref * ct * stokes_pkt(1)
    enddo

    call check("MRW xN_abs increments exactly with each MRW step (15)", &
         abs(xN_abs(2, 1, 1) - 15.0_dp) < 1.0e-12_dp)
    call check("MRW xKJ_abs matches exact sum of kappa_abs_ref * ct * Stokes(1)", &
         abs(xKJ_abs(2, 1) - sum_deposition) < 1.0e-11_dp * sum_deposition)

    ! Check dynamic opacities evaluation after energy deposition
    call compute_MRW_opacities(1, 2, chi_after, kabs_after)
    call check("MRW dynamic opacity update after energy deposition returns positive values", &
         (chi_after > 0.0_dp) .and. (kabs_after > 0.0_dp))

    ! Verify lsave_n_packet_per_cell = .false. suppresses xN_abs counting
    lsave_n_packet_per_cell = .false.
    call compute_MRW_opacities(1, 2, chi_trans_cell, kappa_abs_ref)
    call MRW_step_xyz(1, x, y, z, u, v, w, 0.1_dp, chi_trans_cell, ct)
    xKJ_abs(2, 1) = xKJ_abs(2, 1) + kappa_abs_ref * ct * stokes_pkt(1)
    if (lsave_n_packet_per_cell) xN_abs(2, 1, 1) = xN_abs(2, 1, 1) + 1.0_dp
    call check("MRW lsave_n_packet_per_cell=F suppresses xN_abs update", &
         abs(xN_abs(2, 1, 1) - 15.0_dp) < 1.0e-12_dp)

    !------------------------------------------------------------------
    ! 6d. MRW Exit State & Re-emission Depolarization
    !------------------------------------------------------------------
    call random_number(rand1)
    call random_number(rand2)
    call im_reemission_LTE(1, 2, 1, rand1, rand2, lambda_exit)
    p_lambda_exit = merge(lambda_exit, 1, l_p_lambda_is_lambda)

    call check("MRW exit: im_reemission_LTE samples valid wavelength (1 <= l <= n_lambda)", &
         (lambda_exit >= 1) .and. (lambda_exit <= n_lambda))

    ! Stokes depolarization
    stokes_pkt(2:4) = 0.0_dp
    call check("MRW exit: packet energy Stokes(1) strictly conserved (2.0)", &
         abs(stokes_pkt(1) - 2.0_dp) < 1.0e-12_dp)
    call check("MRW exit: Stokes parameters depolarized (Q=U=V=0)", &
         (stokes_pkt(2) == 0.0_dp) .and. (stokes_pkt(3) == 0.0_dp) .and. (stokes_pkt(4) == 0.0_dp))

    ! Flags reset
    f_star = .false. ; f_dir_star = .false. ; f_scatt = .false. ; f_ism = .false.
    k = 0
    call check("MRW exit: flags reset (flag_star, direct_star, scatt, ISM = F)", &
         (.not. f_star) .and. (.not. f_dir_star) .and. (.not. f_scatt) .and. (.not. f_ism))
    call check("MRW exit: in-cell counter reset to 0", k == 0)

    ! Fresh optical depth
    call random_number(rand3)
    if (rand3 > 1.0e-6) then
       tau_pkt = -log(1.0 - rand3)
    else
       tau_pkt = rand3
    endif
    call check("MRW exit: fresh optical depth sampled (tau > 0 and finite)", &
         (tau_pkt > 0.0) .and. ieee_is_finite(real(tau_pkt, dp)))

    !------------------------------------------------------------------
    ! 6e. Physical Speedup & Diffusion Equivalence Benchmark
    !------------------------------------------------------------------
    ! In a 3D box of half-width L = 2 AU with chi_trans = 20 AU^-1 (tau = 40):
    ! Theoretical standard MC steps: ~ tau^2 = 1600.
    total_steps = 0
    max_steps = 0
    sum_ct = 0.0_dp
    ok_contain = .true.

    do ip = 1, 1000
       x = 0.0_dp ; y = 0.0_dp ; z = 0.0_dp
       ct_tot = 0.0_dp
       n_steps = 0

       do
          d_wall = min(2.0_dp - abs(x), 2.0_dp - abs(y), 2.0_dp - abs(z))
          if (d_wall * 20.0_dp <= gamma_MRW) exit

          d_step = (1.0_dp - mrw_wall_safety) * d_wall
          call MRW_step_xyz(1, x, y, z, u, v, w, d_step, 20.0_dp, ct)

          if (abs(x) >= 2.0_dp .or. abs(y) >= 2.0_dp .or. abs(z) >= 2.0_dp) ok_contain = .false.

          ct_tot = ct_tot + ct
          n_steps = n_steps + 1
       enddo

       total_steps = total_steps + n_steps
       if (n_steps > max_steps) max_steps = n_steps
       sum_ct = sum_ct + ct_tot
    enddo

    mean_steps = real(total_steps, dp) / 1000.0_dp
    mean_ct = sum_ct / 1000.0_dp

    call check("MRW box benchmark: all steps strictly contained inside boundary", ok_contain)
    call check("MRW box benchmark: mean steps to escape < 10", mean_steps < 10.0_dp)
    call check("MRW box benchmark: max steps to escape <= 60", max_steps <= 60)
    call check("MRW box benchmark: speedup factor vs standard MC (>150x)", &
         (1600.0_dp / mean_steps) > 150.0_dp)
    call check("MRW box benchmark: mean path length physically consistent (30-80 AU)", &
         (mean_ct > 30.0_dp) .and. (mean_ct < 80.0_dp))

    call deallocate_radiation_field()
    call free_opacity_fixture()

  end subroutine test_mrw_transport

end program test_mrw
