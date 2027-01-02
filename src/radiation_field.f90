module radiation_field

  use parameters
  use numa
  use mcfost_env
  use constants
  use dust_prop, only : kappa_abs_LTE, kappa_factor
  use messages
  use wavelengths
  use grains, only : C_abs, C_sca, tab_g, M_grain, n_grains_tot, r_grain, dust_pop

  implicit none

  public :: J0, xJ_abs, xN_abs, xKJ_abs, E0
  public :: Flambda_acc, save_radiation_pressure_walk, Cpr_Frad, m_Frad, n_Frad_bins, init_radiation_pressure, &
       a_Frad_bins, allocate_radiation_pressure, radiation_acceleration
  public :: save_radiation_field, allocate_radiation_field_step1, allocate_radiation_field_step2, &
       deallocate_radiation_field, reset_radiation_field

  private

  ! for storing the cells traversed by the photon
  ! cumulative path length in the cell
  real(kind=dp), dimension(:,:), allocatable :: xKJ_abs ! n_cells, id
  ! xJabs represents J_lambda in the lambda bin (log bin): xJabs varies as lambda.F_lambda
  real(kind=dp), dimension(:,:,:), allocatable :: xJ_abs ! n_cells, n_lambda, nb_proc
  real, dimension(:,:,:), allocatable :: xN_abs ! n_cells, n_lambda, nb_proc, for ProDiMo

  ! Initial energy and radiation field
  real(kind=dp), dimension(:), allocatable :: E0 ! n_cells
  real(kind=dp), dimension(:,:), allocatable :: J0 !n_cells, n_lambda, n_rad, nz, n_az

  ! Radiation pressure (-radiation_pressure): path-length estimator of the radiation flux vector,
  ! per wavelength, shared by the threads (atomic updates: no per-thread copy of a 3 x n_lambda x n_cells array).
  ! The force on each bin (grain size) is sum_lambda C_pr x flux, with C_pr = C_abs + (1-g) C_sca, done at output
  ! Components: (R, phi, z) on the cylindrical and spherical grids, (x, y, z) on Voronoi meshes
  integer :: n_Frad_bins = 0
  real(kind=dp), dimension(:,:,:), allocatable :: Flambda_acc ! 3, n_lambda, n_cells: length x energy x direction
  real(kind=dp), dimension(:,:), allocatable :: Cpr_Frad ! n_lambda, n_Frad_bins [m^2]
  real(kind=dp), dimension(:), allocatable :: m_Frad ! n_Frad_bins, grain mass [kg]
  ! Sizes of the bins [mum] when they are not the grain sizes: phantom dust types (set by SPH_to_Voronoi,
  ! sizes after the porosity and fluffyness adjustments); not allocated: one bin per grain size
  real(kind=dp), dimension(:), allocatable :: a_Frad_bins

contains

subroutine save_radiation_field(id,lambda,p_lambda,icell, Stokes, l,  x0,y0,z0, x1,y1,z1, u,v, w, flag_star, flag_direct_star)

  use dust_ray_tracing, only : calc_xI_scatt, calc_xI_scatt_pola, n_az_rt, n_phi_I, n_theta_I, I_spec_star, I_spec

  integer, intent(in) :: id,lambda,p_lambda
  integer, intent(in), target :: icell
  integer, pointer :: p_icell
  real(kind=dp), dimension(4), intent(in) :: Stokes
  real(kind=dp) :: l, x0,y0,z0, x1,y1,z1, u,v,w
  logical, intent(in) :: flag_star, flag_direct_star

  real(kind=dp) :: xm,ym,zm, phi_pos, phi_vol
  integer :: psup, phi_I, theta_I, phi_k


  if (lvariable_dust) then
     p_icell => icell
  else
     p_icell => icell1
  endif

  if (letape_th) then
     if (lRE_LTE) xKJ_abs(icell,id) = xKJ_abs(icell,id) + kappa_abs_LTE(p_icell,lambda) * l * Stokes(1) ! kappa_factor(icell) is not included here
     if (lxJ_abs_step1) xJ_abs(icell,lambda,id) = xJ_abs(icell,lambda,id) + l * Stokes(1)
     if (lsave_n_packet_per_cell) xN_abs(icell,1,id) = xN_abs(icell,1,id) + 1.0 ! We do not store the wl dependence
     if (lradiation_pressure) call save_radiation_pressure(lambda,icell, l, Stokes(1), x0,y0,z0, u,v,w)
  else
     if (lxJ_abs) then ! loutput_UV_field .or. loutput_J .or. lprodimo
        xJ_abs(icell,lambda,id) = xJ_abs(icell,lambda,id) + l * Stokes(1)
        ! For statistics: number of packets contributing to specific intensity
        if (lProDiMo) xN_abs(icell,lambda,id) = xN_abs(icell,lambda,id) + 1.0
     endif ! lProDiMo

     if (lscatt_ray_tracing1) then
        xm = 0.5_dp * (x0 + x1)
        ym = 0.5_dp * (y0 + y1)
        zm = 0.5_dp * (z0 + z1)

        if (l3D) then ! phik & psup=1 in 3D
           phi_k = 1
           psup = 1
        else
           phi_pos = atan2(xm,ym)
           phi_k = floor(  modulo(phi_pos, two_pi) / two_pi * n_az_rt ) + 1
           if (phi_k > n_az_rt) phi_k=n_az_rt

           if (zm > 0.0_dp) then
              psup = 1
           else
              psup = 2
           endif
        endif

        if (lsepar_pola) then
           call calc_xI_scatt_pola(id,lambda,p_lambda,icell,phi_k,psup,l,Stokes(:),flag_star)
        else
           ! slows down the SED calculation by a factor of 5
           ! factor limitant
           call calc_xI_scatt(id,lambda,p_lambda,icell,phi_k,psup,l,Stokes(1),flag_star)
        endif

     else if (lscatt_ray_tracing2) then ! only 2D
        if (flag_direct_star) then
           I_spec_star(icell,id) = I_spec_star(icell,id) + l * Stokes(1)
        else
           xm = 0.5_dp * (x0 + x1)
           ym = 0.5_dp * (y0 + y1)
           zm = 0.5_dp * (z0 + z1)
           phi_pos = atan2(xm,ym)

           phi_vol = atan2(-u,-v) + two_pi ! two_pi ensures phi_vol > phi_pos

           !  if (l_sym_ima) then
           !     delta_phi = modulo(phi_vol - phi_pos, two_pi)
           !     if (delta_phi > pi) delta_phi = two_pi - delta_phi
           !     phi_I =  nint( delta_phi  / pi * (n_phi_I -1) ) + 1
           !     if (phi_I > n_phi_I) phi_I = n_phi_I
           !  else
           phi_I =  floor( modulo(phi_vol - phi_pos, two_pi) / two_pi * n_phi_I ) + 1
           if (phi_I > n_phi_I) phi_I = 1
           !  endif

           if (zm > 0.0_dp) then
              theta_I = floor(0.5_dp*( w + 1.0_dp) * n_theta_I) + 1
           else
              theta_I = floor(0.5_dp*(-w + 1.0_dp) * n_theta_I) + 1
           endif
           if (theta_I > n_theta_I) theta_I = n_theta_I

           I_spec(1:n_Stokes,theta_I,phi_I,icell,id) = I_spec(1:n_Stokes,theta_I,phi_I,icell,id) + l * Stokes(1:n_Stokes)

           if (lsepar_contrib) then
              if (flag_star) then
                 I_spec(n_Stokes+2,theta_I,phi_I,icell,id) = I_spec(n_Stokes+2,theta_I,phi_I,icell,id) + l * Stokes(1)
              else
                 I_spec(n_Stokes+4,theta_I,phi_I,icell,id) = I_spec(n_Stokes+4,theta_I,phi_I,icell,id) + l * Stokes(1)
              endif
           endif ! lsepar_contrib

        endif ! flag_direct_star
     endif !lscatt_ray_tracing
  endif !letape_th

  return

end subroutine save_radiation_field

!*************************************************************************************

subroutine save_radiation_pressure(lambda,icell, l, E, x0,y0,z0, u,v,w)
  ! Flux vector of the path segment (length x energy x direction), per wavelength.
  ! l: path in the cell with dust, from (x0,y0,z0) (no empty part before it on the cylindrical and
  ! spherical grids), up to the interaction point or the cell exit

  integer, intent(in) :: lambda, icell
  real(kind=dp), intent(in) :: l, E, x0,y0,z0, u,v,w

  real(kind=dp) :: dir(3)
  integer :: k

  if (lVoronoi) then
     dir(1) = l*u ; dir(2) = l*v ; dir(3) = l*w
  else
     call path_integral_basis(x0,y0,z0, x0+l*u,y0+l*v,z0+l*w, dir)
  endif
  dir(:) = E * dir(:)

  do k=1, 3
     !$omp atomic
     Flambda_acc(k,lambda,icell) = Flambda_acc(k,lambda,icell) + dir(k)
  enddo

  return

end subroutine save_radiation_pressure

!*************************************************************************************

subroutine save_radiation_pressure_walk(icell, E, x0,y0,z0, x1,y1,z1, w_lambda)
  ! Modified random walk: the sum of (length x direction) over the paths of the walk is the
  ! displacement (x1 - x0), exactly. Over a visit of the cell, walks and explicit segments add up
  ! to (exit point - entry point), as for the explicit paths: the bolometric flux is unbiased.
  ! The R and z components (integrals of grad R and grad |z|) are exact for any path, the phi
  ! component is the one of the straight segment.
  ! The displacement is shared between the wavelengths with the weights of the diffusion flux,
  ! w_lambda (dB/dT / chi_tr, normalised, see MRW_flux_weights)

  integer, intent(in) :: icell
  real(kind=dp), intent(in) :: E, x0,y0,z0, x1,y1,z1
  real(kind=dp), dimension(n_lambda), intent(in) :: w_lambda

  real(kind=dp) :: dir(3)
  integer :: k, lambda

  if (lVoronoi) then
     dir(1) = x1 - x0 ; dir(2) = y1 - y0 ; dir(3) = z1 - z0
  else
     call path_integral_basis(x0,y0,z0, x1,y1,z1, dir)
  endif
  dir(:) = E * dir(:)

  do lambda=1, n_lambda
     if (w_lambda(lambda) <= 0.0_dp) cycle
     do k=1, 3
        !$omp atomic
        Flambda_acc(k,lambda,icell) = Flambda_acc(k,lambda,icell) + w_lambda(lambda) * dir(k)
     enddo
  enddo

  return

end subroutine save_radiation_pressure_walk

!*************************************************************************************

subroutine path_integral_basis(x0,y0,z0, x1,y1,z1, dir)
  ! Integrals of the local (R, phi, z) unit vectors along the straight segment from (x0,y0,z0) to
  ! (x1,y1,z1) [same unit as the positions], for the cylindrical and spherical grids. Summed over the
  ! paths in a cell, they give the volume integral of the flux components on the local basis:
  !   R   : int e_R . dr = R1 - R0 (e_R = grad R): exact, no curvature bias, odd under reversal
  !   phi : int e_phi . dr = int (x dy - y dx) / R = L [asinh(t/b)]_t0^t1 = L [ln(t + R)]_t0^t1 along the line,
  !         L = x e_y - y e_x (constant), b = |L|, t = x e_x + y e_y, e: horizontal direction
  !   z   : z1 - z0 in 3D; in 2D, the cell is mirrored in the midplane: int sign(z) dz = |z1| - |z0|
  !         (exact when the segment crosses the midplane)

  real(kind=dp), intent(in) :: x0,y0,z0, x1,y1,z1
  real(kind=dp), intent(out) :: dir(3)

  real(kind=dp) :: dx, dy, q, ex, ey, L, b, t0, t1, R0, R1, f0, f1

  R0 = sqrt(x0*x0 + y0*y0) ; R1 = sqrt(x1*x1 + y1*y1)
  dir(1) = R1 - R0

  ! phi: asinh(t/b) = ln((t + R)/b) with R = sqrt(b^2 + t^2): L ln((t1 + R1) / (t0 + R0)),
  ! t + R written b^2 / (R - t) for t < 0 (no cancellation)
  dx = x1 - x0 ; dy = y1 - y0
  q = sqrt(dx*dx + dy*dy)
  dir(2) = 0.0_dp
  if (q > tiny_dp) then
     ex = dx / q ; ey = dy / q
     L = x0 * ey - y0 * ex
     b = abs(L)
     t0 = x0 * ex + y0 * ey ; t1 = t0 + q
     ! b -> 0 (line through the axis): the integral tends to 0
     if (b > 1.0e-100_dp * max(abs(t0) + q, 1.0_dp)) then
        if (t0 >= 0.0_dp) then
           f0 = t0 + R0
        else
           f0 = b*b / (R0 - t0)
        endif
        if (t1 >= 0.0_dp) then
           f1 = t1 + R1
        else
           f1 = b*b / (R1 - t1)
        endif
        dir(2) = L * log(f1 / f0)
     endif
  endif

  if (l3D) then
     dir(3) = z1 - z0
  else
     dir(3) = abs(z1) - abs(z0)
  endif

  return

end subroutine path_integral_basis

!*************************************************************************************

subroutine init_radiation_pressure()
  ! Radiation pressure cross sections C_pr = C_abs + (1-g) C_sca and masses of the bins.
  ! One bin per grain size, or, for phantom models with dust types, one bin per dust type: C_pr and
  ! the mass are interpolated in log-log at the size of the dust type, between the grains of the
  ! first dust population. Outside the grain sizes, the efficiency Q_pr and the grain density of the
  ! nearest grain are kept (C_pr ~ a^2, m ~ a^3): bounded, approximate (warning).
  ! Called at the start of each temperature calculation, once the grain properties are known

  integer :: l, k, k1, k2, ke, lambda, alloc_status
  real(kind=dp) :: f, log_a

  if (.not.lradiation_pressure) return

  if (allocated(a_Frad_bins)) then
     n_Frad_bins = size(a_Frad_bins)
  else
     n_Frad_bins = n_grains_tot
  endif
  if (allocated(Cpr_Frad)) deallocate(Cpr_Frad, m_Frad)
  allocate(Cpr_Frad(n_lambda,n_Frad_bins), m_Frad(n_Frad_bins), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error Cpr_Frad')

  if (.not.allocated(a_Frad_bins)) then
     do lambda=1, n_lambda
        do l=1, n_Frad_bins
           Cpr_Frad(lambda,l) = Cpr(l,lambda) * 1.0e-12_dp ! mum^2 -> m^2
        enddo
     enddo
     do l=1, n_Frad_bins
        m_Frad(l) = M_grain(l) * 1.0e-3_dp ! g -> kg
     enddo
  else
     k1 = dust_pop(1)%ind_debut ; k2 = dust_pop(1)%ind_fin
     do l=1, n_Frad_bins
        if ((k2 == k1) .or. (r_grain(k2) <= r_grain(k1) * (1.0_dp + 1.0e-6_dp))) then
           ! a single grain size: its cross sections and mass are used for every dust type
           if (abs(a_Frad_bins(l) / r_grain(k1) - 1.0_dp) > 1.0e-3_dp) &
                call warning("radiation pressure: single grain size in the parameter file, used for every dust type")
           do lambda=1, n_lambda
              Cpr_Frad(lambda,l) = Cpr(k1,lambda) * 1.0e-12_dp
           enddo
           m_Frad(l) = M_grain(k1) * 1.0e-3_dp
           cycle
        endif
        if ((a_Frad_bins(l) < r_grain(k1)) .or. (a_Frad_bins(l) > r_grain(k2))) then
           write(*,*) "WARNING: radiation pressure: dust type", l, "of size", real(a_Frad_bins(l)), "mum"
           write(*,*) "is outside the grain sizes of the parameter file: Q_pr of the nearest grain size used"
           ke = merge(k1, k2, a_Frad_bins(l) < r_grain(k1))
           f = a_Frad_bins(l) / r_grain(ke)
           do lambda=1, n_lambda
              Cpr_Frad(lambda,l) = Cpr(ke,lambda) * f**2 * 1.0e-12_dp
           enddo
           m_Frad(l) = M_grain(ke) * f**3 * 1.0e-3_dp
           cycle
        endif
        log_a = log(a_Frad_bins(l))
        k = k1
        do while ((k < k2-1) .and. (r_grain(k+1) < a_Frad_bins(l)))
           k = k+1
        enddo
        f = (log_a - log(r_grain(k))) / (log(r_grain(k+1)) - log(r_grain(k)))
        do lambda=1, n_lambda
           Cpr_Frad(lambda,l) = exp(log(Cpr(k,lambda)) + f * (log(Cpr(k+1,lambda)) - log(Cpr(k,lambda)))) * 1.0e-12_dp
        enddo
        m_Frad(l) = exp(log(M_grain(k)) + f * (log(M_grain(k+1)) - log(M_grain(k)))) * 1.0e-3_dp
     enddo
  endif

  return

contains

  real(kind=dp) function Cpr(k,lambda)
    ! g = 0 with -isotropic, as in the transport (tab_g is not reset for all grain types)
    integer, intent(in) :: k, lambda
    real(kind=dp) :: g
    g = merge(0.0_dp, real(tab_g(k,lambda),kind=dp), lisotropic)
    Cpr = max(C_abs(k,lambda) + (1.0_dp - g) * C_sca(k,lambda), tiny_dp)
  end function Cpr

end subroutine init_radiation_pressure

!*************************************************************************************

subroutine allocate_radiation_pressure(Nc)
  ! Flux estimator per wavelength, shared by the threads (3 x n_lambda x Nc)

  integer, intent(in) :: Nc
  integer :: alloc_status

  if (allocated(Flambda_acc)) return
  allocate(Flambda_acc(3,n_lambda,Nc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error Flambda_acc')
  Flambda_acc = 0.0_dp

  return

end subroutine allocate_radiation_pressure

!*************************************************************************************

subroutine radiation_acceleration(icell, norm, acc)
  ! Radiation pressure acceleration [m.s-2] on the grains of each bin in cell icell,
  ! norm = L_packet_th / (volume(icell) x c) [SI, with the units of the estimator]:
  ! a = sum_lambda C_pr x (length x energy x direction) x norm / m

  integer, intent(in) :: icell
  real(kind=dp), intent(in) :: norm
  real(kind=dp), dimension(3,n_Frad_bins), intent(out) :: acc

  integer :: b

  acc = matmul(Flambda_acc(:,:,icell), Cpr_Frad) ! (3, n_lambda) x (n_lambda, n_Frad_bins)
  do b=1, n_Frad_bins
     acc(:,b) = acc(:,b) * (norm / m_Frad(b))
  enddo

  return

end subroutine radiation_acceleration

!*************************************************************************************

subroutine allocate_radiation_field_step1(Nc)

  integer, intent(in) :: Nc
  integer :: alloc_status

  if (lRE_LTE) then
     allocate(xKJ_abs(Nc,nb_proc), E0(Nc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error xKJ_abs')
     ! first touch in parallel: each thread's slice xKJ_abs(:,id) stays on its NUMA domain
     call first_touch_dp(xKJ_abs, size(xKJ_abs,kind=int64), 0.0_dp)
     call first_touch_dp(E0, size(E0,kind=int64), 0.0_dp)
  endif

  lxJ_abs = lProDiMo.or.lML.or.loutput_UV_field.or.loutput_J
  lxJ_abs_step1 = lRE_nLTE .or. lnRE .or. loutput_J_step1

  if (lxJ_abs_step1 .or. (lxJ_abs.and.lsed)) then
     allocate(xJ_abs(Nc,n_lambda,nb_proc), J0(Nc,n_lambda), stat=alloc_status) ! BIG array
     if (alloc_status > 0) call error('Allocation error xJ_abs')
     call first_touch_dp(xJ_abs, size(xJ_abs,kind=int64), 0.0_dp)
     call first_touch_dp(J0, size(J0,kind=int64), 0.0_dp)
  endif

  if (lradiation_pressure .and. ltemp) call allocate_radiation_pressure(Nc)

  ! In library mode, xN_abs is allocated (and sized) by mcfost2phantom itself, on the
  ! SPH particle count rather than Nc, so it must not be re-allocated here.
  if (lsave_n_packet_per_cell .and. .not. lmcfost_lib) then
     allocate(xN_abs(Nc,1,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error xN_abs')
     call first_touch_sp(xN_abs, size(xN_abs,kind=int64), 0.0)
  endif

  return

end subroutine allocate_radiation_field_step1

!*************************************************************************************

subroutine allocate_radiation_field_step2()

  integer :: alloc_status

  lxJ_abs = lProDiMo.or.lML.or.loutput_UV_field.or.loutput_J
  if (lxJ_abs) then
     allocate(xJ_abs(n_cells,n_lambda,nb_proc), J0(n_cells,n_lambda), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error xJ_abs in realloc_step2')
     xJ_abs = 0.0 ; J0 = 0.0
  endif


  return

end subroutine allocate_radiation_field_step2

!*************************************************************************************

subroutine deallocate_radiation_field()

  if (allocated(xKJ_abs)) deallocate(xKJ_abs,E0)
  if (allocated(xJ_abs)) deallocate(xJ_abs,J0)
  if (allocated(Flambda_acc)) deallocate(Flambda_acc)
  if (allocated(Cpr_Frad)) deallocate(Cpr_Frad,m_Frad)
  ! xN_abs is left alone in library mode: it is owned by mcfost2phantom and must
  ! survive across the repeated run_mcfost_phantom calls made from Phantom.
  ! In ProDiMo mode it is owned by setup_ProDiMo and used in step 2 : only clear
  ! the step-1 packet counts.
  if (allocated(xN_abs) .and. .not. lmcfost_lib) then
     if (lProDiMo) then
        xN_abs = 0.0
     else
        deallocate(xN_abs)
     endif
  endif

  return

end subroutine deallocate_radiation_field

!*************************************************************************************

subroutine reset_radiation_field()

  if (lRE_LTE) then
     xKJ_abs(:,:) = 0.0_dp
     E0 = 0.0_dp
  endif
  ! xJ_abs is also allocated for -output_J_step1 and ProDiMo / ML SEDs: reset whenever allocated
  if (allocated(xJ_abs)) then
     xJ_abs(:,:,:) = 0.0_dp
     J0 = 0.0_dp
  endif
  if (lsave_n_packet_per_cell) xN_abs(:,:,:) = 0.0_dp
  if (allocated(Flambda_acc)) Flambda_acc(:,:,:) = 0.0_dp

!  E_stars = 0.0 ; E_disk = 0.0 ; E_ISM = 0.0
!
!  frac_E_stars = 0.0 ; frac_E_disk = 0.0 ; E_totale = 0.0
!
!  star_spectrum_cumul = 0.0
!  star_spectrum = 0.0
!  spectre_emission_cumul = 0.0
!
!  prob_E_cell = 0.0
!
!  log_E_em = 0.0
!
!
!  kdB_dT_CDF = 0

  return

end subroutine reset_radiation_field

!**********************************************************************

end module radiation_field
