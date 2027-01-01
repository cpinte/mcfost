module radiation_field

  use parameters
  use numa
  use mcfost_env
  use constants
  use dust_prop, only : kappa_abs_LTE, kappa_factor
  use messages
  use wavelengths
  use grains, only : C_abs, C_sca, tab_g, M_grain, n_grains_tot

  implicit none

  public :: J0, xJ_abs, xN_abs, xKJ_abs, E0
  public :: Flambda_acc, save_radiation_pressure_walk, Cpr_Frad, m_Frad, n_Frad_bins, init_radiation_pressure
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
  real(kind=dp), dimension(:,:), allocatable :: Cpr_Frad ! n_Frad_bins, n_lambda [m^2]
  real(kind=dp), dimension(:), allocatable :: m_Frad ! n_Frad_bins, grain mass [kg]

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
     if (lradiation_pressure) call save_radiation_pressure(id,lambda,icell, l*Stokes(1), x0,y0,z0, x1,y1,z1, u,v,w)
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

subroutine save_radiation_pressure(id,lambda,icell, lE, x0,y0,z0, x1,y1,z1, u,v,w)
  ! Flux vector of the path segment (length x energy x direction), per wavelength

  integer, intent(in) :: id, lambda, icell
  real(kind=dp), intent(in) :: lE, x0,y0,z0, x1,y1,z1, u,v,w

  real(kind=dp) :: dir(3)
  integer :: k

  call flux_basis(x0,y0,z0, x1,y1,z1, u,v,w, dir)
  dir(:) = lE * dir(:)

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
  ! The displacement is shared between the wavelengths with the weights of the diffusion flux,
  ! w_lambda (dB/dT / chi_tr, normalised, see MRW_flux_weights)

  integer, intent(in) :: icell
  real(kind=dp), intent(in) :: E, x0,y0,z0, x1,y1,z1
  real(kind=dp), dimension(n_lambda), intent(in) :: w_lambda

  real(kind=dp) :: dir(3), dx, dy, dz
  integer :: k, lambda

  dx = x1 - x0 ; dy = y1 - y0 ; dz = z1 - z0
  call flux_basis(x0,y0,z0, x1,y1,z1, dx,dy,dz, dir)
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

subroutine flux_basis(x0,y0,z0, x1,y1,z1, u,v,w, dir)
  ! Vector (u,v,w) in the basis of the flux estimator: (x, y, z) on Voronoi meshes, local
  ! (R, phi, z) at the middle of the segment on the cylindrical and spherical grids; in 2D, the cell
  ! is mirrored in the midplane: z component counted away from the midplane (sign of z)

  real(kind=dp), intent(in) :: x0,y0,z0, x1,y1,z1, u,v,w
  real(kind=dp), intent(out) :: dir(3)

  real(kind=dp) :: xm, ym, zm, rm, cos_phi, sin_phi

  if (lVoronoi) then
     dir(1) = u ; dir(2) = v ; dir(3) = w
  else
     xm = 0.5_dp * (x0 + x1)
     ym = 0.5_dp * (y0 + y1)
     zm = 0.5_dp * (z0 + z1)
     rm = sqrt(xm*xm + ym*ym)
     if (rm > tiny_dp) then
        cos_phi = xm / rm ; sin_phi = ym / rm
     else
        cos_phi = 1.0_dp ; sin_phi = 0.0_dp
     endif
     dir(1) = u * cos_phi + v * sin_phi
     dir(2) = -u * sin_phi + v * cos_phi
     dir(3) = w
     if ((.not.l3D) .and. (zm < 0.0_dp)) dir(3) = -w
  endif

  return

end subroutine flux_basis

!*************************************************************************************

subroutine init_radiation_pressure()
  ! Radiation pressure cross sections and masses of the bins: one bin per grain size.
  ! Called at the start of each temperature calculation, once the grain properties are known

  integer :: l, lambda

  if (.not.lradiation_pressure) return
  do lambda=1, n_lambda
     do l=1, n_Frad_bins
        Cpr_Frad(l,lambda) = (C_abs(l,lambda) + (1.0_dp - tab_g(l,lambda)) * C_sca(l,lambda)) * 1.0e-12_dp ! mum^2 -> m^2
     enddo
  enddo
  do l=1, n_Frad_bins
     m_Frad(l) = M_grain(l) * 1.0e-3_dp ! g -> kg
  enddo

  return

end subroutine init_radiation_pressure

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

  if (lradiation_pressure) then
     n_Frad_bins = n_grains_tot
     allocate(Flambda_acc(3,n_lambda,Nc), Cpr_Frad(n_Frad_bins,n_lambda), m_Frad(n_Frad_bins), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error Flambda_acc')
     Flambda_acc = 0.0_dp ; Cpr_Frad = 0.0_dp ; m_Frad = 0.0_dp
  endif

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
  if (allocated(Flambda_acc)) deallocate(Flambda_acc,Cpr_Frad,m_Frad)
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
