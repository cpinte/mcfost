module dust_ray_tracing
  ! RT 1 : computes the specific intensity scattered in the desired directions. Preferred mode for SED and 3D.
  ! RT 2 : stores the specific intensity and its angular dependence. Preferred mode for 2D images.

  use parameters
  use constants
  use stars, only : E_stars
  use scattering
  use Temperature
  use cylindrical_grid
  use dust_prop
  !$ use omp_lib

  implicit none
  save

  real, dimension(:), allocatable :: tab_RT_incl, tab_RT_az
  real(kind=dp), dimension(:), allocatable :: tab_uv_rt, tab_w_rt
  real(kind=dp), dimension(:,:), allocatable :: tab_u_rt, tab_v_rt

  real(kind=dp), dimension(:,:), allocatable :: n_phot_envoyes

  ! Stores the radiation field for rt2
  integer ::  n_phi_I,  n_theta_I ! 15 et 9 ok avec 30 et 30 en mode SED
  ! For rt 2 : number of viewing angles in azimuth. TODO : compute automatically based on phase function + interpolation
  integer :: nang_ray_tracing, nang_ray_tracing_star

  ! rt1 : dimension of specific intensity array
  integer :: n_az_rt, n_theta_rt

  ! specific intensity
  real, dimension(:), allocatable :: J_th ! n_cells
  real, dimension(:,:,:,:,:,:), allocatable ::  xI_scatt ! 4, RT_n_incl * RT_n_az, n_cells, n_az_rt, n_theta_rt, ncpus
  real(kind=dp), dimension(:,:,:), allocatable ::  I_scatt ! 4, n_az_rt, 2

  ! RT method 1 : saving scattered specific intensity (SED + 3D image)
  ! todo: collapse the 2 dimension to save memory and stay under the 7-dimension limit

  integer, dimension(:,:,:), allocatable :: itheta_rt1 ! RT_n_incl,RT_n_az,nb_proc
  real(kind=dp), dimension(:,:,:), allocatable ::  sin_scatt_rt1 ! RT_n_incl,RT_n_az,nb_proc
  ! RT1 : (Q,U) blocks of the rotation matrices of the scattering towards each observer
  ! direction (Stokes_rotation_matrices), for the current packet direction
  real(kind=dp), dimension(:,:,:,:,:), allocatable ::  rop_rt1, rpo_rt1 ! 2,2,RT_n_incl,RT_n_az,nb_proc
  real(kind=dp), dimension(:,:,:,:,:), allocatable ::  eps_dust1 ! n_az_rt,n_theta_rt, N_type_flux, n_cells, n_eps

  ! RT method 2 : saving specific intensity (2D image)
  real, dimension(:,:,:,:,:), allocatable :: I_spec ! 4, n_theta_I, n_phi_I, n_cells, ncpus
  real, dimension(:,:), allocatable :: I_spec_star ! n_cells, ncpus

  ! Source function: single precision is OK here
  real, dimension(:,:,:,:), allocatable ::  I_sca2 ! n_type_flux, nang_ray_tracing, 2, n_cells
  real, dimension(:,:,:,:,:), allocatable ::  eps_dust2 ! n_type_flux, nang_ray_tracing, 0:1, n_cells, n_eps
  real, dimension(:,:,:,:,:), allocatable ::  eps_dust2_star ! n_Stokes, nang_ray_tracing_star, 0:1, n_cells, n_eps

  real, dimension(:,:,:), allocatable ::  cos_thet_ray_tracing, omega_ray_tracing ! nang_ray_tracing, 2 (+z et -z), nb_proc
  real, dimension(:,:,:), allocatable ::  cos_thet_ray_tracing_star, omega_ray_tracing_star ! nang_ray_tracing, 2 (+z et -z), nb_proc

  real, dimension(:,:,:,:,:,:,:), allocatable :: Stokes_ray_tracing ! n_lambda, nx, ny, RT_n_incl, RT_n_az, n_type_flux, ncpus
  real, dimension(:,:,:,:), allocatable :: star_position ! n_stars, RT_n_incl, RT_n_az, 2
  real, dimension(:,:,:), allocatable :: star_vr

  real, dimension(:,:,:,:,:,:), allocatable :: tau_surface_map ! nx, ny, RT_n_incl, RT_n_az, 3, ncpus
  real, dimension(:,:,:,:,:), allocatable :: tau_map ! nx, ny, RT_n_incl, RT_n_az, ncpus
  real, dimension(:,:,:), allocatable :: stars_map ! nx, ny, 4

  ! Slots of the source functions eps_dust1, eps_dust2 and eps_dust2_star (last dimension).
  ! Continuum images: a single slot, recomputed for each direction.
  ! Molecular lines (lmol_dust_scatt): one slot per direction and ray-traced transition,
  ! filled once per transition after its MC run (see mol_dust_scatt_slot).
  integer :: n_eps = 1, eps_slot = 1
  logical :: lmol_scatt_active = .false. ! scattered continuum in the line ray tracing
  integer, dimension(:), allocatable :: i_mol_scatt ! iTrans -> ray-traced transition index (0: none)
  integer :: ibin_mol_scatt = 1, iaz_mol_scatt = 1 ! direction of the line map being computed

  contains


integer function RT2d_to_RT1d(ibin, iaz)
  ! Combines the 2d RT direction indices into 1 index
  ! RT2d_to_RT1d is between 1 and RT_n_incl * RT_n_az

  integer, intent(in) :: ibin,iaz

  RT2d_to_RT1d = ibin + RT_n_incl * (iaz-1)

  return

end function RT2d_to_RT1d

!******************************************************************************

subroutine alloc_ray_tracing()
  ! Allocates arrays for ray-tracing
  ! C. Pinte
  ! 13/10/08

  integer :: alloc_status

  call alloc_scattering_ray_tracing()

  ! datacube images
  if (lsed.and.(RT_sed_method == 1)) then
      allocate(Stokes_ray_tracing(n_lambda,1,1,RT_n_incl,RT_n_az,N_type_flux,nb_proc), stars_map(1,1,1), stat=alloc_status)
  else
     allocate(Stokes_ray_tracing(n_lambda,npix_x,npix_y,RT_n_incl,RT_n_az,N_type_flux,nb_proc), stat=alloc_status)
     if (lsepar_pola.and.llimb_darkening)then
        allocate(stars_map(npix_x,npix_y,3), stat=alloc_status)
     else
        allocate(stars_map(npix_x,npix_y,1), stat=alloc_status)
     endif
  endif
  if (alloc_status > 0) call error('Allocation error Stokes_ray_tracing')
  Stokes_ray_tracing = 0.0 ; stars_map = 0.0

  if (ltau_surface) then
     allocate(tau_surface_map(npix_x,npix_y,RT_n_incl,RT_n_az,3,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error tau_surface_mao')
     tau_surface_map = 0.0
  endif

  if (ltau_map) then
     allocate(tau_map(npix_x,npix_y,RT_n_incl,RT_n_az,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error tau_map')
     tau_map = 0.0
  endif

  allocate(J_th(n_cells), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error J_th')
  J_th = 0.0_dp

  return

end subroutine alloc_ray_tracing

!***********************************************************

subroutine alloc_scattering_ray_tracing()
  ! Arrays of the scattered radiation field and source functions for ray-tracing (RT1 or
  ! RT2), without the images: also used for the scattered continuum of the molecular lines

  integer :: alloc_status
  real :: mem_size

  ! Ok, this is the trick which makes mcfost rt2 in 2D very fast
  ! in 2D, we save the scattered radiation field for various azimuth (as the cell is a ring) + 2 elevation directions (up & down)
  ! in 3D, each cell is already divided in azimuth, so there is no need to divide the radiation field in azymuth (it is too memory expensive anyway)

  ! Variables for rt1
  if (l3D) then
     n_az_rt = 1
     n_theta_rt = 1
  else
     n_az_rt = 45
     n_theta_rt = 2
  endif

  ! Variables for rt2
  ! n_phi_I and n_theta_I are the angular dimensions of the stored radiation field for rt2
  ! (multiple scattering), kept equal to nang_ray_tracing (17/11/10: works better)
  ! Default 15: memory of I_spec scales as rt2_n_angles^2 x n_cells x threads
  n_phi_I = rt2_n_angles
  n_theta_I = rt2_n_angles

  ! Number of angular directions were the the scattered radiation field will be calculated
  ! We use a higher direction for the stellar radiation field, as it the radiation field is directive and not 2 or 3D
  nang_ray_tracing = rt2_n_angles
  nang_ray_tracing_star = rt2_n_angles_star

  if (lisotropic) then
     n_phi_I = 1 ;
     n_theta_I = 1 ;
     nang_ray_tracing = 1 ;
  endif

  if (lscatt_ray_tracing1) then
     mem_size = (1.0*N_type_flux + 2) * RT_n_incl * RT_n_az * n_cells * n_az_rt * n_theta_rt * nb_proc * 4 / 1024.**3
     if (mem_size > 0.5) write(*,*) "Trying to allocate", mem_size, "GB for ray-tracing"

     allocate(xI_scatt(n_az_rt,n_theta_rt,N_type_flux,RT_n_incl*RT_n_az,n_cells,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error xI_scatt')
     xI_scatt = 0.0_dp

     allocate(I_scatt(n_az_rt,n_theta_rt,N_type_flux), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error I_scatt')
     I_scatt = 0.0_dp

     mem_size = 1.0 * n_az_rt * n_theta_rt * N_type_flux * n_cells * n_eps * 8 / 1024.**3
     if (mem_size > 0.5) write(*,*) "Trying to allocate", mem_size, "GB for the scattering source functions"
     allocate(eps_dust1(n_az_rt,n_theta_rt,N_type_flux,n_cells,n_eps), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error eps_dust1')
     eps_dust1 =0._dp

     allocate(itheta_rt1(RT_n_incl,RT_n_az,nb_proc), sin_scatt_rt1(RT_n_incl,RT_n_az,nb_proc), &
          rop_rt1(2,2,RT_n_incl,RT_n_az,nb_proc), rpo_rt1(2,2,RT_n_incl,RT_n_az,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error itheta_rt1')
     itheta_rt1 = 1
     sin_scatt_rt1 = 0.0
     rop_rt1 = 0.0_dp ; rpo_rt1 = 0.0_dp

  else !rt 2
     allocate(I_spec_star(n_cells,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error I_spec_star')
     I_spec_star = 0.0_dp

     mem_size = (1.0 * N_type_flux * nang_ray_tracing + n_Stokes * nang_ray_tracing_star) * 2 * n_cells * n_eps * 4 / 1024.**3
     if (mem_size > 0.5) write(*,*) "Trying to allocate", mem_size, "GB for the scattering source functions"
     allocate(eps_dust2(N_type_flux,nang_ray_tracing,0:1,n_cells,n_eps), &
          I_sca2(N_type_flux,nang_ray_tracing,0:1,n_cells), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error eps_dust2')
     eps_dust2 =0.0_dp ; I_sca2 = 0.0_dp ;


     allocate(eps_dust2_star(n_Stokes,nang_ray_tracing_star,0:1,n_cells,n_eps), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error eps_dust2_star')
     eps_dust2_star =0.0_dp


     allocate(cos_thet_ray_tracing(nang_ray_tracing,0:1,nb_proc), omega_ray_tracing(nang_ray_tracing,0:1,nb_proc),&
          stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error cos_thet_ray_tracing')
     cos_thet_ray_tracing = 0._dp
     omega_ray_tracing = 0._dp

     allocate(cos_thet_ray_tracing_star(nang_ray_tracing_star,0:1,nb_proc), &
          omega_ray_tracing_star(nang_ray_tracing_star,0:1,nb_proc),&
          stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error cos_thet_ray_tracing_star')
     cos_thet_ray_tracing_star = 0._dp
     omega_ray_tracing_star = 0._dp

     allocate(I_spec(N_type_flux,n_theta_I,n_phi_I,n_cells,nb_proc),stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error xI')
     I_spec = 0.0_dp
  endif !lscatt_ray_tracing1

  return

end subroutine alloc_scattering_ray_tracing

!***********************************************************

subroutine dealloc_scattering_ray_tracing()

  if (allocated(xI_scatt)) deallocate(xI_scatt)
  if (allocated(I_scatt)) deallocate(I_scatt)
  if (allocated(eps_dust1)) deallocate(eps_dust1)
  if (allocated(itheta_rt1)) deallocate(itheta_rt1)
  if (allocated(sin_scatt_rt1)) deallocate(sin_scatt_rt1)
  if (allocated(rop_rt1)) deallocate(rop_rt1)
  if (allocated(rpo_rt1)) deallocate(rpo_rt1)
  if (allocated(I_spec_star)) deallocate(I_spec_star)
  if (allocated(eps_dust2)) deallocate(eps_dust2)
  if (allocated(I_sca2)) deallocate(I_sca2)
  if (allocated(eps_dust2_star)) deallocate(eps_dust2_star)
  if (allocated(cos_thet_ray_tracing)) deallocate(cos_thet_ray_tracing, omega_ray_tracing)
  if (allocated(cos_thet_ray_tracing_star)) deallocate(cos_thet_ray_tracing_star, omega_ray_tracing_star)
  if (allocated(I_spec)) deallocate(I_spec)

end subroutine dealloc_scattering_ray_tracing

!***********************************************************

integer function mol_scatt_slot(ibin,iaz,iTrans)
  ! Slot of the source functions holding the scattered continuum of transition iTrans
  ! towards the direction (ibin,iaz) of a line map (0 if not computed)

  integer, intent(in) :: ibin, iaz, iTrans

  integer :: it

  mol_scatt_slot = 0
  if (.not.lmol_scatt_active) return
  it = i_mol_scatt(iTrans)
  if (it == 0) return
  if (lscatt_ray_tracing1) then
     mol_scatt_slot = RT2d_to_RT1d(ibin,iaz) + RT_n_incl*RT_n_az*(it-1)
  else ! RT2: azimuthal symmetry, the slot does not depend on iaz
     mol_scatt_slot = ibin + RT_n_incl*(it-1)
  endif

end function mol_scatt_slot

!***********************************************************

subroutine dealloc_ray_tracing()
  ! Deallocates arrays for ray-tracing
  ! C. Pinte
  ! 13/10/08

  if (allocated(Stokes_ray_tracing)) then
     deallocate(Stokes_ray_tracing,stars_map,J_th)

     if (lscatt_ray_tracing1) then
        deallocate(xI_scatt,I_scatt,eps_dust1,sin_scatt_rt1,rop_rt1,rpo_rt1)
     else
        deallocate(I_spec_star,eps_dust2, eps_dust2_star, I_sca2,cos_thet_ray_tracing,omega_ray_tracing,I_spec)
     endif
     deallocate(tab_RT_incl,tab_RT_az,tab_uv_rt,tab_u_rt,tab_v_rt,tab_w_rt)
  endif

  return

end subroutine dealloc_ray_tracing

!***********************************************************

subroutine init_directions_ray_tracing()
  ! Initialises the ray-tracing directions (inclinations)
  ! C. Pinte
  ! 09/09/08

  real(kind=dp) :: cos_min, cos_max
  integer :: ibin, iaz, alloc_status

  alloc_status = 0

  if (.not.allocated(tab_RT_incl)) then
     allocate(tab_RT_incl(RT_n_incl),tab_RT_az(RT_n_az), tab_uv_rt(RT_n_incl), &
          tab_u_rt(RT_n_incl,RT_n_az),tab_v_rt(RT_n_incl,RT_n_az),tab_w_rt(RT_n_incl))
  endif

  if (RT_n_incl==1) then
     tab_RT_incl(1) = RT_imin
  else
     cos_min = cos(RT_imin * deg_to_rad)
     cos_max = cos(RT_imax * deg_to_rad)

     if (lRT_i_centered) then
        do ibin=1, RT_n_incl
           tab_RT_incl(ibin) = acos(  cos_min + (real(ibin) -0.5)/real(RT_n_incl) * (cos_max - cos_min) ) / deg_to_rad
        enddo
     else
        do ibin=1, RT_n_incl
           tab_RT_incl(ibin) = acos(  cos_min + (real(ibin) - 1)/(real(RT_n_incl) -1) * (cos_max - cos_min) ) / deg_to_rad
        enddo
     endif
  endif

  if (RT_n_az==1) then
     tab_RT_az(1) = RT_az_min
  else
     do iaz=1, RT_n_az
        tab_RT_az(iaz) = (RT_az_min +  (real(iaz) - 1)/(real(RT_n_az) -1) * (RT_az_max - RT_az_min) )
     enddo
  endif


  do ibin=1, RT_n_incl
     ! 0 is replaced by epsilon because a reference axis is required
     ! for the various ray-tracing directions used in RT2
     if (abs(tab_RT_incl(ibin)) > 1e-20) then
        tab_uv_RT(ibin) = sin(tab_RT_incl(ibin) * deg_to_rad)
        tab_w_RT(ibin)  = cos(tab_RT_incl(ibin) * deg_to_rad)
     else
        tab_uv_RT(ibin) = sign(1e-20,  tab_RT_incl(ibin))
        tab_w_RT(ibin) = 1.0
     endif

     ! phi = 0 correspond a -v
     do iaz =1, RT_n_az
        tab_u_rt(ibin,iaz) =   tab_uv_rt(ibin) * sin(tab_RT_az(iaz)*deg_to_rad)
        tab_v_rt(ibin,iaz) =   - tab_uv_rt(ibin) * cos(tab_RT_az(iaz)*deg_to_rad)
     enddo
  enddo

  if (.not. allocated(star_position)) then
     allocate(star_position(n_stars,RT_n_incl,RT_n_az,2), star_vr(n_stars,RT_n_incl,RT_n_az), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error star_position')
  endif

  return

end subroutine init_directions_ray_tracing

!***********************************************************

subroutine angles_scatt_rt2(id,ibin,x,y,z,u,v,w,lstar)
  ! Computes the cosines of the scattering angles towards all directions
  ! used for ray-tracing.
  ! Also computes the rotation matrices for the Stokes vector.
  ! Fills the cos_thet_ray_tracing and omega_ray_tracing arrays.
  ! RT2
  ! C. Pinte
  ! 19/01/08

  ! NB: cos_thet_ray_tracing is no longer used for the multiply-scattered component
  ! since super-sampling was introduced

  integer, intent(in) :: id, ibin ! RT2 : the azimuth direction does not matter here
  real(kind=dp), intent(in) :: x,y,z, u, v, w  ! z is unused
  logical, intent(in) :: lstar
  real(kind=dp) :: uv0, w0, phi, phi_pos,u_ray_tracing,  v_ray_tracing, w_ray_tracing, prod1, prod2
  real(kind=dp) :: w2, v1pi, v1pj, v1pk, xnyp, costhet, theta, omega
  integer :: iscatt, direction, N

  ! Observer direction in reference frame
  uv0 = tab_uv_rt(ibin) ; w0 = tab_w_rt(ibin) ! epsilon needed here

  ! Compute azimuth angle phi at the current position
  phi_pos = modulo(atan2(x,y) + two_pi,two_pi)

  ! New orientation: ray-tracing directions are defined relative to the reference y-axis.
  ! We must account for the packet position
  ! by subtracting the azimuth angle of the packet position.

  if (lstar) then
     N = nang_ray_tracing_star
  else
     N = nang_ray_tracing
  endif

  ! Build the u,v,w direction arrays
  do iscatt=1, N
     ! if (l_sym_ima) then
     !    phi = pi * real(iscatt-1) / real(nang_ray_tracing-1) + pi
     ! else
     phi = two_pi * real(iscatt) / real(N)
     ! endif

     phi = phi - phi_pos

     u_ray_tracing = uv0 * sin(phi)
     v_ray_tracing = - uv0 * cos(phi)
     w_ray_tracing = w0

     prod1 = u_ray_tracing * u  + v_ray_tracing * v

     do direction=0,1
        if (direction==1) then
           w2 = w
        else
           w2 = -w
        endif

        prod2 = w_ray_tracing * w2
        if (lstar) then
           cos_thet_ray_tracing_star(iscatt,direction,id) =  prod1 + prod2
        else
           cos_thet_ray_tracing(iscatt,direction,id) =  prod1 + prod2
        endif

        if (lsepar_pola) then
           call rotation(u,v,w2,-u_ray_tracing,-v_ray_tracing,-w_ray_tracing,v1pi,v1pj,v1pk)

           xnyp = sqrt(v1pk*v1pk + v1pj*v1pj)
           if (xnyp < 1e-10) then
              xnyp = 0.0
              costhet = 1.0_dp ! omega=0
           else
              costhet = v1pj / xnyp
           endif

           ! Calculation of the angle between the normal and the z-axis (theta)
           theta = acos(costhet)
           if (theta >= pi) theta = 0.0

           !     The scattering plane is at +/- 90 deg from the normal.
           ! Must NOT be used in ray-tracing !!! Tested OK without it.
           !theta = theta  + half_pi

           !---- In the rotation matrices, the angle is omega = 2 * theta ----
           omega = 2.0_dp * theta ! To check: the minus corrected a sign bug found by Marshall (removed)
           !     The next if is needed because arccos only spans 0 to pi
           !     +/- distinguishes the sense of rotation
           if (v1pk < 0.0) omega = -1.0_dp * omega

           if (lstar) then
              omega_ray_tracing_star(iscatt,direction,id) = omega
           else
              omega_ray_tracing(iscatt,direction,id) = omega
           endif
        endif
     enddo ! direction
  enddo !iscatt

  return

end subroutine angles_scatt_rt2

!***********************************************************

subroutine angles_scatt_rt1(id,u,v,w)
  ! Computes the scattering angle(s) for RT1
  ! in a given scattering direction at one position.
  ! Called once per photon packet direction.
  !
  ! Returns:
  ! - itheta : index of the scattering angle
  ! - rop_rt1 and rpo_rt1, rotation matrices used by calc_xI_scatt_pola
  ! C. Pinte
  ! 13/09/09, initial version  19/01/08

  integer, intent(in) :: id
  real(kind=dp), intent(in) :: u, v, w

  real(kind=dp), dimension(4,4) :: ROP, RPO
  real :: cos_scatt
  integer :: k, ibin, iaz

  ! Observer direction in reference frame
  do ibin=1,RT_n_incl
     do iaz=1, RT_n_az
        cos_scatt = tab_u_rt(ibin,iaz) * u +  tab_v_rt(ibin,iaz) * v + tab_w_rt(ibin) * w
        cos_scatt = max(min(cos_scatt, 1.0), -1.0) ! rounding: acos and sqrt(1-cos**2) give NaN beyond 1

        k = nint(acos(cos_scatt) * real(nang_scatt)/pi) ! TODO : + 1 pour test
        if (k > nang_scatt) k = nang_scatt
        if (k < 1) k = 1
        itheta_rt1(ibin,iaz,id) = k
        sin_scatt_rt1(ibin,iaz,id) = sqrt(max(1.0 - cos_scatt**2, 0.0))

        if (lsepar_pola) then
           ! Scattering from the packet direction to the observer direction
           call Stokes_rotation_matrices(u,v,w, tab_u_rt(ibin,iaz),tab_v_rt(ibin,iaz),tab_w_rt(ibin), ROP, RPO)
           rop_rt1(:,:,ibin,iaz,id) = ROP(2:3,2:3)
           rpo_rt1(:,:,ibin,iaz,id) = RPO(2:3,2:3)
        endif ! lsepar_pola
     enddo ! iaz
  enddo ! ibin

  return

end subroutine angles_scatt_rt1

!***********************************************************

subroutine calc_xI_scatt(id,lambda,p_lambda,icell, phik,psup,l,stokes,flag_star)
  ! RT1
  ! Computes the Mueller matrices for a given scattering direction.
  ! Called for each traversed cell.
  ! Uses the results of angles_scatt_rt1.
  ! C. Pinte
  ! 13/09/09, initial version  19/01/08

  implicit none
  ! For each cell, stores the field scattered by a packet in the ray-tracing directions
  ! ibin and dir as a function of atan2(x,y): i.e. a packet only illuminates
  ! one azimuthal position on the ring rather than all positions,
  ! but the array size remains the same.
  ! For ray-tracing, interpolation between ray-tracing directions is no longer needed,
  ! but interpolation between positions in the disk is.

  real(kind=dp), intent(in) :: Stokes, l
  logical, intent(in) :: flag_star
  integer, intent(in) :: id, lambda, p_lambda, icell, phik, psup

  real(kind=dp) :: flux
  integer :: ibin, iaz, iRT, it, p_icell

  if (lvariable_dust) then
     p_icell = icell
  else
     p_icell = icell1
  endif

  do ibin = 1, RT_n_incl
     do iaz=1, RT_n_az
        it = itheta_rt1(ibin,iaz,id)
        flux = l * stokes * tab_s11_pos(it,p_icell,p_lambda) !* sin_scatt_rt1(ibin,id)

        iRT = RT2d_to_RT1d(ibin, iaz)
        xI_scatt(phik,psup,1,iRT,icell,id) =  xI_scatt(phik,psup,1,iRT,icell,id) + flux

        if (lsepar_contrib) then
           if (flag_star) then
              xI_scatt(phik,psup,n_Stokes+2,iRT,icell,id) =  xI_scatt(phik,psup,n_Stokes+2,iRT,icell,id) + flux
           else
              xI_scatt(phik,psup,n_Stokes+4,iRT,icell,id) =  xI_scatt(phik,psup,n_Stokes+4,iRT,icell,id) + flux
           endif
        endif
     enddo ! iaz
  enddo ! ibin

  return

end subroutine calc_xI_scatt

!***********************************************************

subroutine calc_xI_scatt_pola(id,lambda,p_lambda,icell,phik,psup,l,stokes,flag_star)
  ! RT1
  ! Computes the Mueller matrices for a given scattering direction (with polarisation).
  ! Called for each traversed cell.
  ! Uses the results of angles_scatt_rt1.
  ! C. Pinte
  ! 13/09/09, initial version  19/01/08
  ! TODO : update for 3D RT !

  implicit none

  real(kind=dp), dimension(4), intent(in) :: Stokes
  real(kind=dp), intent(in) :: l
  logical, intent(in) :: flag_star
  integer, intent(in) :: id, lambda, p_lambda, icell, phik, psup

  real(kind=dp), dimension(4) :: C, D, S
  real(kind=dp), dimension(4,4) ::  M
  real(kind=dp) :: flux
  real :: s11
  integer :: ibin, iaz, iRT, it, p_icell

  M = 0.0_dp

  if (lvariable_dust) then
     p_icell = icell
  else
     p_icell = icell1
  endif

  do ibin = 1, RT_n_incl
     do iaz = 1, RT_n_az
        ! Mueller matrix
        it = itheta_rt1(ibin,iaz,id)

        ! Mueller matrix, same convention as the Monte Carlo (get_Mueller_matrix_per_cell)
        s11 = tab_s11_pos(it,p_icell,p_lambda)
        M(1,1) = s11
        M(1,2) = s11 * tab_s12_o_s11_pos(it,p_icell,p_lambda) ; M(2,1) = M(1,2)
        M(2,2) = s11 * tab_s22_o_s11_pos(it,p_icell,p_lambda)
        M(3,3) = s11 * tab_s33_o_s11_pos(it,p_icell,p_lambda)
        M(4,4) = s11 * tab_s44_o_s11_pos(it,p_icell,p_lambda)
        M(3,4) = s11 * tab_s34_o_s11_pos(it,p_icell,p_lambda) ; M(4,3) = - M(3,4)

        ! S = RPO * M * ROP * Stokes (scatter_Stokes), without normalisation: the
        ! weight of the scattering towards the observer is s11 (and s12)
        C(1) = stokes(1) ; C(4) = stokes(4)
        C(2:3) = matmul(rop_rt1(:,:,ibin,iaz,id), stokes(2:3))
        D = matmul(M,C)
        S(1) = D(1) ; S(4) = D(4)
        S(2:3) = matmul(rpo_rt1(:,:,ibin,iaz,id), D(2:3))

        iRT = RT2d_to_RT1d(ibin, iaz)
        xI_scatt(phik,psup,1:4,iRT,icell,id) =  xI_scatt(phik,psup,1:4,iRT,icell,id) + l * S(:)

        if (lsepar_contrib) then
           flux = l * S(1)
           if (flag_star) then
              !n_Stokes+2 = 6
              xI_scatt(phik,psup,6,iRT,icell,id) =  xI_scatt(phik,psup,6,iRT,icell,id) + flux
           else
              !n_Stokes+4 = 8
              xI_scatt(phik,psup,8,iRT,icell,id) =  xI_scatt(phik,psup,8,iRT,icell,id) + flux
           endif
        endif
     enddo ! iaz
  enddo ! ibin

  return

end subroutine calc_xI_scatt_pola

!***********************************************************

subroutine init_dust_source_fct1(lambda,ibin,iaz)
  ! RT1

  implicit none

  integer, intent(in) :: lambda, ibin, iaz

  integer :: itype, iRT, ieps
  integer :: icell, p_icell
  real(kind=dp) :: factor, photon_energy, n_sent_photons, kappa_sca, kappa_ext

  ieps = eps_slot

  iRT = RT2d_to_RT1d(ibin, iaz)

  eps_dust1(:,:,:,:,ieps) = 0.0_dp

  ! Direct thermal emission contribution: J_th computed by calc_Jth, once per wavelength
  !unpolarized_Stokes = 0. ;   unpolarized_Stokes(1) = 1.

  ! TODO : the size of eps_dust1 is the limiting factor for compute time

  if (lmono0) then ! image
     photon_energy = (E_stars(lambda) + E_disk(lambda)) * tab_lambda(lambda) * 1.0e-6  / &
          (real(n_photons_loop)*real(n_photons_image) *  AU_to_cm * pi)
  else ! SED
     n_sent_photons = sum(n_phot_envoyes(lambda,:))
     photon_energy = (E_stars(lambda) + E_disk(lambda)) * tab_lambda(lambda) * 1.0e-6  / &
          (n_sent_photons *  AU_to_cm * pi) !lambda.F_lambda
  endif

  !write(*,*) "TATA", lambda, kappa(1,lambda), tab_albedo_pos(1,lambda)

  ! Scattered specific intensity
  !$omp parallel &
  !$omp default(none) &
  !$omp private(icell,p_icell,factor,kappa_sca,kappa_ext,itype,I_scatt) &
  !$omp shared(n_cells,photon_energy,volume,n_az_rt,n_theta_rt,kappa,kappa_factor,N_type_flux,lambda,iRT) &
  !$omp shared(J_th,xI_scatt,eps_dust1,ieps,lsepar_pola,lsepar_contrib,n_Stokes,nb_proc,tab_albedo_pos,lvariable_dust,icell1)

  p_icell = icell1

  !$omp do schedule(static,max(n_cells/nb_proc,1))
  do icell=1, n_cells
     if (lvariable_dust) p_icell = icell
     factor = photon_energy / volume(icell) * n_az_rt * n_theta_rt ! n_az_rt * n_theta_rt due to virtual subdivision of cells
     kappa_ext = kappa(p_icell,lambda) * kappa_factor(icell)
     kappa_sca = kappa_ext * tab_albedo_pos(p_icell,lambda)

     !write(*,*) icell,  kappa_sca, kappa(icell,lambda), tab_albedo_pos(icell,lambda)

     ! TODO : the following lines are very expensive in OpenMP
     if (kappa_ext > tiny_dp) then
        do itype=1,N_type_flux
           I_scatt(:,:,itype) = sum(xI_scatt(:,:,itype,iRT,icell,:),dim=3) * factor * kappa_sca
        enddo ! itype

        eps_dust1(:,:,1,icell,ieps) =  (I_scatt(:,:,1) +  J_th(icell)) / kappa_ext

        ! TODO : there is might a problem in polarization in 2D
        if (lsepar_pola) then
           eps_dust1(:,:,2:4,icell,ieps) =  I_scatt(:,:,2:4) / kappa_ext
        endif

        if (lsepar_contrib) then
           eps_dust1(:,:,n_Stokes+2,icell,ieps) = I_scatt(:,:,n_Stokes+2) / kappa_ext
           eps_dust1(:,:,n_Stokes+3,icell,ieps) = J_th(icell) / kappa_ext
           eps_dust1(:,:,n_Stokes+4,icell,ieps) = I_scatt(:,:,n_Stokes+4) / kappa_ext
        endif ! lsepar_contrib
     else
        eps_dust1(:,:,:,icell,ieps) = 0.0_dp
     endif ! kappa > 0
  enddo ! icell
  !$omp enddo
  !$omp end parallel

  return

end subroutine init_dust_source_fct1

!***********************************************************

subroutine init_dust_source_fct2(lambda,p_lambda,ibin)
  ! RT2
  ! Computes the source function for ray-tracing integration.
  ! This version only works in 2D.
  ! C. Pinte
  ! 25/09/08


  integer, intent(in) :: lambda, p_lambda,ibin
  integer :: iscatt, dir, icell, p_icell, ieps
  real(kind=dp) :: kappa_ext

  real :: Q, U

  if (lmono0) then
     write(*,*) "i=", tab_RT_incl(ibin)
     write(*,*) "Scattered specific intensity ..."
  endif

  ieps = eps_slot
  I_sca2 = 0.0_dp
  eps_dust2_star(:,:,:,:,ieps) = 0.0_dp
  eps_dust2(:,:,:,:,ieps) = 0.0_dp

  ! Add the scattered stellar radiation field once only
  call calc_Isca_rt2_star(lambda, p_lambda, ibin) ! this is the slow line  : 1.6s over 2.4s  ---> 0.54s after parallelization

  ! Scattered light contribution (including multiply scattered and thermally scattered)
  call calc_Isca_rt2(lambda, p_lambda, ibin)  ! ~ 0.7s over 2.4s

  ! Direct thermal emission contribution: J_th computed by calc_Jth, once per wavelength

  ! Source function, indices: pola, iscatt, dir, i, j
  !$omp parallel &
  !$omp default(none) &
  !$omp shared(lambda,n_cells,nang_ray_tracing,eps_dust2,I_sca2,J_th,kappa,kappa_factor,eps_dust2_star,ieps,lsepar_pola) &
  !$omp shared(lsepar_contrib,n_Stokes,nang_ray_tracing_star,nb_proc,tab_albedo_pos,icell1,lvariable_dust) &
  !$omp private(icell,p_icell,dir,iscatt,Q,U,kappa_ext)
  p_icell = icell1
  !$omp do schedule(static,max(n_cells/nb_proc,1))
  do icell=1, n_cells
     if (lvariable_dust) p_icell = icell

     kappa_ext = kappa(p_icell,lambda) * kappa_factor(icell)
     if (kappa_ext > tiny_dp) then
        ! Loop over ray-tracing directions
        do dir=0,1
           do iscatt = 1, nang_ray_tracing
              eps_dust2(1,iscatt,dir,icell,ieps) =  ( I_sca2(1,iscatt,dir,icell)  +  J_th(icell) ) / kappa_ext

              if (lsepar_pola) then
                 eps_dust2(2:4,iscatt,dir,icell,ieps) =  I_sca2(2:4,iscatt,dir,icell)  / kappa_ext

                 ! Transforming to P*I and 2*theta for new interpolation scheme in dust_source_fct()
                 Q = eps_dust2(2,iscatt,dir,icell,ieps) ; U = eps_dust2(3,iscatt,dir,icell,ieps)
                 eps_dust2(2,iscatt,dir,icell,ieps) = sqrt(Q**2 + U**2)
                 eps_dust2(3,iscatt,dir,icell,ieps) = atan2(U,Q)
              endif

              if (lsepar_contrib) then
                 eps_dust2(n_Stokes+2,iscatt,dir,icell,ieps) =    I_sca2(n_Stokes+2,iscatt,dir,icell) / kappa_ext
                 eps_dust2(n_Stokes+3,iscatt,dir,icell,ieps) =    J_th(icell) / kappa_ext
                 eps_dust2(n_Stokes+4,iscatt,dir,icell,ieps) =    I_sca2(n_Stokes+4,iscatt,dir,icell) / kappa_ext
              endif ! lsepar_contrib
           enddo ! iscatt

           do iscatt = 1, nang_ray_tracing_star
              eps_dust2_star(:,iscatt,dir,icell,ieps) = eps_dust2_star(:,iscatt,dir,icell,ieps) / kappa_ext

              if (lsepar_pola) then
                 ! Transforming to P*I and 2*theta for new interpolation scheme in dust_source_fct()
                 Q = eps_dust2_star(2,iscatt,dir,icell,ieps) ; U = eps_dust2_star(3,iscatt,dir,icell,ieps)
                 eps_dust2_star(2,iscatt,dir,icell,ieps) = sqrt(Q**2 + U**2)
                 eps_dust2_star(3,iscatt,dir,icell,ieps) = atan2(U,Q)
              endif
           enddo ! iscatt
        enddo ! dir
     else
        eps_dust2(:,:,:,icell,ieps) = 0.0_dp
        eps_dust2_star(:,:,:,icell,ieps) = 0.0_dp
     endif
  enddo !icell
  !$omp end do
  !$omp end parallel

  if (lmono0) write(*,*)  "Done"

  return

end subroutine init_dust_source_fct2

!***********************************************************

subroutine calc_Jth(lambda)
  ! Computes the thermal emissivity, at wavelength lambda: it does not depend on the
  ! inclination, called once per wavelength before the ray-tracing
  ! C. Pinte
  ! 25/09/08

  integer, intent(in) :: lambda

  real(kind=dp) ::  Temp, cst_wl, wl, coeff_exp, cst_E
  real(kind=dp), dimension(n_T) :: B_wl ! Planck function x wl on the temperature grid of nRE grains
  integer :: l
  integer :: T, icell, p_icell
  integer :: p_l ! Removed pointer to avoid issues with changing indices

  ! wavelength in metres
  wl = tab_lambda(lambda)*1.e-6

  J_th(:) = 0.0

  cst_E=2.0*hp*c_light**2

  ! Specific intensity of thermal emission
  if ((l_em_disk_image).or.(lsed)) then
     if (lRE_LTE) then
        !$omp parallel &
        !$omp default(none) &
        !$omp shared(n_cells,Tdust,wl,lambda,kappa_abs_LTE,kappa_factor,cst_E,J_th) &
        !$omp shared(lvariable_dust,icell1) &
        !$omp private(icell,p_icell,Temp,cst_wl,coeff_exp)
        p_icell = icell1
        !$omp do
        do icell=1, n_cells
           if (lvariable_dust) p_icell = icell
           Temp=Tdust(icell) ! LTE only for now
           if (Temp*wl > 3.e-4) then
              cst_wl=thermal_const/(Temp*wl)
              coeff_exp=exp(cst_wl)
              J_th(icell) = cst_E/((wl**5)*(coeff_exp-1.0)) * wl * kappa_abs_LTE(p_icell,lambda) * kappa_factor(icell) ! Tested OK in SED mode with linear sampling of the image plane
           else
              J_th(icell) = 0.0_dp
           endif
        enddo ! icell
        !$omp end do
        !$omp end parallel
     endif !lRE_LTE

     ! p_l is now set inside the loops below to handle zone-based indexing when lvariable_dust is false

     if (lRE_nLTE) then
        !$omp parallel do &
        !$omp default(none) &
        !$omp shared(n_cells,Tdust_1grain,wl,lambda,C_abs_norm,dust_density_o_n_grains,n_grains,cst_E,J_th) &
        !$omp shared(lvariable_dust,grain,grain_RE_nLTE_start,grain_RE_nLTE_end) &
        !$omp private(icell,l,p_l,Temp,cst_wl,coeff_exp)
        do icell=1,n_cells
           do l=grain_RE_nLTE_start,grain_RE_nLTE_end
               p_l = merge(l, grain(l)%zone, lvariable_dust)
               Temp=Tdust_1grain(l,icell)
               if (Temp*wl > 3.e-4) then
                  cst_wl=thermal_const/(Temp*wl)
                  coeff_exp=exp(cst_wl)
                  J_th(icell) = J_th(icell) + cst_E/((wl**5)*(coeff_exp-1.0)) * wl * &
                       C_abs_norm(l,lambda) * dust_density_o_n_grains(p_l,icell) * n_grains(l)
               endif
            enddo ! l
        enddo ! icell
        !$omp end parallel do
     endif !lRE_nLTE

     if (lnRE) then
        do T=1,n_T
           Temp=tab_Temp(T)
           if (Temp*wl > 3.e-4) then
              cst_wl=thermal_const/(Temp*wl)
              coeff_exp=exp(cst_wl)
              B_wl(T) = cst_E/((wl**5)*(coeff_exp-1.0)) * wl
           else
              B_wl(T) = 0.0_dp
           endif
        enddo

        !$omp parallel do &
        !$omp default(none) &
        !$omp shared(n_cells,Tdust_1grain_nRE,wl,lambda,C_abs_norm,dust_density_o_n_grains,n_grains,cst_E,J_th) &
        !$omp shared(lvariable_dust,grain,grain_nRE_start,grain_nRE_end,l_RE,n_T,B_wl,Proba_Tdust) &
        !$omp private(icell,l,p_l,T,Temp,cst_wl,coeff_exp) schedule(dynamic,100)
        do icell=1,n_cells
           do l=grain_nRE_start,grain_nRE_end
              p_l = merge(l, grain(l)%zone, lvariable_dust)
              if (l_RE(l,icell)) then ! the grain has a temperature
                  Temp=Tdust_1grain_nRE(l,icell) ! WARNING : TODO : this does not work in 3D
                  if (Temp*wl > 3.e-4) then
                     cst_wl=thermal_const/(Temp*wl)
                     coeff_exp=exp(cst_wl)
                     J_th(icell) = J_th(icell) + cst_E/((wl**5)*(coeff_exp-1.0)) * wl * &
                          C_abs_norm(l,lambda) * dust_density_o_n_grains(p_l,icell) * n_grains(l)
                  endif !cst_wl
              else ! the grain has a temperature probability distribution
                 do T=1,n_T
                    if (B_wl(T) > 0.0_dp) then
                       J_th(icell) = J_th(icell) + B_wl(T) * &
                            C_abs_norm(l,lambda) * dust_density_o_n_grains(p_l,icell) * n_grains(l) * Proba_Tdust(T,l,icell)
                    endif
                 enddo ! T
              endif ! l_RE
           enddo ! l
        enddo ! icell
        !$omp end parallel do

     endif !lnRE

  endif ! lsed or lemission_disk

  return

end subroutine calc_Jth

!***********************************************************

subroutine calc_Isca_rt2(lambda,p_lambda,ibin)
  ! Accelerated version.
  ! Added support for Mueller matrices provided as input.
  ! 20/04/2023

  integer, intent(in) :: lambda, p_lambda, ibin

  real(kind=dp), dimension(4) :: Stokes, S, C, D
  real(kind=dp) :: x, y, z, u, v, w, phi, w02, factor, photon_energy, kappa_sca
  real(kind=dp) :: u_ray_tracing, v_ray_tracing, w_ray_tracing, uv0, w0

  real(kind=dp), dimension(:,:,:,:), allocatable :: Inu ! sum of I_spec over cpus
  real(kind=dp), dimension(4,4) ::  M, ROP, RPO

  integer :: theta_I, phi_I, dir, iscatt, id
  integer :: k, alloc_status, i1, i2, icell, p_icell
  real :: cos_scatt, sum_sin, f1, f2, sin_scatt, phi_scatt
  real(kind=dp) :: n_sent_photons

  integer, parameter :: N_super = 5 ! number of elements (N_super^2) to average the phase function
  ! 5 creates a slight overhead in the stratified case (a few 10 sec per inclination and lambda)
  ! 15 creates a significant overhead

  real :: s11

  ! Many dimensions: <1MB for the default 15 angles, but 1.e2 MB for 45 (-rt2_angles): allocated
  real, dimension(:,:,:,:,:,:), allocatable :: tab_sin_scatt_norm
  integer, dimension(:,:,:,:,:,:), allocatable :: tab_k

  real, dimension(:,:,:,:), allocatable :: s11_save
  ! (Q,U) blocks of the rotation matrices of the scattering towards the observer
  real(kind=dp), dimension(:,:,:,:,:,:), allocatable :: tab_rop, tab_rpo

  ! Observer direction in reference frame
  uv0 = tab_uv_rt(ibin) ; w0 = tab_w_rt(ibin) ! epsilon needed here

  ! Dynamic allocation to move to the stack
  ! Todo : we do not need to compute this for each ibin !!!
  allocate(Inu(N_type_flux,n_theta_I,n_phi_I,n_cells), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error I_nu')
  Inu = 0.0_dp
  allocate(tab_sin_scatt_norm(N_super,N_super,n_theta_I,n_phi_I,nang_ray_tracing,0:1), &
       tab_k(N_super,N_super,n_theta_I,n_phi_I,nang_ray_tracing,0:1), &
       s11_save(n_theta_I,n_phi_I,nang_ray_tracing,0:1), &
       tab_rop(2,2,n_theta_I,n_phi_I,nang_ray_tracing,0:1), tab_rpo(2,2,n_theta_I,n_phi_I,nang_ray_tracing,0:1), &
       stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error calc_Isca_rt2')

  id = 1

  if (lmono0) then ! image
     photon_energy = (E_stars(lambda) + E_disk(lambda)) * tab_lambda(lambda) * 1.0e-6  / &
          (real(n_photons_loop)*real(n_photons_image) *  AU_to_cm * pi)
  else ! SED
     n_sent_photons = sum(n_phot_envoyes(lambda,:))
     photon_energy = (E_stars(lambda) + E_disk(lambda)) * tab_lambda(lambda) * 1.0e-6  / &
          (n_sent_photons *  AU_to_cm * pi)
  endif

  ! Virtual position !!
  x = 0.0_dp
  y = 1.0_dp ! must just be non-zero
  z = 1.0_dp ! unused

  ! Radiation field
  do icell=1, n_cells
     do phi_I=1,n_phi_I
        do theta_I=1,n_theta_I
           Inu(:,theta_I,phi_I,icell) = sum(I_spec(:,theta_I,phi_I,icell,:),dim=2)
        enddo ! phi_I
     enddo ! theta_I
  enddo !icell


  ! Pre-compute the directions where Inu * s11 will be evaluated.
  ! Achieves the same speed as the original calc_Isca2.

  ! TODO : tab_k, tab_sin_scatt_norm, tab_cosw and tab_cosw can be saved
  ! They only to be compured once per ibin

  do dir=0,1
     do iscatt = 1, nang_ray_tracing
        phi_scatt = two_pi * real(iscatt) / real(nang_ray_tracing)  ! todo : precalculate this section

        ! Direction of the various rays that will sampled a "cylindrical" cell
        u_ray_tracing = uv0 * sin(phi_scatt)
        v_ray_tracing = - uv0 * cos(phi_scatt)
        w_ray_tracing = w0

        ! Direction of the stored specific intensity
        do phi_I=1,n_phi_I
           do theta_I=1,n_theta_I
              ! Average of the phase function over the bin
              sum_sin = 0.
              do i2=1, N_super
                 do i1 = 1, N_super
                    ! Average propagation direction for the bin
                    f1 = real(i1) / (N_super + 1)
                    f2 = real(i2) / (N_super + 1)

                    w = (2.0_dp * ((real(theta_I,kind=dp) - f1) / real(n_theta_I,kind=dp) ) - 1.0_dp) * (2*dir-1)
                    phi = two_pi * (real(phi_I,kind=dp) - f2) / real(n_phi_I,kind=dp)

                    w02 = sqrt(1.0_dp-w*w)
                    u = w02 * sin(phi)
                    v = - w02 * cos(phi)
                    ! BUG : u_ray_tracing

                    ! Scattering angle --> no longer using cos_thet_ray_tracing since super-sampling
                    cos_scatt = u_ray_tracing * u + v_ray_tracing * v + w_ray_tracing * w
                    ! exactly -1 or 1 when the direction is aligned (edge-on): with rounding, acos and
                    ! sqrt(1-cos**2) gave NaN (ifort -fp-model fast=2), propagated by sum_sin
                    cos_scatt = max(min(cos_scatt, 1.0), -1.0)

                    k = nint(acos(cos_scatt) * real(nang_scatt)/pi)
                    if (k > nang_scatt) k = nang_scatt
                    if (k < 0) k = 0
                    tab_k(i1,i2,theta_I,phi_I,iscatt,dir) = k

                    sin_scatt = sqrt(max(1.0_dp - cos_scatt*cos_scatt, 0.0_dp))
                    tab_sin_scatt_norm(i1,i2,theta_I,phi_I,iscatt,dir) = sin_scatt

                    sum_sin = sum_sin + sin_scatt
                 enddo !i1
              enddo !i2

              ! Normalisation of the sin factor here
              ! tab_sin_scatt depends on ibin !!!
              tab_sin_scatt_norm(:,:,theta_I,phi_I,iscatt,dir) = tab_sin_scatt_norm(:,:,theta_I,phi_I,iscatt,dir) / sum_sin

              if (lsepar_pola) then ! Compute s12, s33, s34 and the rotation matrix

                 ! Only the bin centre is used for polarisation, as the functions are smoother there
                 w = (2.0_dp * ((real(theta_I,kind=dp) - 0.5) / real(n_theta_I,kind=dp) ) - 1.0_dp) * (2*dir-1)
                 phi = two_pi * (real(phi_I,kind=dp) - 0.5) / real(n_phi_I,kind=dp)

                 w02 = sqrt(1.0_dp-w*w)
                 u = w02 * sin(phi)
                 v = - w02 * cos(phi)

                 ! Scattering angle
                 cos_scatt = u_ray_tracing * u + v_ray_tracing * v + w_ray_tracing * w
                 cos_scatt = max(min(cos_scatt, 1.0), -1.0)

                 k = nint(acos(cos_scatt) * real(nang_scatt)/pi)
                 if (k > nang_scatt) k = nang_scatt
                 if (k < 0) k = 0

                 ! Rotation matrices of the scattering towards the observer (Stokes_rotation_matrices)
                 call Stokes_rotation_matrices(u,v,w, u_ray_tracing,v_ray_tracing,w_ray_tracing, ROP, RPO)
                 tab_rop(:,:,theta_I,phi_I,iscatt,dir) = ROP(2:3,2:3)
                 tab_rpo(:,:,theta_I,phi_I,iscatt,dir) = RPO(2:3,2:3)
              endif ! lsepar_pola
           enddo !theta_I
        enddo !phi_I

     enddo ! iscatt
  enddo ! dir


  !$omp parallel &
  !$omp default(none) &
  !$omp shared(lvariable_dust,Inu,I_sca2,n_cells,tab_s11_pos,uv0,w0,n_Stokes,icell1,photon_energy,volume) &
  !$omp shared(tab_s12_o_s11_pos,tab_s22_o_s11_pos,tab_s33_o_s11_pos,tab_s34_o_s11_pos,tab_s44_o_s11_pos) &
  !$omp shared(lsepar_pola,tab_k,tab_sin_scatt_norm,lambda,p_lambda,n_phi_I,n_theta_I,nang_ray_tracing,lsepar_contrib) &
  !$omp shared(s11_save,tab_rop,tab_rpo,nb_proc,kappa,kappa_factor,tab_albedo_pos) &
  !$omp private(iscatt,id,u_ray_tracing,v_ray_tracing,w_ray_tracing,theta_I,phi_I,i1,i2,u,v,w,cos_scatt,sin_scatt) &
  !$omp private(sum_sin,icell,p_icell,stokes,s11,k,alloc_status,dir,phi_scatt) &
  !$omp private(M,C,D,S,factor,kappa_sca)
  id = 1 ! for sequential code

  ! Mueller matrix
  M = 0.0_dp

  ! Rotation matrices


  ! s11_save is shared: filled by one thread, the implicit barrier of end single protects the loop below
  !$omp single
  if (.not.lvariable_dust) then   ! we precalculate the s11 as they are all the same
     icell = icell1
     do dir=0,1
        do iscatt = 1, nang_ray_tracing
           ! Loop over the specific intensity bins
           do phi_I=1,n_phi_I
              do theta_I=1,n_theta_I
                 ! Average of the phase function over the bin
                 s11 = 0. ;
                 do i2=1, N_super
                    do i1 = 1, N_super
                       k = tab_k(i1,i2,theta_I,phi_I,iscatt,dir)
                       s11 = s11 + tab_s11_pos(k,icell,p_lambda) * tab_sin_scatt_norm(i1,i2,theta_I,phi_I,iscatt,dir)
                    enddo ! i1
                 enddo !i2
                 s11_save(theta_I,phi_I,iscatt,dir) = s11

              enddo ! theta_I
           enddo ! phi_I

        enddo ! iscatt
     enddo ! dir
  endif ! .not.lvariable_dust
  !$omp end single

  p_icell = icell1
  !$omp do schedule(static,max(n_cells/nb_proc,1))
  do icell = 1, n_cells
     !$ id = omp_get_thread_num() + 1
     if (lvariable_dust) p_icell = icell

     ! Loop over ray-tracing directions
     do dir=0,1
        do iscatt = 1, nang_ray_tracing

           do phi_I=1,n_phi_I
              do theta_I=1,n_theta_I

                 if (lvariable_dust) then
                    ! Average of the phase over the bin
                    s11 = 0.
                    do i2=1, N_super
                       do i1 = 1, N_super
                          k = tab_k(i1,i2,theta_I,phi_I,iscatt,dir)
                          s11 = s11 + tab_s11_pos(k,p_icell,p_lambda) * tab_sin_scatt_norm(i1,i2,theta_I,phi_I,iscatt,dir)
                       enddo ! i1
                    enddo !i2
                 else ! does not depend on icell, we use the stored value
                    s11 = s11_save(theta_I,phi_I,iscatt,dir)
                 endif


                 if (lsepar_pola) then ! Mueller matrix and rotations of the scattering towards the observer
                    ! The polarisability phase function is not as steep as the phase function,
                    ! so we only use the center of the bin for the polarization to make it faster
                    i1 = N_super/2+1 ; i2 = i1
                    k = tab_k(i1,i2,theta_I,phi_I,iscatt,dir)

                    ! Mueller matrix, same convention as the Monte Carlo (get_Mueller_matrix_per_cell)
                    M(1,1) = s11
                    M(1,2) = s11 * tab_s12_o_s11_pos(k,p_icell,p_lambda) ; M(2,1) = M(1,2)
                    M(2,2) = s11 * tab_s22_o_s11_pos(k,p_icell,p_lambda)
                    M(3,3) = s11 * tab_s33_o_s11_pos(k,p_icell,p_lambda)
                    M(4,4) = s11 * tab_s44_o_s11_pos(k,p_icell,p_lambda)
                    M(3,4) = s11 * tab_s34_o_s11_pos(k,p_icell,p_lambda) ; M(4,3) = - M(3,4)

                    ! Radiation field
                    stokes(:) = Inu(1:4,theta_I,phi_I,icell)
                    ! The incoming direction is rebuilt as the mirror image (about the meridian
                    ! plane of the cell, u -> -u) of the direction binned in I_spec, while the
                    ! observer direction is not mirrored. For an axisymmetric model the
                    ! radiation field is symmetric about this plane, with U and V reversed: the
                    ! field in the rebuilt direction is the binned one with U and V reversed
                    stokes(3) = -stokes(3) ; stokes(4) = -stokes(4)

                    ! S = RPO * M * ROP * Stokes (scatter_Stokes), without normalisation
                    C(1) = stokes(1) ; C(4) = stokes(4)
                    C(2:3) = matmul(tab_rop(:,:,theta_I,phi_I,iscatt,dir), stokes(2:3))
                    D = matmul(M,C)
                    S(1) = D(1) ; S(4) = D(4)
                    S(2:3) = matmul(tab_rpo(:,:,theta_I,phi_I,iscatt,dir), D(2:3))
                    ! eps_dust2 stores U with the opposite sign: it is reversed back when the
                    ! source function is interpolated (interpolate_Stokes_QU), V is not
                    S(3) = -S(3)

                    I_sca2(1:4,iscatt,dir,icell) = I_sca2(1:4,iscatt,dir,icell) + S(:)
                 else ! lsepar_pola
                    ! Radiation field
                    stokes(1) = Inu(1,theta_I,phi_I,icell)
                    I_sca2(1,iscatt,dir,icell) = I_sca2(1,iscatt,dir,icell) + s11 * stokes(1)
                 endif  ! lsepar_pola

                 if (lsepar_contrib) then
                    I_sca2(n_Stokes+2,iscatt,dir,icell) = I_sca2(n_Stokes+2,iscatt,dir,icell) + &
                         s11 * Inu(n_Stokes+2,theta_I,phi_I,icell)

                    I_sca2(n_Stokes+4,iscatt,dir,icell) = I_sca2(n_Stokes+4,iscatt,dir,icell) + &
                         s11 * Inu(n_Stokes+4,theta_I,phi_I,icell)
                 endif ! lsepar_contrib

              enddo ! theta_I
           enddo ! phi_I

        enddo ! iscatt
     enddo ! dir

     ! Normalisation
     factor = photon_energy / volume(icell)
     kappa_sca = kappa(p_icell,lambda) * kappa_factor(icell) * tab_albedo_pos(p_icell,lambda)
     I_sca2(:,:,:,icell) =  I_sca2(:,:,:,icell) *  factor * kappa_sca
  enddo ! icell
  !$omp enddo
  !$omp end parallel

  deallocate(Inu, tab_sin_scatt_norm, tab_k, s11_save, tab_rop, tab_rpo)
  return

end subroutine calc_Isca_rt2

!***********************************************************

subroutine calc_Isca_rt2_star(lambda,p_lambda,ibin)
  ! Accelerated version (TMP).
  ! Companion routine to calc_Isca_rt2.
  ! Added case where Mueller matrices are given as input
  ! 20/04/2023

  integer, intent(in) :: lambda, p_lambda, ibin

  integer :: dir, iscatt, id, ieps
  real(kind=dp), dimension(4) :: Stokes, S, C, D
  real(kind=dp) :: x, y, z, u, v, w, factor, kappa_sca

  real(kind=dp), dimension(4,4) ::  M, ROP, RPO

  integer :: k, icell, p_icell
  real :: s11, s22, s12, s33, s34, s44, cos_scatt
  real(kind=dp) :: omega, sinw, cosw, norm, photon_energy, n_sent_photons

  real(kind=dp), parameter :: prec = 0._dp

  ieps = eps_slot
  if (lmono0) then ! image
     photon_energy = (E_stars(lambda) + E_disk(lambda)) * tab_lambda(lambda) * 1.0e-6  / &
          (real(n_photons_loop)*real(n_photons_image) *  AU_to_cm * pi)
  else ! SED
     n_sent_photons = sum(n_phot_envoyes(lambda,:))
     photon_energy = (E_stars(lambda) + E_disk(lambda)) * tab_lambda(lambda) * 1.0e-6  / &
          (n_sent_photons *  AU_to_cm * pi)
  endif

  if (n_stars > 1) then
     write(*,*) "WARNING : RT2 needs to be updated for multiple stars"
     write(*,*) " if extra stars/planets emit significantly"
  endif

  ! Loop over cells
  !$omp parallel &
  !$omp default(none) &
  !$omp shared(n_cells,lambda,p_lambda,ibin,I_spec_star,nang_ray_tracing_star,cos_thet_ray_tracing_star) &
  !$omp shared(lvariable_dust,r_grid,z_grid,icell1,omega_ray_tracing_star,lsepar_pola) &
  !$omp shared(tab_s11_pos,tab_s12_o_s11_pos,tab_s22_o_s11_pos,tab_s33_o_s11_pos,tab_s34_o_s11_pos,tab_s44_o_s11_pos) &
  !$omp shared(photon_energy,volume,tab_albedo_pos,kappa,kappa_factor,eps_dust2_star,ieps) &
  !$omp private(id,icell,p_icell,stokes,x,y,z,norm,u,v,w,dir,iscatt,cos_scatt,k,omega,cosw,sinw,RPO,ROP,S) &
  !$omp private(s11,s22,s12,s33,s34,s44,C,D,M,factor,kappa_sca)
  id = 1 ! sequential

  ! Mueller matrix
  M = 0.0_dp

  ! Rotation matrices
  ROP = 0.0_dp
  RPO = 0.0_dp

  RPO(1,1) = 1.0_dp
  ROP(1,1) = 1.0_dp
  RPO(4,4) = 1.0_dp
  ROP(4,4) = 1.0_dp

  stokes(:) = 0.0_dp

  p_icell = icell1

  !$omp do
  do icell=1, n_cells
     !$ id = omp_get_thread_num() + 1
     if (lvariable_dust) p_icell = icell

     ! Radiation field
     stokes(1) = sum(I_spec_star(icell,:))

     if (stokes(1) < 1.e-30_dp) cycle

     ! Direction of travel: direct stellar light: direction == position
     ! WARNING : only works for single star at x,y,z = 0 !!!
     x = 0.0_dp
     y = r_grid(icell) ! doit juste etre non nul
     z = z_grid(icell) ! sert a rien

     norm = sqrt(y**2 + z**2)
     u = 0.0_dp
     v = y / norm
     w = z / norm

     ! Corresponding cos_scatt_ray_tracing values
     call angles_scatt_rt2(id,ibin,x,y,z,u,v,w,.true.)

     ! Loop over ray-tracing directions
     do dir=0,1
        do iscatt = 1, nang_ray_tracing_star

           ! Scattering angle
           cos_scatt = max(min(cos_thet_ray_tracing_star(iscatt,dir,id), 1.0), -1.0)

           ! Dichotomie
!!$      kmin=0 ; kmax=nang_scatt ; k=(kmin+kmax)/2
!!$      do while ((kmax-kmin) > 1)
!!$         if (tab_cos_scatt(k) > cos_scatt) then ! cos decroissant
!!$            kmin = k
!!$         else
!!$            kmax = k
!!$         endif
!!$         k = (kmin + kmax)/2
!!$      enddo   ! while
!!$      k=kmax
!!$
!!$      ! Interpolation lineaire (en cos) des elements de la matrice de Mueller
!!$      frac =  (tab_cos_scatt(k-1) - cos_scatt) / (tab_cos_scatt(k-1) - tab_cos_scatt(k))
!!$      frac_m1 = 1.0_dp - frac


           ! Cleaner than the interpolation with the dichotomy above
           ! especially when nang_ray_tracing_star is small
           ! the dichotomy + interpolation gives nonsense
           ! ---> it is not a good idea to interpolate in cos as it makes the phase function even more peaked near 0

           k = nint(acos(cos_scatt) * real(nang_scatt)/pi)
           if (k > nang_scatt) k = nang_scatt
           if (k < 1) k = 1 ! to solve bug --> does not change for the bench
           !frac = 1. ; frac_m1 = 0.

           ! Linear interpolation does not work either
           ! probably because the phase function is very peaked
           ! and anyway it is not a good idea to interpolate
           ! --> le pb ne vient pas de la dichotomie mais de l'interpolation

           !   angle = acos(cos_scatt) * real(nang_scatt)/pi
           !   k = ceiling(angle)
           !   if (k > nang_scatt) then
           !      k = nang_scatt
           !      frac = 1. ; frac_m1 = 0.
           !   else
           !      frac =  (k - angle)
           !      frac_m1 = 1.0 - frac
           !   endif

           if (lsepar_pola) then
              ! Rotation to align with celestial North
              omega = omega_ray_tracing_star(iscatt,dir,id)

              cosw = cos(omega)
              sinw = sin(omega)
              if (abs(cosw) < 1e-06) cosw = 0.0_dp
              if (abs(sinw) < 1e-06) sinw = 0.0_dp

              RPO(2,2) = COSW
              ROP(2,2) = COSW
              RPO(2,3) = SINW
              ROP(2,3) = -1.0_dp * SINW
              RPO(3,2) = SINW
              ROP(3,2) = SINW
              RPO(3,3) = -COSW
              ROP(3,3) = COSW

              ! Mueller matrix : I am still confused about the - signs
              s11 = tab_s11_pos(k,p_icell,p_lambda)
              s12 = - s11 * tab_s12_o_s11_pos(k,p_icell,p_lambda)
              s22 = s11 * tab_s22_o_s11_pos(k,p_icell,p_lambda)
              s33 = - s11 * tab_s33_o_s11_pos(k,p_icell,p_lambda)
              s34 = - s11 * tab_s34_o_s11_pos(k,p_icell,p_lambda)
              s44 = - s11 * tab_s44_o_s11_pos(k,p_icell,p_lambda)

              M(1,1) = s11 ; M(2,2) = s22 ; M(1,2) = s12 ; M(2,1) = s12
              M(3,3) = s33 ; M(4,4) = s44 ; M(3,4) = -s34; M(4,3) = s34

              !  FINAL STOKES = RPO * M * ROP * INITIAL STOKES

              ! 1st rotation
              C(2:3) = matmul(ROP(2:3,2:3),stokes(2:3))
              C(1)=stokes(1)
              C(4)=stokes(4)

              ! Mueller matrix multiplication by block
              D=matmul(M,C)

              ! 2nd rotation
              S(2:3)=matmul(RPO(2:3,2:3),D(2:3))
              S(1)=D(1)
              S(4)=D(4)

              eps_dust2_star(:,iscatt,dir,icell,ieps) =  eps_dust2_star(:,iscatt,dir,icell,ieps) + S(:)
           else ! .not.lsepar_pola
              s11 = tab_s11_pos(k,p_icell,p_lambda)
              eps_dust2_star(1,iscatt,dir,icell,ieps) =  eps_dust2_star(1,iscatt,dir,icell,ieps) + s11 * stokes(1)
           endif ! lsepar_pola

        enddo ! iscatt
     enddo ! dir

     ! Normalisation
     factor = photon_energy / volume(icell)
     kappa_sca = kappa(p_icell,lambda) * kappa_factor(icell) * tab_albedo_pos(p_icell,lambda)
     eps_dust2_star(:,:,:,icell,ieps) =  eps_dust2_star(:,:,:,icell,ieps) *  factor * kappa_sca

  enddo ! icell
  !$omp end do
  !$omp end parallel

  return

end subroutine calc_Isca_rt2_star

!***********************************************************

function dust_source_fct(icell, x,y,z, islot)
  ! The photon direction is now fixed along the x-axis.
  ! The scattering angle depends only on the position x, y, z.
  ! islot: slot of the source functions (default eps_slot); passed explicitly by the
  ! molecular line ray tracing, which reads several slots from parallel threads.

  integer, intent(in) :: icell
  real(kind=dp), intent(in) :: x, y, z
  integer, intent(in), optional :: islot

  real(kind=dp), dimension(N_type_flux) :: dust_source_fct, SF1, SF2, SF3, SF4

  real(kind=dp) :: phi_pos, frac, un_m_frac, xiscatt, frac_r, frac_z, r
  integer :: iscatt1, iscatt2, dir, psup, ri1, zj1, ri2, zj2
  integer :: k, icell_tmp, ri, zj, phik, ieps

  if (present(islot)) then
     ieps = islot
  else
     ieps = eps_slot
  endif

  SF1 = 0 ; SF2 = 0 ; SF3 = 0 ; SF4 = 0

  ! Interpolations angulaires
  if (lscatt_ray_tracing1) then
     if (l3D) then
        psup = 1
        k = 1
     else
        if (z > 0.0_dp) then
           psup=1
        else
           psup=2
        endif
        ! This method is OK but individual cells are visible
        phi_pos = atan2(x,y)
        k = floor(modulo(phi_pos, two_pi) / two_pi * n_az_rt) + 1
        if (k > n_az_rt) k = n_az_rt
     endif

     ! OK : produces smoother images than the method below
!---     xi_az =  modulo(phi_pos, two_pi) / two_pi * n_az_rt + 0.5
!---     phi_k =  floor(xi_az)
!---     frac = xi_az - phi_k
!---     un_m_frac = 1.0_dp - frac
!---
!---     phi_k_p1 = phi_k + 1
!---     if (phi_k <=0) phi_k = 1
!---     if (phi_k_p1 > n_az_rt) phi_k_p1=n_az_rt
!---
!---     dust_source_fct(:) = eps_dust1(:,ri,zj,phi_k_p1,psup,ieps) * frac + eps_dust1(:,ri,zj,phi_k,psup,ieps) * un_m_frac
     dust_source_fct(:) = eps_dust1(k,psup,:,icell,ieps)  ! ??? ce n'est pas lineaire

  else ! Method 2 --> only 2D, so phik should be 1
     ri = cell_map_i(icell)
     zj = cell_map_j(icell)
     phik = cell_map_k(icell)

     ! For spatial interpolations
     r = sqrt(x*x + y*y)

     if (r > r_grid(icell)) then
        ri1 = ri
        ri2 = ri + 1
     else
        ri1 = ri - 1
        ri2 = ri
     endif

     if (abs(z) > z_grid(icell)) then
        zj1 = zj
        zj2 = zj + 1
     else
        zj1 = zj - 1
        zj2 = zj
     endif

     if (ri2 > n_rad) then
        ri2 = n_rad
        frac_r = 0._dp
     else  if (ri1 < 1) then
        ri1 = 1
        frac_r = 0._dp
     else
        frac_r = (log(r_grid(cell_map(ri2,zj,phik))) - log(r)) / &
             (log(r_grid(cell_map(ri2,zj,phik))) - log(r_grid(cell_map(ri1,zj,phik))))
     endif

     if (zj2 > nz) then
        zj2 = nz
        frac_z = 1.0_dp
     else  if (zj1 < 1) then
        zj1 = 1
        frac_z = 1.0_dp
     else
        frac_z = (z_grid(cell_map(ri,zj2,phik)) - abs(z)) / &
             (z_grid(cell_map(ri,zj2,phik)) - z_grid(cell_map(ri,zj1,phik)))
     endif

     ! Ok si je decommente les 2
     ri1 = ri    ! OK si je decommente seulement r ---> le pb est l'interpolation en r
     !zj1 = zj    ! Pb si je decommente seulement z


     ! Patch : in cases where frac_z is > 1 or < 0,
     ! this most likely means we are not in the correct cell
     frac_z = max(min(1.0,frac_z),0.0)
     frac_r = max(min(1.0,frac_r),0.0)


     ! Compute the azimuth angle phi at the current position
     phi_pos = modulo(atan2(x,y) + two_pi,two_pi)

     if (z > 0.0_dp) then
        dir=1
     else
        dir=0
     endif

     !----------------------------------------------------
     ! Emissivity of the multiply-scattered field
     !----------------------------------------------------
     xiscatt = max(phi_pos/two_pi  * nang_ray_tracing, 0.0_dp)

     iscatt1 = floor(xiscatt)
     frac = xiscatt - iscatt1
     un_m_frac = 1.0_dp - frac
     iscatt2 = iscatt1 + 1

     ! Periodic boundaries
     !    if (iscatt2 > nang_ray_tracing) iscatt2 = 1
     !    if (iscatt1 < 1) iscatt1 = nang_ray_tracing
     iscatt1 = modulo(iscatt1,nang_ray_tracing)
     if (iscatt1==0) iscatt1 = nang_ray_tracing

     iscatt2 = modulo(iscatt2,nang_ray_tracing)
     if (iscatt2==0) iscatt2 = nang_ray_tracing

     ! Source function of the cells
     icell_tmp = cell_map(ri1,zj1,phik)
     SF1(1) = eps_dust2(1,iscatt2,dir,icell_tmp,ieps) * frac + eps_dust2(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     if (lsepar_pola) then
        SF1(2:3) = interpolate_Stokes_QU(eps_dust2(2:3,iscatt1,dir,icell_tmp,ieps), &
             eps_dust2(2:3,iscatt2,dir,icell_tmp,ieps),un_m_frac)
        ! V does not depend on the reference frame: linear interpolation
        SF1(4) = eps_dust2(4,iscatt2,dir,icell_tmp,ieps) * frac + eps_dust2(4,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif
     if (lsepar_contrib) then
        SF1(n_Stokes+1:N_type_flux) = eps_dust2(n_Stokes+1:N_type_flux,iscatt2,dir,icell_tmp,ieps) * frac + &
             eps_dust2(n_Stokes+1:N_type_flux,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif

     icell_tmp = cell_map(ri2,zj1,phik)
     SF2(1) = eps_dust2(1,iscatt2,dir,icell_tmp,ieps) * frac + eps_dust2(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     if (lsepar_pola) then
        SF2(2:3) = interpolate_Stokes_QU(eps_dust2(2:3,iscatt1,dir,icell_tmp,ieps), &
             eps_dust2(2:3,iscatt2,dir,icell_tmp,ieps),un_m_frac)
        ! V does not depend on the reference frame: linear interpolation
        SF2(4) = eps_dust2(4,iscatt2,dir,icell_tmp,ieps) * frac + eps_dust2(4,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif
     if (lsepar_contrib) then
        SF2(n_Stokes+1:N_type_flux) = eps_dust2(n_Stokes+1:N_type_flux,iscatt2,dir,icell_tmp,ieps) * frac + &
             eps_dust2(n_Stokes+1:N_type_flux,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif

     icell_tmp = cell_map(ri1,zj2,phik)
     SF3(1) = eps_dust2(1,iscatt2,dir,icell_tmp,ieps) * frac + eps_dust2(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     if (lsepar_pola) then
        SF3(2:3) = interpolate_Stokes_QU(eps_dust2(2:3,iscatt1,dir,icell_tmp,ieps), &
             eps_dust2(2:3,iscatt2,dir,icell_tmp,ieps),un_m_frac)
        ! V does not depend on the reference frame: linear interpolation
        SF3(4) = eps_dust2(4,iscatt2,dir,icell_tmp,ieps) * frac + eps_dust2(4,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif
     if (lsepar_contrib) then
        SF3(n_Stokes+1:N_type_flux) = eps_dust2(n_Stokes+1:N_type_flux,iscatt2,dir,icell_tmp,ieps) * frac + &
             eps_dust2(n_Stokes+1:N_type_flux,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif

     icell_tmp = cell_map(ri2,zj2,phik)
     SF4(1) = eps_dust2(1,iscatt2,dir,icell_tmp,ieps) * frac + eps_dust2(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     if (lsepar_pola) then
        SF4(2:3) = interpolate_Stokes_QU(eps_dust2(2:3,iscatt1,dir,icell_tmp,ieps), &
             eps_dust2(2:3,iscatt2,dir,icell_tmp,ieps),un_m_frac)
        ! V does not depend on the reference frame: linear interpolation
        SF4(4) = eps_dust2(4,iscatt2,dir,icell_tmp,ieps) * frac + eps_dust2(4,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif
     if (lsepar_contrib) then
        SF4(n_Stokes+1:N_type_flux) = eps_dust2(n_Stokes+1:N_type_flux,iscatt2,dir,icell_tmp,ieps) * frac + &
             eps_dust2(n_Stokes+1:N_type_flux,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif


     !----------------------------------------------------
     ! Emissivite du champ stellaire diffuse 1 fois
     !----------------------------------------------------
     xiscatt =  max(phi_pos/two_pi  * nang_ray_tracing_star, 0.0_dp)

     iscatt1 = floor(xiscatt)
     frac = xiscatt - iscatt1
     un_m_frac = 1.0_dp - frac
     iscatt2 = iscatt1 + 1

     ! Les limites periodiques
     iscatt1 = modulo(iscatt1,nang_ray_tracing_star)
     if (iscatt1==0) iscatt1 = nang_ray_tracing_star

     iscatt2 = modulo(iscatt2,nang_ray_tracing_star)
     if (iscatt2==0) iscatt2 = nang_ray_tracing_star


     ! Fct source des cellules
!     SF1(:) = SF1(:) + exp(log(eps_dust2_star(:,iscatt2,dir,ri1,zj1,ieps)) * frac + log(eps_dust2_star(:,iscatt1,dir,ri1,zj1,ieps)) * un_m_frac)
     ! TODO : passer en log ameliore un peu la forme a longue distance mais cree des bug si 0. !!

     icell_tmp = cell_map(ri1,zj1,phik)
     SF1(1) = SF1(1) + eps_dust2_star(1,iscatt2,dir,icell_tmp,ieps) * frac &
          + eps_dust2_star(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac

     if (lsepar_pola) then
        SF1(2:3) = SF1(2:3) + interpolate_Stokes_QU(eps_dust2_star(2:3,iscatt1,dir,icell_tmp,ieps), &
             eps_dust2_star(2:3,iscatt2,dir,icell_tmp,ieps),un_m_frac)
        SF1(4) = SF1(4) + eps_dust2_star(4,iscatt2,dir,icell_tmp,ieps) * frac &
             + eps_dust2_star(4,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif

     icell_tmp = cell_map(ri2,zj1,phik)
     SF2(1) = SF2(1) + eps_dust2_star(1,iscatt2,dir,icell_tmp,ieps) * frac &
          + eps_dust2_star(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     if (lsepar_pola) then
        SF2(2:3) = SF2(2:3) + interpolate_Stokes_QU(eps_dust2_star(2:3,iscatt1,dir,icell_tmp,ieps), &
             eps_dust2_star(2:3,iscatt2,dir,icell_tmp,ieps),un_m_frac)
        SF2(4) = SF2(4) + eps_dust2_star(4,iscatt2,dir,icell_tmp,ieps) * frac &
             + eps_dust2_star(4,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif

     icell_tmp = cell_map(ri1,zj2,phik)
     SF3(1) = SF3(1) + eps_dust2_star(1,iscatt2,dir,icell_tmp,ieps) * frac &
          + eps_dust2_star(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     if (lsepar_pola) then
        SF3(2:3) = SF3(2:3) + interpolate_Stokes_QU(eps_dust2_star(2:3,iscatt1,dir,icell_tmp,ieps), &
             eps_dust2_star(2:3,iscatt2,dir,icell_tmp,ieps),un_m_frac)
        SF3(4) = SF3(4) + eps_dust2_star(4,iscatt2,dir,icell_tmp,ieps) * frac &
             + eps_dust2_star(4,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif

     icell_tmp = cell_map(ri2,zj2,phik)
     SF4(1) = SF4(1) + eps_dust2_star(1,iscatt2,dir,icell_tmp,ieps) * frac &
          + eps_dust2_star(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     if (lsepar_pola) then
        SF4(2:3) = SF4(2:3) + interpolate_Stokes_QU(eps_dust2_star(2:3,iscatt1,dir,icell_tmp,ieps), &
             eps_dust2_star(2:3,iscatt2,dir,icell_tmp,ieps),un_m_frac)
        SF4(4) = SF4(4) + eps_dust2_star(4,iscatt2,dir,icell_tmp,ieps) * frac &
             + eps_dust2_star(4,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif

     if (lsepar_contrib) then
        icell_tmp = cell_map(ri1,zj1,phik)
        SF1(n_Stokes+2) = SF1(n_Stokes+2) + eps_dust2_star(1,iscatt2,dir,icell_tmp,ieps) * frac &
             + eps_dust2_star(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
        icell_tmp = cell_map(ri2,zj1,phik)
        SF2(n_Stokes+2) = SF2(n_Stokes+2) + eps_dust2_star(1,iscatt2,dir,icell_tmp,ieps) * frac &
             + eps_dust2_star(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
        icell_tmp = cell_map(ri1,zj2,phik)
        SF3(n_Stokes+2) = SF3(n_Stokes+2) + eps_dust2_star(1,iscatt2,dir,icell_tmp,ieps) * frac &
             + eps_dust2_star(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
        icell_tmp = cell_map(ri2,zj2,phik)
        SF4(n_Stokes+2) = SF4(n_Stokes+2) + eps_dust2_star(1,iscatt2,dir,icell_tmp,ieps) * frac &
             + eps_dust2_star(1,iscatt1,dir,icell_tmp,ieps) * un_m_frac
     endif

     frac_r = 1.0
     !frac_z = 1.0
     ! Fct source interpolee
     dust_source_fct(:) = &
          frac_r * frac_z * SF1(:) + &
          (1.0_dp - frac_r) * frac_z * SF2(:) + &
          frac_r * (1.0_dp - frac_z) * SF3(:) + &
          (1.0_dp - frac_r) * (1.0_dp - frac_z) * SF4(:)

  endif !lscatt_ray_tracing

  return

end function dust_source_fct

!***********************************************************

function interpolate_Stokes_QU(PI_deuxtheta1,PI_deuxtheta2,frac1)
  ! This fonction interpolates Stokes Q and U
  ! by a linear interpolation in polarisation intensity and angle
  ! as interpolating Q and U directly creates artefacts
  ! (reduced pola when interpolating 2 Stokes vectors that are not aligned)
  ! C. Pinte 1/11/2017

  real, dimension(2), intent(in) :: PI_deuxtheta1,PI_deuxtheta2
  real(dp), intent(in) :: frac1
  real, dimension(2) :: interpolate_Stokes_QU

  real :: PxI1, PxI2, PxI, two_theta1, two_theta2, two_theta

  !PxI1 = sqrt(QU1(1)**2 + QU1(2)**2) ; two_theta1 = atan2(QU1(2),QU1(1))
  !PxI2 = sqrt(QU2(1)**2 + QU2(2)**2) ; two_theta2 = atan2(QU2(2),QU2(1))

  ! Using PxI and two_theta
  PxI1 = PI_deuxtheta1(1) ; two_theta1 = PI_deuxtheta1(2)
  PxI2 = PI_deuxtheta2(1) ; two_theta2 = PI_deuxtheta2(2)

  ! Linear interpolation of polarized intensity
  PxI = PxI2 * (1.0_dp-frac1) + PxI1 * frac1

  ! Making sure there is no wrapping before the linear interpolation in angle
  if (abs(two_theta2 - two_theta1) >= pi) then
     if (two_theta2 > two_theta1) then
        two_theta1 = two_theta1 + two_pi
     else
        two_theta2 = two_theta2 + two_pi
     endif
  endif
  two_theta = two_theta2 * (1.0_dp-frac1) + two_theta1 * frac1

  interpolate_Stokes_QU = PxI * [cos(two_theta),-sin(two_theta)] ! - sign to match IAU convention

  return

end function interpolate_Stokes_QU

!***********************************************************

end module dust_ray_tracing
