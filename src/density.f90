module density

  use parameters
  use constants
  use temperature
  use grains
  use grid
  use utils
  use messages
  use stars, only : compute_stellar_parameters
  !$ use omp_lib

  implicit none
  save

  public :: gas_density, gas_mass, gas_pressure_zone, surface_density, gas_density_midplane, &
       dust_density_o_n_grains, dust_mass, icell_not_empty, &
       define_density, define_density_wall3d, define_dust_density, read_density_file, check_density_file_Voronoi_variable_dust, &
       densite_seb_charnoz2, densite_seb_charnoz, read_sigma_file, normalize_dust_density, &
       reduce_density, read_Voronoi_fits_file, find_non_empty_cell, redistribute_dust_hydrostatic

  private

  real(kind=dp), dimension(:), allocatable :: gas_density, gas_mass ! n_rad, nz, n_az, Units: part.m-3 and g : H2
  real(kind=dp), dimension(:,:), allocatable :: gas_density_midplane   ! gas_density gives the midplane density for j=0
  real(kind=dp), dimension(:,:), allocatable :: Surface_density
  ! Gas pressure / (mu m_H) of each zone (-pressure_support, parametric discs), part.m-3 x m2.s-2:
  ! n_k c_s,k^2 with c_s,k = H_k Omega_K (vertically isothermal, consistent with the scale height)
  real(kind=dp), dimension(:,:), allocatable :: gas_pressure_zone ! n_cells, n_zones

  ! dust_density_o_n_grains * n_grains is in part.cm-3, where n_grains is normalised to 1
  real(kind=dp), dimension(:,:), allocatable :: dust_density_o_n_grains ! (n_grains_tot or n_zones, n_cells)
  real(kind=dp), dimension(:), allocatable :: dust_mass  ! in g ! n_cells
  integer :: icell_not_empty

  contains

subroutine define_density()

  ! 1 grain -> 100 grains

  ! 0.37s  -> 1.9s
  call define_gas_density()
  ! 0.8s after OpenMP -> 2.4s

  call define_dust_density()
  ! 1.4s ->  40.7s
  !stop



  return

end subroutine define_density

!*************************************************************

subroutine define_gas_density()
  ! Calculates the density table: gas_density and gas_mass
  ! C. Pinte: rewritten on 27/04/2013

  implicit none

  integer :: i,j, k, izone, alloc_status, icell
  real(kind=dp), dimension(n_zones) :: cst_gaz
  real(kind=dp) :: z, density, fact_exp, rsph, mass, puffed, factor, z0, phi, surface, H, C, total_sum
  real(kind=dp) :: rcyl2, z2, rin2, rmax2, rmin2, rcyl, coeff_exp, GM_star

  type(disk_zone_type) :: dz

  ! Temporary array for gas density in 1 zone (to renormalize zone by zone)
  ! Not needed for dust because each population has independent grain sizes
  real(kind=dp), dimension(:), allocatable :: gas_density_tmp
  real(kind=dp), dimension(:,:), allocatable :: gas_density_midplane_tmp

  allocate(gas_density_tmp(n_cells), gas_density_midplane_tmp(n_rad,n_az), stat=alloc_status)
  gas_density_tmp = 0.0 ; gas_density_midplane_tmp = 0.0
  gas_density = 0.0 ;

  if (allocated(gas_pressure_zone)) deallocate(gas_pressure_zone)
  if (lpressure_support) then
     allocate(gas_pressure_zone(n_cells,n_zones), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error gas_pressure_zone')
     gas_pressure_zone = 0.0_dp
  endif
  GM_star = Ggrav * sum(star(:)%M) * Msun_to_kg


  do izone=1, n_zones
     dz = disk_zone(izone)
     if (dz%geometry <= 2) then ! Disk
        ! The constant is only OK for power-laws
        ! but will be renormalized for tapered-edge, inner-edge, etc
        if (abs(dz%surf+2.0) > 1.0e-5) then
           C =(((2.0+dz%surf))/(((2*pi)**1.5)*dz%sclht*(dz%rin**2)*&
                ((dz%rmax/dz%rin)**(2+dz%surf)-1)))*((dz%rref/dz%rin)**dz%surf)
        else
           C =1.0/((2*pi)**1.5*dz%sclht*(dz%rref**2) * log(dz%rmax/dz%rin))
        endif
     else ! envelope
        if (abs(dz%surf+3.0) > 1.0e-5) then
           C =((3.0+dz%surf))/ (4*pi*(dz%rmax**(3.+dz%surf) - dz%rin**(3.+dz%surf)))
        else
           C = 1.0/( 4*pi * log(dz%rmax/dz%rin) )
        endif
     end if

     ! multiplicative factor to convert to gas mass
     ! then to nH2/AU**3 then to nH2/m**3
     cst_gaz(izone) = C * dz%diskmass * dz%gas_to_dust / mu_mH * Msun_to_g / AU3_to_m3
  enddo

  do izone=1, n_zones
     dz=disk_zone(izone)
     gas_density_tmp = 0.0

     rin2 = dz%rin**2
     rmin2 = dz%rmin**2
     rmax2 = dz%rmax**2

     mass = 0.0_dp

     !$omp parallel default(none) &
     !$omp private(i,j,k,icell,rcyl,rcyl2,z,z2,rsph,phi,H,puffed,fact_exp,coeff_exp,z0,density,total_sum) &
     !$omp shared(rin2,rmin2,rmax2) &
     !$omp shared(n_zones,izone,dz,disk_zone,n_rad,nz,n_az,j_start,cell_map,gas_density_tmp) &
     !$omp shared(gas_density_midplane_tmp) &
     !$omp shared(lwarp,r_grid,z_grid,phi_grid,lpuffed_rim,puffed_rim_h,puffed_rim_r,puffed_rim_delta_r) &
     !$omp shared(z_warp,ltilt,tilt_angle,lsigma_file,cst_gaz,z_lim,lgap_gaussian,f_gap_gaussian) &
     !$omp shared(r_gap_gaussian,sigma_gap_gaussian,n_cells,z_scaling_env,surface_density,volume,izone_tilt) &
     !$omp reduction(+: mass)

     if (dz%geometry <= 2) then ! Disk
        !$omp do schedule(dynamic)
        do i=1, n_rad
           bz : do j=min(0,j_start),nz
              !if (j==0) cycle bz

              do k=1, n_az
                 ! Calculate the density at the cell center
                 if (j==0) then
                    icell = cell_map(i,1,k)
                    rcyl = r_grid(icell)
                    z = 0.0_dp ! use index 0 for midplane density
                 else
                    icell = cell_map(i,j,k)
                    rcyl = r_grid(icell)
                    z = z_grid(icell)
                 endif
                 phi = phi_grid(icell)

                 H = dz%sclht * (rcyl/dz%rref)**dz%exp_beta

                 ! Analytical puffed-up rim
                 if (lpuffed_rim) then
                    puffed = 1.0 + (puffed_rim_h - 1.0) / (exp((rcyl - puffed_rim_r)/puffed_rim_delta_r) + 1.0)
                 else
                    puffed = 1.0
                 endif

                 if (dz%geometry == 1) then ! power-law
                    fact_exp = (rcyl/dz%rref)**(dz%surf-dz%exp_beta)
                 else  if (dz%geometry == 2) then ! tapered-edge: dz%surf corresponds to -gamma
                    if (dz%rc < tiny_dp) call error("tapered-edge structure with Rc = 0.")
                    fact_exp = (rcyl/dz%rref)**(dz%surf-dz%exp_beta) * exp( -(rcyl/dz%rc)**(2+dz%moins_gamma_exp) )
                 endif
                 coeff_exp = (2*(rcyl/dz%rref)**(2*dz%exp_beta))


                 ! Warp analytique
                 if (lwarp) then
                    z0 = z_warp * (rcyl/dz%rref)**3 * cos(phi)
                 else if (ltilt) then
                    if (izone==izone_tilt) then
                       z0 = rcyl * cos(phi) * tan(tilt_angle * deg_to_rad)
                    else
                       z0 = 0.0
                    endif
                 else
                    z0 = 0.0
                 endif
                 ! Midplane density (index 0) taken on the midplane of the zone, shifted by a warp or tilt
                 if (j==0) z = z0

                 !  Gas density (formerly lsetup_gas)
                 if (rcyl > dz%rmax) then
                    density = 0.0
                 else if (rcyl < dz%rmin) then
                    density = 0.0
                 else if (rcyl < dz%rin) then
                    density = cst_gaz(izone)*fact_exp * exp(-(((z-z0)/(dz%sclht*puffed))**2)/(coeff_exp))*&
                         exp(-((rcyl-dz%rin)**2)/(2.*dz%edge**2))
                 else
                    density = cst_gaz(izone)*fact_exp * exp(-(((z-z0)/(dz%sclht*puffed))**2)/(coeff_exp))
                 endif
                 if (j/=0) then
                    gas_density_tmp(icell) = density
                 else
                    gas_density_midplane_tmp(i,k) = density
                 endif

              enddo !k
           enddo bz !j

           if ((lSigma_file).and.(izone==1)) then
              do k=1, n_az
                 ! Normalization for surface density in file
                 total_sum = 0.0
                 bz2 : do j=min(1,j_start),nz
                    if (j==0) cycle bz2
                    total_sum = total_sum + gas_density_tmp(cell_map(i,j,k)) *  (z_lim(i,abs(j)+1) - z_lim(i,abs(j)))
                 enddo bz2

                 if (total_sum > tiny_dp) then
                    bz3 : do j=min(1,j_start),nz
                       if (j==0) cycle bz3
                       gas_density_tmp(cell_map(i,j,k)) = gas_density_tmp(cell_map(i,j,k)) * Surface_density(i,k)/total_sum
                    enddo bz3
                    gas_density_midplane_tmp(i,k) = gas_density_midplane_tmp(i,k) * Surface_density(i,k)/total_sum
                 endif
              enddo !k
           endif
        enddo ! i
        !$omp end do

     else if (dz%geometry == 3) then ! envelope

        !$omp do schedule(dynamic)
        do i=1, n_rad
           do j=j_start,nz
              do k=1, n_az
                 if (j==0) then
                    icell = cell_map(i,1,k)
                    rcyl = r_grid(icell)
                    z = 0.0_dp
                 else
                    icell = cell_map(i,j,k)
                    rcyl = r_grid(icell)
                    z = z_grid(icell)
                 endif

                 rcyl2 = rcyl**2
                 z2 = (z/z_scaling_env)**2
                 !rsph0 = sqrt(rcyl2 + z**2)
                 rsph = sqrt(rcyl2 + z2)

                 if (rcyl2 > rmax2 - z2) then
                    density = 0.0
                 else if (rcyl2 < rmin2 - z2) then
                    density = 0.0
                 else if (rcyl2 < rin2 - z2) then
                    density = cst_gaz(izone) * rsph**(dz%surf)  * exp(-((rsph-dz%rin)**2)/(2.*dz%edge**2))
                 else
                    density = cst_gaz(izone) * rsph**(dz%surf)
                 endif

                 if (j/=0) then
                    gas_density_tmp(icell) = density
                 else
                    gas_density_midplane_tmp(i,k) = density
                 endif
              enddo !k
           enddo !j
        enddo !i
        !$omp end do

     else if (dz%geometry == 4) then ! debris
        !$omp do schedule(dynamic)
        do i=1, n_rad
           bz_debris : do j=j_start,nz
              if (j==0) cycle bz_debris
              do k=1, n_az
                 icell = cell_map(i,j,k)
                 rcyl = r_grid(icell)
                 z = z_grid(icell)
                 phi = phi_grid(icell)

                 ! Warp analytique
                 if (lwarp) then
                    z0 = z_warp * (rcyl/dz%rref)**3 * cos(phi)
                 else if (ltilt) then
                    if (izone==izone_tilt) then
                       z0 = rcyl * cos(phi) * tan(tilt_angle * deg_to_rad)
                    else
                       z0 = 0.0
                    endif
                 else
                    z0 = 0.0
                 endif

                 H = dz%sclht * (rcyl/dz%rref)**dz%exp_beta
                 if (rcyl > dz%rmax) then
                    density = 0.0
                 else if (rcyl < dz%rmin) then
                    density = 0.0
                 else
                    density = cst_gaz(izone) * &
                         ( (rcyl/dz%Rc)**(-2*dz%surf) + (rcyl/dz%Rc)**(-2*dz%moins_gamma_exp) )**(-0.5) * &
                         exp( - (abs(z-z0)/h)**dz%vert_exponent)
                 endif
                 gas_density_tmp(icell) = density
              enddo ! k
           enddo bz_debris !j
        enddo !i
        !$omp end do

     endif ! dz%geometry

     if (lgap_Gaussian) then
        write(*,*) "GAP", f_gap_gaussian, r_gap_gaussian, sigma_gap_gaussian
        !$omp do schedule(dynamic)
        do icell=1, n_cells
           gas_density_tmp(icell) = gas_density_tmp(icell) * (1.0 - f_gap_Gaussian * &
                exp(-0.5 * ((r_grid(icell) - r_gap_Gaussian) / sigma_gap_Gaussian)**2 ))
        enddo
        !$omp end do
     endif



     !----------------------------------------
     ! Gas mass normalization per zone
     !----------------------------------------
     ! Calculation of the zone gas mass
     !$omp do schedule(static)
     do icell = 1, n_cells
        mass = mass + gas_density_tmp(icell) * volume(icell)
     enddo
     !$omp end do
     ! End parallel for reduction + on mass
     !$omp end parallel

     mass =  mass * mu_mH * AU3_to_m3 * g_to_Msun

     !$omp parallel default(none) &
     !$omp private(i,k,j,icell,rcyl,H,puffed) &
     !$omp shared(dz,mass, factor,volume,lcavity,cavity,gas_mass,n_rad,nz,n_az,j_start) &
     !$omp shared(lcorrect_density,gas_density,gas_density_tmp,gas_density_midplane,gas_density_midplane_tmp) &
     !$omp shared(correct_density_Rin,correct_density_Rout,correct_density_factor,cell_map) &
     !$omp shared(lpressure_support,gas_pressure_zone,izone,r_grid,GM_star) &
     !$omp shared(lpuffed_rim,puffed_rim_h,puffed_rim_r,puffed_rim_delta_r)

     ! Adding zone density to total density
     if (mass > 0.0) then ! for the case where gas_to_dust = 0.
        factor = dz%diskmass * dz%gas_to_dust / mass
        !write(*,*) "VERIF gas mass: zone ",  izone, dz%diskmass * dz%gas_to_dust, mass, factor
        !$omp do schedule(dynamic)
        do i=1,n_rad
           do k=1, n_az
              bz_gas_mass2 : do j=min(1,j_start),nz
                 if (j==0) cycle bz_gas_mass2
                 icell = cell_map(i,j,k)
                 gas_density(icell) = gas_density(icell) + gas_density_tmp(icell) * factor
                 ! Pressure of the zone: c_s = H Omega_K, with the scale height of the density
                 ! (envelopes have no scale height: no pressure support)
                 if (lpressure_support .and. (dz%geometry /= 3)) then
                    rcyl = r_grid(icell)
                    puffed = 1.0_dp
                    if (lpuffed_rim .and. (dz%geometry <= 2)) &
                         puffed = 1.0 + (puffed_rim_h - 1.0) / (exp((rcyl - puffed_rim_r)/puffed_rim_delta_r) + 1.0)
                    H = dz%sclht * (rcyl/dz%rref)**dz%exp_beta * puffed
                    gas_pressure_zone(icell,izone) = gas_density_tmp(icell) * factor * &
                         GM_star * H**2 / (rcyl**3 * AU_to_m)
                 endif
              enddo bz_gas_mass2
              gas_density_midplane(i,k) = gas_density_midplane(i,k) + gas_density_midplane_tmp(i,k) * factor
           enddo !k
        enddo ! i
        !$omp end do
     endif
     !$omp end parallel

  enddo ! n_zones


  factor = (mu_mH * AU3_to_m3)
  !$omp parallel default(none) &
  !$omp private(icell,surface) &
  !$omp shared(lcavity,cavity,r_grid,gas_density,correct_density_Rin,correct_density_Rout,correct_density_factor) &
  !$omp shared(gas_mass,volume,n_cells,z_grid,lcorrect_density, factor) &
  !$omp shared(lpressure_support,gas_pressure_zone)

  ! Adding empty cavity
  if (lcavity) then
     !$omp do schedule(static)
     do icell=1, n_cells
        surface = cavity%sclht * (r_grid(icell) / cavity%rref)**cavity%exp_beta
        if (abs(z_grid(icell)) > surface) then
           gas_density(icell) = 0.0_dp
           if (lpressure_support) gas_pressure_zone(icell,:) = 0.0_dp
        endif
     enddo
     !$omp end do
  endif

  ! Gas mass array
  !$omp do schedule(static)
  do icell=1,n_cells
     gas_mass(icell) =  gas_density(icell) * volume(icell) * factor
  enddo
  !$omp end do

  if (lcorrect_density) then
     write(*,*) "Correcting density ..."
     !$omp do schedule(static)
     do icell=1, n_cells
        if ((r_grid(icell) >= correct_density_Rin).and.(r_grid(icell) <= correct_density_Rout)) then
           gas_density(icell) = gas_density(icell) *  correct_density_factor
           gas_mass(icell) = gas_mass(icell) *  correct_density_factor
           if (lpressure_support) gas_pressure_zone(icell,:) = gas_pressure_zone(icell,:) * correct_density_factor
        endif
     enddo
     !$omp end do
  end if

  !$omp end parallel

  write(*,*) 'Total  gas mass in model:', real(sum(gas_mass) * g_to_Msun),' Msun'

  return

end subroutine define_gas_density

!*************************************************************

subroutine define_dust_density()
! Calculates the density table
! Includes analytical stratification
! Calculates the dust_density_o_n_grains and mass arrays
! and identifies icell_not_empty
! C. Pinte: rewritten on 27/04/2013

  implicit none

  integer :: i,j, k, icell, l, izone, pop, lmin, lmax
  real(kind=dp), dimension(n_pop) :: cst, dust_const
  real(kind=dp) :: rcyl, rsph
  real(kind=dp) :: z, fact_exp, coeff_exp, density, OmegaTau, h_H2
  real(kind=dp) :: puffed, z0, phi, surface, norm

  real(kind=dp), dimension(n_grains_tot) :: correct_strat, N_tot, N_tot2

  real(kind=dp) :: rho0, ztilde, Dtilde, h, s_opt, total_sum, rcyl2, z2, rmin2, rin2, rmax2

  type(disk_zone_type) :: dz

  ! For Seb's simulations
  real, parameter :: Sc = 1.5 ! Schmidt number

  ! For Dubrulle's simulations
  real, parameter :: gamma = 2.0 ! turbulence exponent, 2 for compressible turbulence

  logical :: done_zone(n_zones), lwarning
  integer :: p_l

  lwarning = .true.
  done_zone = .false.

  dust_density_o_n_grains = 0.0
  dust_mass = 0.0

  ! Constant diffusion coefficient
  Dtilde = alpha / Sc

  ! Disk density constant: will eventually be renormalized
  ! but gives the constant for the dust population in a given zone
  do i=1, n_pop
     izone=dust_pop(i)%zone
     dz=disk_zone(izone)

     if ((1.0_dp+1e-10_dp) * dz%rin >=  dz%rmax) then
        write(*,*) "Zone #", izone
        call error("Rout must be larger than than Rin in zone")
     endif

     if (dz%geometry == 5) lwall = .true.

     if (dz%geometry <= 2) then ! Disk
        if (abs(dz%surf+2.0) > 1.0e-5) then
           cst(i)=(((2.0+dz%surf)*dust_pop(i)%mass)/(((2*pi)**1.5)*dz%sclht*(dz%rin**2)*&
                ((dz%rmax/dz%rin)**(2+dz%surf)-1)))*((dz%rref/dz%rin)**dz%surf)
        else
           cst(i)=dust_pop(i)%mass/((2*pi)**1.5*dz%sclht*(dz%rref**2) * log(dz%rmax/dz%rin))
        endif
     else ! envelope
        if (abs(dz%surf+3.0) > 1.0e-5) then
           cst(i)=((3.0+dz%surf)*dust_pop(i)%mass)/ (4*pi*(dz%rmax**(3.+dz%surf) - dz%rin**(3.+dz%surf)))
        else
           cst(i)= dust_pop(i)%mass/( 4*pi * log(dz%rmax/dz%rin) )
        endif
     end if
  enddo !i pop


  ! multiplicative factor to convert to g/cm**3:
  cst=cst * Msun_to_g / AU3_to_cm3

  ! multiplicative factor to convert to part/cm**3: avg_grain_mass
  do i=1, n_pop
     dust_const(i) = cst(i)/dust_pop(i)%avg_grain_mass
  enddo

  ! Corrective factor for dust stratification
  correct_strat(:) = 1.0 ! for no settling
  if (lvariable_dust.and.(settling_type == 1)) then ! we can precalculate in the case of a power-law
     do  l=1,n_grains_tot
        a_strat = max(a_strat,minval(r_grain))
        if (r_grain(l) > a_strat) then
           correct_strat(l) = (r_grain(l)/a_strat)**exp_strat   ! (h_gas/h_dust)^2
        else
           correct_strat(l) = 1.0
        endif
        ! exponential law (Garaud , Barriere 2004)
        ! correct_strat(k) = exp(r_grain(k)*fact_strat)/exp(amin*fact_strat)
     enddo !k
  endif

  ! For normalization after radial migration
  N_tot(:) = 0.0 ; N_tot2(:) = 0.0 ;

  ! TODO : this section is slow when there are many cells, need to do a variable split like for the opacity
  ! (indeed much faster with only 1 grain size)
  ! Outer population loop to allow overlapping different populations
  do pop=1, n_pop
     izone=dust_pop(pop)%zone
     dz=disk_zone(izone)

     if (.not.lvariable_dust) then
        if (done_zone(izone)) cycle
        done_zone(izone) = .true.
     endif

     ! if the dust is the same everywhere, we do not need to
     ! loop over grain sizes
     if (lvariable_dust) then
        lmin = dust_pop(pop)%ind_debut
        lmax = dust_pop(pop)%ind_fin
     else
        lmin=pop
        lmax=pop
     endif

     if (dz%geometry <= 2) then ! Disk
        do i=1, n_rad
           bz : do j=j_start,nz
              if (j==0) cycle bz

              icell = cell_map(i,j,1) ! to compute factors independent of azimuth
              ! Calculate the density at the cell center
              rcyl = r_grid(icell)
              z = z_grid(icell)

              H = dz%sclht * (rcyl/dz%rref)**dz%exp_beta

              ! Analytical puffed-up rim
              if (lpuffed_rim) then
                 puffed = 1.0 + (puffed_rim_h - 1.0) / (exp((rcyl - puffed_rim_r)/puffed_rim_delta_r) + 1.0)
              else
                 puffed = 1.0
              endif

              if (dz%geometry == 1) then ! power-law
                 fact_exp = (rcyl/dz%rref)**(dz%surf-dz%exp_beta)
              else if (dz%geometry == 2) then ! tapered-edge: dz%surf corresponds to -gamma
                 fact_exp = (rcyl/dz%rref)**(dz%surf-dz%exp_beta) * exp( -(rcyl/dz%rc)**(2+dz%moins_gamma_exp) )
              endif
              coeff_exp = (2*(rcyl/dz%rref)**(2*dz%exp_beta))

              do k=1, n_az
                 icell = cell_map(i,j,k)
                 phi = phi_grid(icell)

                 ! Warp analytique
                 if (lwarp) then
                    z0 = z_warp * (rcyl/dz%rref)**3 * cos(phi)
                 else if (ltilt) then
                    if (izone==izone_tilt) then
                       z0 = rcyl * cos(phi) * tan(tilt_angle * deg_to_rad)
                    else
                       z0 = 0.0
                    endif
                 else
                    z0 = 0.0
                 endif

                 ! Dust density
                 do l=lmin,lmax
                    ! Settling following Dubrulle
                    if (lvariable_dust.and.(settling_type == 2)) then
                       rho0 = gas_density_midplane(i,k) ! midplane density (j=0)
                       ! dust scale height / gas scale height
                       !h_H=(1d0/(1d0+gamma))**(0.25)*sqrt(alpha/(Omega*tau_f))
                       !hd_H=h_H*(1d0+h_H**2)**(-0.5)
                       if (rho0 > tiny_dp) then
                          OmegaTau = omega_tau(rho0,H,l)
                          h_H2= sqrt(1./(1.+gamma)) * alpha/OmegaTau
                          correct_strat(l) = (1 + h_H2) / h_H2 ! (h_gas/h_dust)^2
                       else
                          correct_strat(l) = 1.0
                       endif
                    endif

                    if (rcyl > dz%rmax) then
                       density = 0.0
                    else if (rcyl < dz%rmin) then
                       density = 0.0
                    else if (rcyl < dz%rin) then
                       ! Radial stratification in the edge (for GG Tau)
                       ! density = n_grains(l) * sqrt(correct_strat(l)) *  &
                       !      dust_const(pop)*fact_exp * exp(-((z(j)/dz%sclht)**2*(correct_strat(l)))/(coeff_exp))*&
                       !      exp(-((rcyl-dz%rin)**2*(correct_strat(l)))/(2.*dz%edge**2))

                       ! No radial stratification in the edge
                       density = sqrt(correct_strat(l)) * dust_const(pop)*fact_exp * &
                            exp(- (((z-z0)/(dz%sclht*puffed))**2*(correct_strat(l))) / coeff_exp) *&
                            exp(-((rcyl-dz%rin)**2)/(2.*dz%edge**2))
                    else
                       density = sqrt(correct_strat(l)) * dust_const(pop)*fact_exp * &
                            exp(- (((z-z0)/(dz%sclht*puffed))**2*(correct_strat(l))) / coeff_exp)
                    endif
                    p_l = merge(l, izone, lvariable_dust)
                    dust_density_o_n_grains(p_l,icell) = density

                 enddo !l
              enddo !k
           enddo bz !j

           if ((lSigma_file).and.(izone==1)) then
              ! Normalization for surface density in file
              ! todo : only works for k = 1
              do k=1,n_az
                 do l=lmin,lmax
                    total_sum = 0.0
                    do j=j_start,nz
                       if (j==0) cycle
                       icell = cell_map(i,j,k)
                       p_l = merge(l, izone, lvariable_dust)
                       total_sum = total_sum + dust_density_o_n_grains(p_l,icell)  *  (z_lim(i,abs(j)+1) - z_lim(i,abs(j)))
                    enddo ! j

                    if (total_sum > tiny_dp) then
                       do j=j_start,nz
                          if (j==0) cycle
                          icell = cell_map(i,j,k)
                          dust_density_o_n_grains(p_l,icell) = dust_density_o_n_grains(p_l,icell) * Surface_density(i,k)/total_sum
                       enddo ! j
                    endif
                 enddo ! l
              enddo ! k
           endif

           ! We need to renormalise in case there is not enough resolution in z
           ! TODO : find a way to avoid looping twice as it can be slow if we have many cells
           if (lvariable_dust.and.(settling_type == 2)) then
              if (lspherical) then
                 call error("settling following Dubrulle's prescription is only", &
                      msg2="implemented on a cylindrical grid so far")
              endif

              if ((rcyl > dz%rmin).and.(rcyl < dz%rmax)) then
                 ! Renormalization for cases with low vertical resolution
                 do k=1, n_az
                    ! column of each azimuth scaled to its own midplane gas density
                    ! (azimuthal structure of a surface density file, constant along a warp or tilt)
                    rho0 = gas_density_midplane(i,k)
                    do l=dust_pop(pop)%ind_debut,dust_pop(pop)%ind_fin
                       ! normalization in z
                       norm = 0.0
                       do j=j_start,nz
                          if (j==0) cycle
                          icell = cell_map(i,j,k)
                          p_l = merge(l, izone, lvariable_dust)
                          norm = norm + dust_density_o_n_grains(p_l,icell)
                       enddo !j

                       ! If all grains are settled, place them in the midplane
                       if (norm < 1.0e-200_dp) then
                          icell = cell_map(i,1,k)
                          dust_density_o_n_grains(p_l,icell)  = 1.0_sp
                          norm = 1.0_dp

                          if (lwarning) then
                             write(*,*) "WARNING: Vertical settling unresolved for"
                             write(*,*) "grain larger than", r_grain(l), "at R > ", real(rcyl)
                             lwarning = .false.
                          endif
                       endif

                       do j=j_start,nz
                          if (j==0) cycle
                          icell = cell_map(i,j,k)
                          if (norm > tiny_dp) dust_density_o_n_grains(p_l,icell) = dust_density_o_n_grains(p_l,icell) / norm * rho0
                       enddo !j
                    enddo ! l
                 enddo ! k
              endif ! test r
           endif ! settling==2

        enddo ! i

        if (lvariable_dust.and.(settling_type == 3)) then
           ! If following Seb Fromang's settling: overwrite the density array
           ! coding only the z-dependence initially, then normalize and add R and grain size dependencies

           if (lspherical) then
              call error("settling following Fromang's prescription is only", &
                   msg2="implemented on a cylindrical grid so far")
           endif

           do i=1, n_rad
              icell = cell_map(i,1,1)
              rcyl = r_grid(icell)
              H = dz%sclht * (rcyl/dz%rref)**dz%exp_beta

              if ((rcyl > dz%rmin).and.(rcyl < dz%rmax)) then
                 do k=1, n_az
                    rho0 = gas_density_midplane(i,k) ! for R dependence: pb in spherical coordinates

                    ! Renormalization for cases with low vertical resolution
                    do l=dust_pop(pop)%ind_debut,dust_pop(pop)%ind_fin
                       !calculate omega_tau in the disk midplane
                       OmegaTau = omega_tau(rho0,H,l)

                       do j=j_start,nz ! z-dependence only here !!!!
                          if (j==0) cycle
                          icell = cell_map(i,j,k)

                           p_l = merge(l, izone, lvariable_dust)
                           !calculate h & z/h
                           z = z_grid(icell)
                           Ztilde=z/H

                           ! Gaussian fit of the density profile
                           !dust_density_o_n_grains(p_l,icell)=  exp(-(1+OmegaTau/Dtilde) * (Ztilde**2/2.))

                           ! Constant diffusion coefficient
                           dust_density_o_n_grains(p_l,icell)=  &
                                exp( -OmegaTau/Dtilde * (exp(Ztilde**2/2.)-1) - Ztilde**2/2 )  ! equation 19
                        enddo!j

                        ! normalization in z
                        norm = 0.0
                        do j=j_start,nz
                           if (j==0) cycle
                           icell = cell_map(i,j,k)
                           norm = norm + dust_density_o_n_grains(p_l,icell)
                        enddo !j

                        ! If all grains are settled, place them in the midplane
                        if (norm < 1e-200_dp) then
                           icell = cell_map(i,1,k)
                           dust_density_o_n_grains(p_l,icell)  = 1.0_sp
                           norm = 1.0_dp

                           if (lwarning) then
                              write(*,*)
                              write(*,*) "WARNING : Vertical settling unresolved for"
                              write(*,*) "grain larger than", r_grain(l), "at R > ", real(rcyl)
                              lwarning = .false. ! we only issue a warning once per radius --> once in total
                           endif
                        endif

                        do j=j_start,nz
                           if (j==0) cycle
                           icell = cell_map(i,j,k)
                           if (norm > tiny_dp) dust_density_o_n_grains(p_l,icell) = dust_density_o_n_grains(p_l,icell) / norm * rho0
                        enddo !j

                    enddo ! l
                 enddo ! k
              endif ! test r
           enddo ! i
        endif ! Settling Fromang

        lwarning = .true.
        if (lmigration) then
           ! grain size distribution before migration
            do l=dust_pop(pop)%ind_debut,dust_pop(pop)%ind_fin
               p_l = merge(l, izone, lvariable_dust)
               do icell=1,n_cells
                  N_tot(l) = N_tot(l) + dust_density_o_n_grains(p_l,icell)*n_grains(l) * volume(icell)
               enddo ! icell
            enddo !l

           do i=1, n_rad
              do k=1, n_az
                 rho0 = gas_density(cell_map(i,1,k)) ! for R dependence: pb in spherical coordinates
                 !s_opt = rho_g * cs / (rho * Omega)    ! cs = H * Omega ! should find 1mm towards 50AU
                 !omega_tau= dust_pop(ipop)%rho1g_avg*(r_grain(l)*mum_to_cm) / (rho * mu_mH/m_to_cm**3 * H*AU_to_cm)
                 icell = cell_map(i,1,k)
                 rcyl = r_grid(icell)
                 H = dz%sclht * (rcyl/dz%rref)**dz%exp_beta
                 s_opt = (rho0*mu_mH*cm_to_m**3  /dust_pop(pop)%rho1g_avg) *  H * AU_to_m * m_to_mum

                 !write(*,*) "r=", rcyl, "a_migration =", s_opt

                 if ((s_opt < dust_pop(pop)%amin).and.(lwarning)) then
                    write(*,*)
                    write(*,*) "WARNING: a_migration = ", s_opt
                    write(*,*) "is smaller than amin for dust pop #", pop
                    write(*,*) "MCFOST will exit with an error as there are no smaller grains"
                    if (s_opt < tiny_dp) write(*,*) "is your gas-to-dust ratio = 0 ?"
                    lwarning = .false.
                 endif

                 do l=dust_pop(pop)%ind_debut,dust_pop(pop)%ind_fin
                    if (r_grain(l) > s_opt) then ! grains larger than optimal migration size
                       do j=j_start,nz
                          if (j==0) cycle
                          icell = cell_map(i,j,k)
                          p_l = merge(l, izone, lvariable_dust)
                          dust_density_o_n_grains(p_l,icell) = 0.0
                       enddo !j
                    endif
                 enddo ! l
              enddo ! k
           enddo !i

           ! grain size distribution after migration
            do l=dust_pop(pop)%ind_debut,dust_pop(pop)%ind_fin
               p_l = merge(l, izone, lvariable_dust)
               do icell=1,n_cells
                  N_tot2(l) = N_tot2(l) + dust_density_o_n_grains(p_l,icell) * n_grains(l) * volume(icell)
               enddo ! i
            enddo ! l

           ! Renormalization: keep the same number of grains per size as before migration
           do l=dust_pop(pop)%ind_debut,dust_pop(pop)%ind_fin
              if (N_tot2(l) > tiny_dp) then
                 p_l = merge(l, izone, lvariable_dust)
                 dust_density_o_n_grains(p_l,:) = dust_density_o_n_grains(p_l,:) * N_tot(l)/N_tot2(l)
              endif
           enddo ! l

        endif ! migration

     else if (dz%geometry == 3) then ! envelope
        rin2 = dz%rin**2
        rmin2 = dz%rmin**2
        rmax2 = dz%rmax**2

        do icell=1, n_cells
           ! Calculate the density at the cell center
           rcyl = r_grid(icell)
           z = z_grid(icell)

           rcyl2 = rcyl**2
           z2 = (z/z_scaling_env)**2
           !rsph0 = sqrt(rcyl2 + z**2)
           rsph  = sqrt(rcyl2 + z2)

           if (rcyl2 > rmax2 - z2) then
              do l=lmin,lmax
                 p_l = merge(l, izone, lvariable_dust)
                 dust_density_o_n_grains(p_l,icell) = 1e-20
              enddo
           else if (rcyl2 < rmin2 - z2) then
              do l=lmin,lmax
                 p_l = merge(l, izone, lvariable_dust)
                 dust_density_o_n_grains(p_l,icell) = 1e-20
              enddo
           else if (rcyl2 < rin2 - z2) then
              do l=lmin,lmax
                 p_l = merge(l, izone, lvariable_dust)
                 dust_density_o_n_grains(p_l,icell) =  dust_const(pop) * rsph**(dz%surf) &
                      * exp(-((rsph-dz%rin)**2)/(2.*dz%edge**2))
              enddo
           else
              do l=lmin,lmax
                 p_l = merge(l, izone, lvariable_dust)
                 dust_density_o_n_grains(p_l,icell) = dust_const(pop) * rsph**(dz%surf)
              enddo
           endif
        enddo ! icell

     else if (dz%geometry == 4) then ! Debris disk
        do i=1, n_rad
           bz_debris : do j=j_start,nz
              if (j==0) cycle bz_debris
              do k=1, n_az
                 icell = cell_map(i,j,k)
                 ! Calculate the density at the cell center
                 rcyl = r_grid(icell)
                 z = z_grid(icell)
                 phi = phi_grid(icell)

                 h = dz%sclht * (rcyl/dz%Rref)**dz%exp_beta

                 !R(r) = (  (r/rc)^-2alpha_in + (r/rc)^-2alpha_out )^-1/2
                 !Z(r,z) =  exp( - (abs(z)/h(r))^gamma  )

                 ! Warp analytique
                 if (lwarp) then
                    z0 = z_warp * (rcyl/dz%rref)**3 * cos(phi)
                 else if (ltilt) then
                    if (izone==izone_tilt) then
                       z0 = rcyl * cos(phi) * tan(tilt_angle * deg_to_rad)
                    else
                       z0 = 0.0
                    endif
                 else
                    z0 = 0.0
                 endif

                 if (rcyl > dz%rmax) then
                    density = 0.0
                 else if (rcyl < dz%rmin) then
                    density = 0.0
                 else
                    density =  dust_const(pop) * ( (rcyl/dz%Rc)**(-2*dz%surf) + (rcyl/dz%Rc)**(-2*dz%moins_gamma_exp) )**(-0.5) * &
                         exp( - (abs(z -z0)/h)**dz%vert_exponent)
                 endif

                 do l=lmin,lmax
                    p_l = merge(l, izone, lvariable_dust)
                    dust_density_o_n_grains(p_l,icell) = density
                 enddo
              enddo !k
           enddo bz_debris !j
        enddo !i

     endif ! dz%geometry

  enddo ! pop


  ! Adding empty cavity
  if (lcavity) then
     do icell=1,n_cells
        surface = cavity%sclht * (r_grid(icell) / cavity%rref)**cavity%exp_beta
        if (abs(z_grid(icell)) > surface) then
           dust_density_o_n_grains(:,icell) = 0.0_sp
        endif
     enddo
  endif

  if (lgap_Gaussian) then
     do icell=1, n_cells
        dust_density_o_n_grains(:,icell) = dust_density_o_n_grains(:,icell) * (1.0 - f_gap_Gaussian * &
             exp(-0.5 * ((r_grid(icell) - r_gap_Gaussian) / sigma_gap_Gaussian)**2 ))
     enddo
  endif

  ! TODO : this is slow too when using many cells
  call normalize_dust_density()

  return

end subroutine define_dust_density

!*************************************************************

subroutine redistribute_dust_hydrostatic()
  ! Redistributes the dust density vertically to follow the current gas
  ! density (gas_density), while keeping the dust mass in each radial
  ! column (and for each grain size) unchanged. Called from
  ! equilibre_hydrostatique() after the gas hydrostatic solve has updated
  ! gas_density.
  !
  ! The vertical dust shape is generalised from the original
  ! analytic_gaussian(z)**correct_strat(l) prescription used in
  ! define_dust_density to gas_shape(z)**correct_strat(l), where gas_shape
  ! is the (possibly non-Gaussian) numerical gas profile just computed, and
  ! correct_strat(l) is the same per-grain settling factor as in
  ! define_dust_density :
  !  - settling_type = 1 (parametric power-law) : recomputed from grain size
  !  - settling_type = 2 (Dubrulle) : recomputed from the updated gas density
  !  - no settling (lvariable_dust with another settling_type, or
  !    .not.lvariable_dust) : correct_strat = 1, dust simply follows the
  !    new gas shape
  ! settling_type = 3 (Fromang) has its own closed-form diffusion solution
  ! that assumes an analytic Gaussian gas profile and cannot be generalised
  ! this way : its dust is left unchanged here (a warning is issued once).
  ! Only disk zones (geometry <= 2) are handled ; envelope/debris/wall
  ! zones are left unchanged.
  !
  ! Limitation : if several zones overlap radially, the gas hydrostatic
  ! solve (and hence this redistribution) works on the combined gas
  ! density, not zone by zone.
  !
  ! C. Pinte, 08/2026

  implicit none

  integer :: i, k, l, pop, izone, icell_ref
  real(kind=dp) :: rcyl, H, rho0, OmegaTau, gas_ref, h_H2, correct_strat_l
  real(kind=dp), dimension(nz) :: gas_shape
  type(disk_zone_type) :: dz
  logical :: done_zone(n_zones)
  logical, save :: lwarned_geom = .false., lwarned_type3 = .false., lwarned_unresolved = .false.

  real(kind=dp), parameter :: gamma_settle = 2.0_dp ! turbulence exponent, 2 for compressible turbulence

  done_zone(:) = .false.

  do pop=1, n_pop
     izone = dust_pop(pop)%zone
     dz = disk_zone(izone)

     if (dz%geometry > 2) then
        if (.not.lwarned_geom) then
           write(*,*) "WARNING: hydrostatic dust re-equilibration only supports disk zones (geometry <= 2)"
           write(*,*) "Envelope/debris/wall zones are left unchanged"
           lwarned_geom = .true.
        endif
        cycle
     endif

     if (lvariable_dust.and.(settling_type == 3)) then
        if (.not.lwarned_type3) then
           write(*,*) "WARNING: settling_type = 3 (Fromang) does not support hydrostatic dust re-equilibration"
           write(*,*) "Only the gas density is updated ; the dust vertical profile is left unchanged"
           lwarned_type3 = .true.
        endif
        cycle
     endif

     if (.not.lvariable_dust) then
        if (done_zone(izone)) cycle
        done_zone(izone) = .true.
     endif

     do i=1, n_rad
        icell_ref = cell_map(i,1,1)
        rcyl = r_grid(icell_ref)
        H = dz%sclht * (rcyl/dz%rref)**dz%exp_beta

        do k=1, n_az
           gas_ref = gas_density(cell_map(i,1,k))
           if (gas_ref < tiny_dp) cycle ! outside the disk at this radius

           call get_gas_shape(i,k,gas_ref,gas_shape)

           if (lvariable_dust) then
              do l=dust_pop(pop)%ind_debut, dust_pop(pop)%ind_fin

                 if (settling_type == 1) then
                    a_strat = max(a_strat,minval(r_grain))
                    if (r_grain(l) > a_strat) then
                       correct_strat_l = (r_grain(l)/a_strat)**exp_strat
                    else
                       correct_strat_l = 1.0_dp
                    endif
                 else if (settling_type == 2) then
                    rho0 = gas_density_midplane(i,k)
                    if (rho0 > tiny_dp) then
                       OmegaTau = omega_tau(rho0,H,l)
                       h_H2 = sqrt(1.0_dp/(1.0_dp+gamma_settle)) * alpha/OmegaTau
                       correct_strat_l = (1.0_dp + h_H2) / h_H2
                    else
                       correct_strat_l = 1.0_dp
                    endif
                 else
                    correct_strat_l = 1.0_dp
                 endif

                 call redistribute_dust_column(i,k,l,gas_shape,correct_strat_l,lwarned_unresolved)
              enddo ! l
           else
              call redistribute_dust_column(i,k,izone,gas_shape,1.0_dp,lwarned_unresolved)
           endif

        enddo ! k
     enddo ! i
  enddo ! pop

  ! Rescale back onto the exact target masses (dust_pop%mass), guards
  ! against any floating-point drift accumulated over iterations, and
  ! refreshes dust_mass and icell_not_empty.
  call normalize_dust_density()

  return

end subroutine redistribute_dust_hydrostatic

!*************************************************************

subroutine get_gas_shape(i,k,gas_ref,gas_shape)
  ! Normalised gas density profile along column (i,k), relative to the
  ! innermost cell (j=1), used as the dust settling shape function.
  !
  ! Enforced to be monotonically non-increasing with height : a hydrostatic
  ! passive disk is physically expected to be so, and this guards
  ! gas_shape**correct_strat_l (used below for the more strongly settled
  ! grains, where correct_strat_l can be large) against amplifying Monte
  ! Carlo noise in the underlying Tdust field into a spurious density
  ! spike -- raising even a small upward fluctuation to a large power can
  ! otherwise dominate the column and starve every other cell of dust.

  integer, intent(in) :: i, k
  real(kind=dp), intent(in) :: gas_ref
  real(kind=dp), dimension(nz), intent(out) :: gas_shape

  integer :: j

  gas_shape(1) = 1.0_dp
  do j=2, nz
     gas_shape(j) = max(0.0_dp, min(gas_density(cell_map(i,j,k)) / gas_ref, gas_shape(j-1)))
  enddo

  return

end subroutine get_gas_shape

!*************************************************************

subroutine redistribute_dust_column(i,k,p_l,gas_shape,correct_strat_l,lwarned_unresolved)
  ! Redistributes dust_density_o_n_grains(p_l,:) vertically within column
  ! (i,k) to follow gas_shape(j)**correct_strat_l, keeping the
  ! vertically-integrated dust mass in the column unchanged.

  integer, intent(in) :: i, k, p_l
  real(kind=dp), dimension(nz), intent(in) :: gas_shape
  real(kind=dp), intent(in) :: correct_strat_l
  logical, intent(inout) :: lwarned_unresolved

  integer :: j
  real(kind=dp) :: N_old, N_new
  real(kind=dp), dimension(nz) :: new_density

  N_old = 0.0_dp
  do j=1, nz
     N_old = N_old + dust_density_o_n_grains(p_l,cell_map(i,j,k)) * cell_height(i,j)
  enddo
  if (N_old < tiny_dp) return ! no dust of this species at this radius

  N_new = 0.0_dp
  do j=1, nz
     ! Guard the zero-base case explicitly rather than relying on 0**y semantics :
     ! correct_strat_l is always > 0 in practice (1 from the no-settling branches, or
     ! >0 from the settling_type 1/2 formulas above), so 0**correct_strat_l is itself
     ! well-defined (0.0) even under strict FPE trapping (ifort -fpe0 debug builds).
     ! This guard instead protects against a pathological negative correct_strat_l
     ! (e.g. a user-supplied negative alpha_viscosity in the settling_type 2 formula),
     ! where 0**(negative) is a division by zero, and makes "no gas -> no dust" exact.
     if (gas_shape(j) > 0.0_dp) then
        new_density(j) = gas_shape(j)**correct_strat_l
     else
        new_density(j) = 0.0_dp
     endif
     N_new = N_new + new_density(j) * cell_height(i,j)
  enddo

  if (N_new > tiny_dp) then
     do j=1, nz
        dust_density_o_n_grains(p_l,cell_map(i,j,k)) = new_density(j) * N_old/N_new
     enddo
  else
     ! Settling unresolved at this radius : put all the mass in the innermost cell
     dust_density_o_n_grains(p_l,cell_map(i,1,k)) = N_old / cell_height(i,1)
     do j=2, nz
        dust_density_o_n_grains(p_l,cell_map(i,j,k)) = 0.0_dp
     enddo
     if (.not.lwarned_unresolved) then
        write(*,*) "WARNING: vertical settling unresolved in hydrostatic dust update for some grains/radii"
        lwarned_unresolved = .true.
     endif
  endif

  return

end subroutine redistribute_dust_column

!*************************************************************

subroutine define_density_wall3D()
  ! superimpose a wall with a cosine shape
  ! on the disk
  ! C. Pinte  25/01/2011

  integer :: pop, l, izone, alloc_status, icell
  type(disk_zone_type) :: dz
  type(dust_pop_type), pointer :: d_p

  real(kind=dp) :: rcyl, z, phi, density, factor, hh, mass, h_wall

  real(kind=dp), dimension(:,:), allocatable :: density_wall
  real(kind=dp), dimension(:), allocatable :: wall_mass

  write(*,*) "*********************************************************"
  write(*,*) "Adding 3D wall structure ...."

  if (lvariable_dust) then
     allocate(dust_density_o_n_grains(n_grains_tot,n_cells), stat=alloc_status)
  else
     allocate(dust_density_o_n_grains(n_zones,n_cells), stat=alloc_status)
  endif
  allocate(density_wall(n_grains_tot,n_cells), stat=alloc_status)
  allocate(wall_mass(n_cells), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error wall')
  density_wall = 0.
  wall_mass = 0.

  do pop=1, n_pop
     izone=dust_pop(pop)%zone
     dz=disk_zone(izone)

     if (dz%geometry == 5) then ! wall
        !if (abs(dz%exp_beta) > 1e-6) call error("the wall must have Beta = 0")

        write(*,*) "Wall between", real(dz%rin), "and", real(dz%rmax), "AU"
        h_wall = dz%sclht
        write(*,*) "h_wall =", real(h_wall)

        do icell=1, n_cells
           ! Calculate the density at the cell center
           rcyl = r_grid(icell)
           z = z_grid(icell)
           phi = phi_grid(icell)

           do  l=dust_pop(pop)%ind_debut,dust_pop(pop)%ind_fin
              if (rcyl > dz%rmax) then
                 density = 0.0
              else if (rcyl < dz%rin) then
                 density = 0.0
              else
                 density = n_grains(l) ! constant density in the wall
              endif

              ! Wall height variation in cos(phi/2)
              hh = h_wall * (1.+cos(phi+pi))/2.

              if ((z > 0.).and.(z < hh)) then
                 density_wall(l,icell) = density
                 !if (density > 0.) write(*,*) i,j, k, l, density_wall(i,j,k,l)
              else
                 density_wall(l,icell) = 0.0
              endif
           enddo ! l

        enddo !icell

     endif ! wall
  enddo ! pop

  ! Wall mass normalization
  wall_mass(:) = 0.0

  do pop=1, n_pop
     izone=dust_pop(pop)%zone
     dz=disk_zone(izone)

     if (dz%geometry == 5) then ! wall
        d_p => dust_pop(pop)
        mass = 0.0

        do icell=1,n_cells
           do l=d_p%ind_debut,d_p%ind_fin
              mass=mass + density_wall(l,icell) * M_grain(l) * (volume(icell) * AU3_to_cm3)
           enddo !l
        enddo !icell
        mass =  mass*g_to_Msun

        factor = d_p%mass / mass

        do icell=1,n_cells
           do l=d_p%ind_debut,d_p%ind_fin
              density_wall(l,icell) = density_wall(l,icell) * factor
              wall_mass(icell) = wall_mass(icell) + density_wall(l,icell) * M_grain(l) * volume(icell)
           enddo !l
        enddo ! icell

     endif ! zone = wall
  enddo ! pop

  wall_mass(:) = wall_mass(:) * AU3_to_cm3
  write(*,*) 'Wall dust mass:', real(sum(wall_mass)*g_to_Msun),' Msun'

  ! superposition of the wall on the disk
  dust_density_o_n_grains(:,:) = dust_density_o_n_grains(:,:) + density_wall(:,:)
  dust_mass(:) = dust_mass(:) + wall_mass(:)

  write(*,*) 'Total dust mass in model:', real(sum(dust_mass)*g_to_Msun),' Msun'
  write(*,*) "Done"
  write(*,*) "*********************************************************"

  return

end subroutine define_density_wall3D

!********************************************************************

subroutine check_density_file_Voronoi_variable_dust()

  integer :: unit, status, naxis, readwrite, blocksize, nfound
  character(len=8) :: comment
  integer, dimension(4) :: naxes

  status=0
  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou(unit,status)

  ! Opening file
  readwrite=0
  write(*,*) "Checking "//trim(density_files(1))
  call ftopen(unit,density_files(1),readwrite,blocksize,status)
  if (status /= 0) call error("density file needed")

  call ftgkyj(unit,'NAXIS',naxis,comment,status)
  if (status /= 0) call error("error reading density file")

  nfound=0
  naxes(:) = 0
  call ftgknj(unit,'NAXIS',1,4,naxes,nfound,status)

  if (naxis == 1) then
     ! Voronoi point file (read_Voronoi_fits_file): gas mass per point in HDU 1, positions in
     ! HDU 2, no grain-size dimension
     write(*,*) "Found 1D density structure, using a Voronoi mesh"
     lVoronoi = .true.
     l3D = .true.
     n_cells = naxes(1)
     call ftclos(unit, status)
     call ftfiou(unit, status)
     return
  else
     write(*,*) "Found a structured mesh"
     lVoronoi = .false.
  endif

  if ((nfound /= 3) .and. (nfound /= 4)) then
     write(*,*) "I found", nfound, "axis instead of 3 or 4"
     call error('failed to read the NAXIS keyword in HDU 1 of '//trim(density_files(1))//' file')
  endif

  if (nfound == 3) then
     write(*,*) "No grain size found"
     lvariable_dust = .false.
  else
     lvariable_dust = .true.
     write(*,*) naxes(4), "grain sizes found"
  endif

  ! Closing file
  call ftclos(unit, status)
  call ftfiou(unit, status)

  return

end subroutine check_density_file_Voronoi_variable_dust

!********************************************************************


subroutine read_density_file()
  ! New routine to read density grids
  ! calculated by Yorick directly from SPH data (or other)
  ! Data is directly smoothed onto the MCFOST grid
  ! C. Pinte
  ! 12/0/09
  ! Updated on 09/11/13

  use grains
  use utils

  implicit none

  integer :: status, readwrite, unit, blocksize,nfound,group,firstpix,npixels,j, hdutype, bitpix
  integer :: nullval
  integer, dimension(4) :: naxes
  logical :: anynull, l3D_file
  character(len=80) :: comment

  integer :: k, l, i, izone, n_a, read_n_a, read_gas_density, read_gas_velocity, jj, icell, phik, n_sink
  real(kind=dp) :: mass, factor
  real :: a, tmp, gas2dust

  real :: m_star, x_star, y_star, z_star, vx_star, vy_star, vz_star
  real :: m_planet, x_planet, y_planet, z_planet, vx_planet, vy_planet, vz_planet

  real, dimension(:,:,:,:), allocatable :: sph_dens ! (n_rad,nz,n_az,n_a)
  real, dimension(:,:,:), allocatable :: sph_gas_dens ! (n_rad,nz,n_az)
  real, dimension(:,:,:,:), allocatable :: sph_V ! (n_rad,nz,n_az,3)
  real, dimension(:), allocatable :: a_sph, n_a_sph, log_a_sph, log_n_a_sph ! n_a

  real(kind=dp), dimension(:,:,:,:), allocatable :: sph_dens_dp, sph_V_dp
  real(kind=dp), dimension(:,:,:), allocatable :: sph_gas_dens_dp
  real(kind=dp), dimension(:), allocatable :: a_sph_dp
  real(kind=dp) :: f

  logical :: lread_gas_density, lread_gas_velocity

  integer  :: i_star, n_stars_old

  if (lplanet_az) then ! Planet is along x-axis by default in wakeflow
     RT_n_az = 1
     RT_az_min = planet_az
     RT_az_max = RT_az_min
     write(*,*) "Moving planet #1 to azimuth =", planet_az
     write(*,*) "WARNING: updating the azimuth to:", RT_az_min
  endif

  ! Data reading
  status=0
  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou(unit,status)

  write(*,*) "Reading density file : "//trim(density_files(1))

  readwrite=0
  call ftopen(unit,density_files(1),readwrite,blocksize,status)
  if (status /= 0) call error("density file needed")

  ! Do we read the gas density ?
  status = 0
  call ftgkyj(unit,"read_gas_density",read_gas_density,comment,status)
  if (status /=0) read_gas_density = 0
  write(*,*) "read_gas_density =", read_gas_density
  lread_gas_density = (read_gas_density == 1)

  ! Do we read the gas velocity ?
  status = 0
  call ftgkyj(unit,"read_gas_velocity",read_gas_velocity,comment,status)
  if (status /=0) read_gas_velocity = 0
  write(*,*) "read_gas_velocity =", read_gas_velocity

  n_sink = 0
  status = 0
  call ftgkyj(unit,"N_sink",n_sink,comment,status)
  if (status /=0) n_sink = 0

  if (n_sink > 0) then
     write(*,*) "Found",n_sink,"stars/planets"

     if (n_sink /= 2) call error("Only case with 2 sinks implemented so far")

     call ftgkye(unit,"M_star",M_star,comment,status)
     call ftgkye(unit,"x_star",x_star,comment,status)
     call ftgkye(unit,"y_star",y_star,comment,status)
     call ftgkye(unit,"z_star",z_star,comment,status)
     call ftgkye(unit,"vx_star",vx_star,comment,status)
     call ftgkye(unit,"vy_star",vy_star,comment,status)
     call ftgkye(unit,"vz_star",vz_star,comment,status)

     call ftgkye(unit,"M_planet",M_planet,comment,status)
     call ftgkye(unit,"x_planet",x_planet,comment,status)
     call ftgkye(unit,"y_planet",y_planet,comment,status)
     call ftgkye(unit,"z_planet",z_planet,comment,status)
     call ftgkye(unit,"vx_planet",vx_planet,comment,status)
     call ftgkye(unit,"vy_planet",vy_planet,comment,status)
     call ftgkye(unit,"vz_planet",vz_planet,comment,status)

     n_stars_old = n_stars
     n_stars = n_sink

     if (lfix_star) then
        write(*,*) ""
        write(*,*) "Stellar parameters will not be updated, only the star positions, velocities and masses"
        if (n_stars > n_stars_old) then
           write(*,*) "WARNING: sink with id >", n_stars_old, "will be ignored in the RT"
           n_stars = n_stars_old
        endif

     else
        write(*,*) ""
        write(*,*) "Updating the stellar properties:"
        write(*,*) "There are now", n_stars, "stars in the model"

        ! Keeping the forced accretion rates, new stars with the default values
        call resize_stars(n_stars)

        do i=1, n_stars
           if (.not.star(i)%force_Mdot) then
              star(i)%Mdot = 0. ! Accretion rate is in Msun/year
           endif
        enddo
        star(:)%find_spectrum = .true.
     endif

     i_star = 1
     star(i_star)%x = x_star
     star(i_star)%y = y_star
     star(i_star)%z = z_star
     star(i_star)%vx = vx_star
     star(i_star)%vy = vy_star
     star(i_star)%vz = vz_star
     star(i_star)%M = M_star

     i_star = 2
     star(i_star)%x = x_planet
     star(i_star)%y = y_planet
     star(i_star)%z = z_planet

     star(i_star)%vx = vx_planet
     star(i_star)%vy = vy_planet
     star(i_star)%vz = vz_planet
     star(i_star)%M = M_planet * GxMJup/GxMsun ! Mplanet is given in MJup

     if (.not.lfix_star) call compute_stellar_parameters()
  endif

  lread_gas_velocity = read_gas_velocity >= 1
  vfield_coord = read_gas_velocity ! 1 = cartesian, 2 = cylindrical, 3 = spherical

  status = 0
  group=1
  firstpix=1
  nullval=-999

  !  determine the size of density file
  write(*,*) "Reading dust density ..."
  call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)

  if ((nfound /= 3) .and. (nfound /= 4)) then
     write(*,*) "I found", nfound, "axis instead of 3 or 4"
     call error('failed to read the NAXIS keyword in HDU 1 of '//trim(density_files(1))//' file')
  endif

  if ((naxes(1) /= n_rad).or.((naxes(2) /= nz).and.(naxes(2) /= 2*nz)).or.(naxes(3) /= n_az) ) then
     write(*,*) "# fits_file vs mcfost_grid"
     write(*,*) naxes(1), n_rad
     write(*,*) naxes(2), nz
     write(*,*) naxes(3), n_az
     !write(*,*) naxes(4), n_a
     call error(trim(density_files(1))//" does not have the right dimensions in HDU 1.")
  endif

  if (nfound == 3) then
     n_a = 1
     !write(*,*) "No grain size found"
     npixels=naxes(1)*naxes(2)*naxes(3)
  else
     if (.not.lvariable_dust) then
        !call warning("Forcing variable dust")
        lvariable_dust = .true.
     endif
     n_a = naxes(4)
     !write(*,*) n_a, "grain sizes found"
     npixels=naxes(1)*naxes(2)*naxes(3)*naxes(4)
  endif

  if (lvariable_dust) then
     p_n_cells = n_cells
     p_n_rad=n_rad ; p_nz = nz
  else
     p_n_cells = 1
     p_n_rad=1 ;  p_nz=1
  endif

  if (naxes(2) == 2*nz) then
     l3D_file = .true.
  else
     write(*,*) "The density file only has positive z, making it symmetric"
     l3D_file = .false.
  endif

  if (l3D_file) then
     allocate(sph_dens(n_rad,2*nz,n_az,n_a), a_sph(n_a), n_a_sph(n_a))
  else
     allocate(sph_dens(n_rad,nz,n_az,n_a), a_sph(n_a), n_a_sph(n_a))
  endif
  sph_dens = 0.0 ; a_sph = 0.0 ; n_a_sph = 0.0

  bitpix = 0
  call ftgkyj(unit,"bitpix",bitpix,comment,status)

  ! read_image
  if (bitpix==-32) then
     call ftgpve(unit,group,firstpix,npixels,nullval,sph_dens,anynull,status)
  else if (bitpix==-64) then
     if (l3D_file) then
        allocate(sph_dens_dp(n_rad,2*nz,n_az,n_a))
     else
        allocate(sph_dens_dp(n_rad,nz,n_az,n_a))
     endif

     sph_dens_dp = 0.0_dp
     call ftgpvd(unit,group,firstpix,npixels,nullval,sph_dens_dp,anynull,status)
     sph_dens = real(sph_dens_dp,kind=sp)
     deallocate(sph_dens_dp)
  else
     call error("cannot read bitpix in fits file")
  endif
  if (minval(sph_dens) < 0) call error("Negative density found")
  write(*,*) "Dust density range:", minval(sph_dens), maxval(sph_dens)

  ! In case: eliminate zero values
  sph_dens = sph_dens/maxval(sph_dens) ! normalization before adding a constant
  sph_dens = max(sph_dens,1e10*tiny_real)

  if (n_a > 1) then
     write(*,*) "Reading grain sizes ..."
     read_n_a = 0
     call ftgkyj(unit,"read_n_a",read_n_a,comment,status)
     write(*,*) "read_n_a", read_n_a

     !---------------------------------------------------------
     ! HDU 2 : grain sizes
     !---------------------------------------------------------
     !  move to next hdu
     call ftmrhd(unit,1,hdutype,status)
     nfound=1
     ! Check dimensions
     naxes(:) = 0
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if (nfound /= 1) then
        write(*,*) 'HDU 2 has', nfound, 'dimensions.'
        call error('did not find 1 dimension in HDU 2')
     endif
     if ((naxes(1) /= n_a)) then
        write(*,*) "HDU2 dim is ", naxes(1), "instead of ", n_a
        call error("HDU 2 does not have the right dimension")
     endif
     npixels=naxes(1)

     bitpix=0
     call ftgkyj(unit,"bitpix",bitpix,comment,status)

     ! read_image
     if (bitpix==-32) then
        call ftgpve(unit,group,firstpix,npixels,nullval,a_sph,anynull,status)
     else if (bitpix==-64) then
        allocate(a_sph_dp(n_a)) ; a_sph_dp = 0.0_dp
        call ftgpvd(unit,group,firstpix,npixels,nullval,a_sph_dp,anynull,status)
        a_sph = real(a_sph_dp,kind=sp)
        deallocate(a_sph_dp)
     else
        call error("cannot read bitpix in fits file")
     endif

     ! read_image
     ! Check that grains are sorted
     do i=1, n_a-1
        if (a_sph(i) >= a_sph(i+1)) then
           write(*,*) "I found the follwing grain sizes in the fits :"
           do j=1, n_a
              write(*,*) a_sph(j)
           enddo
           call error("grains must be ordered from small to large")
        endif
     enddo


     ! Read grain size distribution if needed (dn(a) / da)
     if (read_n_a==1) then
        write(*,*) "Reading grain size distribution ..."

        !---------------------------------------------------------
        ! HDU 3 : nombre de grains
        !---------------------------------------------------------
        !  move to next hdu
        call ftmrhd(unit,1,hdutype,status)

        nfound = 0 ; naxes = 0 ;
        ! Check dimensions
        call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
        if (nfound /= 1) then
           write(*,*) 'HDU 3 has', nfound, 'dimensions.'
           call error('did not find 1 dimension in HDU 3')
        endif
        if ((naxes(1) /= n_a)) then
           write(*,*) "HDU 3 dim is ", naxes(1), "instead of ", n_a
           call error("HDU 3 does not have the right dimension")
        endif
        npixels=naxes(1)

        bitpix = 0
        call ftgkyj(unit,"bitpix",bitpix,comment,status)

        ! read_image
        if (bitpix==-32) then
           call ftgpve(unit,group,firstpix,npixels,nullval,n_a_sph,anynull,status)
        else if (bitpix==-64) then
           allocate(a_sph_dp(n_a)) ; a_sph_dp = 0.0_dp
           call ftgpvd(unit,group,firstpix,npixels,nullval,a_sph_dp,anynull,status)
           n_a_sph = real(a_sph_dp,kind=sp)
           deallocate(a_sph_dp)
        else
           call error("cannot read bitpix in fits file")
        endif

        tmp = sum(n_a_sph)
        write(*,*) "The following grain sizes were found in the fits file:"
        do i=1,n_a
           n_a_sph(i) = n_a_sph(i) / tmp
           write(*,*) i, a_sph(i), "microns, relative number density =", n_a_sph(i)
           ! Checking values as we will take the log a bit later
           if (a_sph(i) < 0.0_sp) call error("grain sizes must be > 0")
           if (n_a_sph(i) < 0.0_sp) call error("grain number density must be > 0")
        enddo
        write(*,*) "These densities will be used to set the integrated grain size distribution"
        write(*,*) "Densities will be interpolated on the grain sizes defined"
        write(*,*) "in the parameter file"

        if (n_pop > 1) call error("density fits interface only works for 1 dust pop")

        allocate(log_a_sph(n_a), log_n_a_sph(n_a))
        log_a_sph = log(a_sph) ; log_n_a_sph = log(n_a_sph)

        ! Multiply by a because da = a.dln(a)
        do k=1, n_grains_tot
           a = r_grain(k)
           ! todo : peut etre optimise sans interp
           n_grains(k) = exp( interp(log_n_a_sph, log_a_sph, log(a)) )  * a
        enddo !k

        ! Normalization of all grains within a population
        n_grains = n_grains / sum(n_grains)
     else
        write(*,*) "The following grain sizes were found in the fits file:"
        do i=1,n_a
           write(*,*) i, a_sph(i), "microns"
        enddo
        write(*,*) "Using values from parameter file to set the integrated grain size distribution"
     endif

  else ! n_a > 1
     write(*,*) "Using grain size distribution from parameter file"
     a_sph(1) = 1.0
  endif

  !-----------------------------
  ! Gas density
  !-----------------------------
  if (lread_gas_density) then
     write(*,*) "Reading gas density ..."
     call ftgkye(unit,"gas_dust_ratio",gas2dust,comment,status)

     if (status == 0) then
        write(*,*) "Updating gas-to-dust ratio to", gas2dust
        disk_zone(1)%gas_to_dust = gas2dust
     endif
     status = 0

     if (l3D_file) then
        allocate(sph_gas_dens(n_rad,2*nz,n_az))
     else
        allocate(sph_gas_dens(n_rad,nz,n_az))
     endif
     sph_gas_dens = 0.0

     !  move to next hdu
     call ftmrhd(unit,1,hdutype,status)

     nfound = 0 ; naxes = 0 ;
     !  determine the size of density file
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if (nfound /= 3) then
        write(*,*) 'Gas density:'
        write(*,*) "I found", nfound, "axis instead of 3, status=", status
        call error('failed to read the NAXISn keywords of '//trim(density_files(1)))
     endif

     if ((naxes(1) /= n_rad).or.((naxes(2) /= nz).and.(naxes(2) /= 2*nz)).or.(naxes(3) /= n_az) ) then
        write(*,*) "# fits_file vs mcfost_grid"
        write(*,*) naxes(1), n_rad
        write(*,*) naxes(2), nz
        write(*,*) naxes(3), n_az
        call error(trim(density_files(1))//" does not have the right dimensions.")
     endif
     npixels=naxes(1)*naxes(2)*naxes(3)

     bitpix = 0
     call ftgkyj(unit,"bitpix",bitpix,comment,status)

     ! read_image
     if (bitpix==-32) then
        call ftgpve(unit,group,firstpix,npixels,nullval,sph_gas_dens,anynull,status)
     else if (bitpix==-64) then
        if (l3D_file) then
           allocate(sph_gas_dens_dp(n_rad,2*nz,n_az))
        else
           allocate(sph_gas_dens_dp(n_rad,nz,n_az))
        endif
        sph_gas_dens_dp = 0.0_dp
        call ftgpvd(unit,group,firstpix,npixels,nullval,sph_gas_dens_dp,anynull,status)
        sph_gas_dens = real(sph_gas_dens_dp,kind=sp)
        deallocate(sph_gas_dens_dp)
     else
        call error("cannot read bitpix in fits file")
     endif

     write(*,*) "Gas density range:", minval(sph_gas_dens), maxval(sph_gas_dens)

     ! In case: eliminate zero values
     sph_gas_dens = sph_gas_dens/maxval(sph_gas_dens) ! normalization before adding a constant
     sph_gas_dens = max(sph_gas_dens,1e10*tiny_real)
  endif ! lread_gas_density

  !------------------------
  ! Velocity field
  !------------------------
  if (lread_gas_velocity) then
     write(*,*) "Reading gas velocity ..."
     if (vfield_coord == 1) then
        write(*,*) "Velocity field is in Cartesian coordinates."
     else if (vfield_coord == 2) then
        write(*,*) "Velocity field is in cylindrical coordinates."
     else if (vfield_coord == 3) then
        write(*,*) "Velocity field is in spherical coordinates."
     else
        write(*,*) "*** vfield_coord =", vfield_coord
        call error("Unkown coordinate system for velocity field")
     endif
     lvelocity_file = .true.

     if (l3D_file) then
        allocate(sph_V(n_rad,2*nz,n_az,3))
     else
        allocate(sph_V(n_rad,nz,n_az,3))
     endif
     sph_V = 0.0

     ! move to next hdu
     call ftmrhd(unit,1,hdutype,status)

     nfound = 0 ; naxes = 0 ;

     !  determine the size of density file
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if (nfound /= 4) then
        write(*,*) 'Gas velocity:'
        write(*,*) "I found", nfound, "axis instead of 4"
        call error('failed to read the NAXISn keywords of '//trim(density_files(1))//' file.')
     endif

     if ((naxes(1) /= n_rad).or.((naxes(2) /= nz).and.(naxes(2) /= 2*nz)).or.(naxes(3) /= n_az).or.(naxes(4) /= 3) ) then
        write(*,*) "# fits_file vs mcfost_grid"
        write(*,*) naxes(1), n_rad
        write(*,*) naxes(2), nz
        write(*,*) naxes(3), n_az
        write(*,*) naxes(4), 3
        call error(trim(density_files(1))//" does not have the right dimensions.")
     endif
     npixels=naxes(1)*naxes(2)*naxes(3)*naxes(4)

     bitpix = 0
     call ftgkyj(unit,"bitpix",bitpix,comment,status)

     ! read_image
     if (bitpix==-32) then
        call ftgpve(unit,group,firstpix,npixels,nullval,sph_V,anynull,status)
     else if (bitpix==-64) then
        if (l3D_file) then
           allocate(sph_V_dp(n_rad,2*nz,n_az,3))
        else
           allocate(sph_V_dp(n_rad,nz,n_az,3))
        endif
        sph_V_dp = 0.0_dp
        call ftgpvd(unit,group,firstpix,npixels,nullval,sph_V_dp,anynull,status)
        sph_V = real(sph_V_dp,kind=sp)
        deallocate(sph_V_dp)
     else
        call error("cannot read bitpix in fits file")
     endif

     sph_V = sph_V
     write(*,*) "Velocity range:", minval(sph_V), maxval(sph_V)

     allocate(vfield3d(n_cells,3))
  endif ! lread_gas_velocity

  call ftclos(unit, status)
  call ftfiou(unit, status)


  ! Passing the densities and velocities to mcfost arrays
  do k=1, n_az
     do j=j_start,nz
        if (l3D_file) then
           jj = j
           if (jj > 0) then
              jj = nz + jj
           else
              jj = nz+1 + jj
           endif
        else
           jj = abs(j)
        endif
        if (j==0) then
           !gas_density(cell_map(i,j,k)) =0.0
        else
           do i=1, n_rad
              icell = cell_map(i,j,k)
              if (lread_gas_density) then
                 gas_density(icell) = sph_gas_dens(i,jj,k)
              else
                 gas_density(icell) = sph_dens(i,jj,k,1) ! gas = smallest particles
              endif

              if (lread_gas_velocity) then
                 vfield3d(icell,:) = sph_V(i,jj,k,:)
                 if ((.not.l3D_file).and.(j<0)) vfield3d(icell,3) = - vfield3d(icell,3)
              endif
           enddo ! i
        endif ! j==0
     enddo !j
  enddo ! k

  ! Gas mass calculation for the zone
  mass = 0.
  do icell=1,n_cells
     mass = mass + gas_density(icell) *  mu_mH * volume(icell)
  enddo !icell
  mass =  mass * AU3_to_m3 * g_to_Msun

  ! Normalization
  if (mass > 0.0) then ! for the case where gas_to_dust = 0.
     factor = disk_zone(1)%diskmass * disk_zone(1)%gas_to_dust / mass

     ! total_sum over zones for final density
     do icell=1,n_cells
        gas_density(icell) = gas_density(icell) * factor
     enddo ! icell
  else
     call error('Gas mass is 0')
  endif

  ! Gas mass array
  do icell=1,n_cells
     gas_mass(icell) =  gas_density(icell) * mu_mH * volume(icell) * AU3_to_m3
  enddo ! icell
  write(*,*) 'Total  gas mass in model:', real(sum(gas_mass) * g_to_Msun),' Msun'

  if (lvariable_dust) then
     write(*,*) "Differential spatial distribution"
     l=1
     do k=1,n_grains_tot
        if (n_grains(k) > 0.0_dp) then
           if (r_grain(k) < a_sph(1)) then  ! Small grains
              do phik=1, n_az
                 do j=j_start,nz
                    if (j==0) cycle
                    if (l3D_file) then
                       if (j > 0) then
                          jj = j + nz
                       else
                          jj = j + nz + 1
                       endif
                    else
                       jj = abs(j)
                    endif
                    do i=1, n_rad
                       dust_density_o_n_grains(k,cell_map(i,j,phik)) = sph_dens(i,jj,phik,1) / n_grains(k)
                    enddo ! i
                 enddo ! j
              enddo ! phik
           else if (r_grain(k) > a_sph(n_a)) then ! Large grains
              do phik=1, n_az
                 do j=j_start,nz
                    if (l3D_file) then
                       if (j > 0) then
                          jj = j + nz
                       else
                          jj = j + nz + 1
                       endif
                    else
                       jj = abs(j)
                    endif
                    if (j==0) cycle
                    do i=1, n_rad
                       dust_density_o_n_grains(k,cell_map(i,j,phik)) = sph_dens(i,jj,phik,n_a) / n_grains(k)
                    enddo ! i
                 enddo ! j
              enddo ! phik
           else  ! Other grains : interpolation
              if (r_grain(k) > a_sph(l+1)) l = l+1
              f = (r_grain(k)-a_sph(l))/(a_sph(l+1)-a_sph(l))

              do phik=1, n_az
                 do j=j_start,nz
                    if (j==0) cycle
                    if (l3D_file) then
                       if (j > 0) then
                          jj = j + nz
                       else
                          jj = j + nz + 1
                       endif
                    else
                       jj = abs(j)
                    endif
                    do i=1, n_rad
                       dust_density_o_n_grains(k,cell_map(i,j,phik)) = &
                            ( sph_dens(i,jj,phik,l) + f * ( sph_dens(i,jj,phik,l+1) -  sph_dens(i,jj,phik,l) ) ) / n_grains(k)
                    enddo ! phik
                 enddo ! j
              enddo ! i
           endif
        else
           dust_density_o_n_grains(k,:) = 0.0_dp
        endif
     enddo
  else ! All grains follow the gas
     write(*,*) "Constant spatial distribution"
     do izone=1, n_zones
        do phik=1, n_az
           do j=j_start,nz
              if (j==0) cycle
              if (l3D_file) then
                 if (j > 0) then
                    jj = j + nz
                 else
                    jj = j + nz + 1
                 endif
              else
                 jj = abs(j)
              endif
              do i=1, n_rad
                 dust_density_o_n_grains(izone,cell_map(i,j,phik)) = sph_dens(i,jj,phik,1)
              enddo ! i
           enddo ! j
        enddo ! phik
     enddo ! izone
  endif  !lvariable_dust

  call normalize_dust_density()
  deallocate(sph_dens,a_sph)

  return

end subroutine read_density_file

!**********************************************************

subroutine read_Voronoi_fits_file(filename, x,y,z,h,vx,vy,vz,particle_id, massgas,n_points)

  use Voronoi_grid, only : estimate_smoothing_length


  character(len=*), intent(in) :: filename

  real(dp), intent(out), dimension(:),   allocatable :: x,y,z,h,vx,vy,vz,massgas
  integer, intent(out), dimension(:),   allocatable :: particle_id
  integer, intent(out) :: n_points

  real, dimension(:,:), allocatable :: xyz_sp
  real(kind=dp), dimension(:,:), allocatable :: xyz_dp
  real, dimension(:), allocatable :: mass_sp

  integer :: status, readwrite, unit, blocksize,nfound,group,firstpix,npixels,hdutype, bitpix, nullval, i
  logical :: anynull
  character(len=80) :: comment
  integer, dimension(4) :: naxes


  write(*,*) "Reading Voronoi fits file: "//trim(filename)

  ! Data reading
  status=0
  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou(unit,status)

  readwrite=0
  call ftopen(unit,filename,readwrite,blocksize,status)
  if (status /= 0) call error("density file needed")

  status = 0
  group=1
  firstpix=1
  nullval=-999
  call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)

  if ((nfound /= 1)) then
     write(*,*) "I found", nfound, "axis instead of 1"
     call error('failed to read the NAXIS keyword in HDU 1 of '//trim(filename))
  endif

  n_points = naxes(1)
  npixels = naxes(1)

  allocate(massgas(n_points), x(n_points),y(n_points),z(n_points), h(n_points), particle_id(n_points))
  h = 1e-6 * huge_dp

  bitpix = 0
  call ftgkyj(unit,"bitpix",bitpix,comment,status)

  if (bitpix==-32) then
     allocate(mass_sp(n_points))
     call ftgpve(unit,group,firstpix,npixels,nullval,mass_sp,anynull,status)
     massgas = mass_sp
     deallocate(mass_sp)
  else if (bitpix==-64) then
     call ftgpvd(unit,group,firstpix,npixels,nullval,massgas,anynull,status)
  else
     call error("cannot read bitpix in fits file")
  endif


  !---------------------------------------------------------
  ! hdu2 is particle positions
  !---------------------------------------------------------
  !  move to next hdu
  call ftmrhd(unit,1,hdutype,status)
  nfound=1
  ! Check dimensions
  naxes(:) = 0
  call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
  if (nfound /= 2) then
     write(*,*) 'HDU 2 has', nfound, 'dimensions.'
     call error('did not find 2 dimension in HDU 2')
  endif
  if ((naxes(1) /= 3)) then
     write(*,*) "HDU2 dim 1 is ", naxes(1), "instead of 3"
     call error("HDU 2 does not have the right dimension")
  endif
  if ((naxes(2) /= n_points)) then
     write(*,*) "HDU2 dim 2 is ", naxes(2), "instead of ", n_points
     call error("HDU 2 does not have the right dimension")
  endif

  npixels=naxes(1)*naxes(2)

  bitpix=0
  call ftgkyj(unit,"bitpix",bitpix,comment,status)

  ! read_image
  if (bitpix==-32) then
     allocate(xyz_sp(3,n_points))
     call ftgpve(unit,group,firstpix,npixels,nullval,xyz_sp,anynull,status)
     x = xyz_sp(1,:)
     y = xyz_sp(2,:)
     z = xyz_sp(3,:)
     deallocate(xyz_sp)
  else if (bitpix==-64) then
     allocate(xyz_dp(3,n_points))
     call ftgpvd(unit,group,firstpix,npixels,nullval,xyz_dp,anynull,status)
     x = xyz_dp(1,:)
     y = xyz_dp(2,:)
     z = xyz_dp(3,:)
     deallocate(xyz_dp)
  else
     call error("cannot read bitpix in fits file")
  endif

  !---------------------------------------------------------
  ! optional hdu3: smoothing length of each point [au]. It sets which cells the tesselation
  ! cuts (larger than 3 h), and the MRW is not used in cut cells
  !---------------------------------------------------------
  call ftmrhd(unit,1,hdutype,status)
  if (status == 0) then
     naxes(:) = 0
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if ((nfound /= 1) .or. (naxes(1) /= n_points)) then
        write(*,*) "HDU 3 has", nfound, "dimensions and", naxes(1), "elements instead of 1 and", n_points
        call error("HDU 3 (smoothing length) does not have the right dimension")
     endif
     bitpix = 0
     call ftgkyj(unit,"bitpix",bitpix,comment,status)
     if (bitpix==-32) then
        allocate(mass_sp(n_points))
        call ftgpve(unit,group,firstpix,n_points,nullval,mass_sp,anynull,status)
        h = mass_sp
        deallocate(mass_sp)
     else if (bitpix==-64) then
        call ftgpvd(unit,group,firstpix,n_points,nullval,h,anynull,status)
     else
        call error("cannot read bitpix of HDU 3 (smoothing length)")
     endif
     if (status /= 0) call error("reading HDU 3 (smoothing length) of "//trim(filename))
     write(*,*) "Smoothing lengths read from HDU 3"
  else
     ! no hdu3: SPH estimate from the 58 nearest points
     status = 0
     call ftcmsg()
     call estimate_smoothing_length(n_points, x, y, z, massgas, h)
     write(*,*) "No smoothing length in the file (HDU 3): estimated from the 58 nearest points"
  endif

  call ftclos(unit, status)
  call ftfiou(unit, status)

  do i=1,n_points
     particle_id(i) = i
  enddo
  SPH_keep_particles = 1.0

  return

end subroutine read_Voronoi_fits_file

!**********************************************************

subroutine normalize_dust_density(disk_dust_mass)
  ! Normalize the dust density to follow the slope in n_grains
  ! and the mass in each dust population
  !
  ! Note : the slope n_grains is already present in define_dust_density but we redo it here
  ! as it might not be the case when using density files

  real(kind=dp), intent(in), optional :: disk_dust_mass
  integer :: icell, l, k, i, j, izone, pop

  real(kind=dp) :: total_sum, mass, factor, f

  type(disk_zone_type) :: dz
  type(dust_pop_type), pointer :: d_p

  if (present(disk_dust_mass)) then
     f = disk_dust_mass/diskmass ! scaling factor compared to value in parameter file
  else
     f = 1.0_dp ! using the parameter file value
  endif

  ! Normalization: 1 grain of each size in the disk
  ! then 1 grain in total in the disk
  if (lvariable_dust) then
     do l=1,n_grains_tot
        total_sum=0.0_dp
        do icell=1,n_cells
           if (dust_density_o_n_grains(l,icell) <= 0.0_dp) dust_density_o_n_grains(l,icell) = 0.0_dp
           total_sum=total_sum+dust_density_o_n_grains(l,icell)*volume(icell)
        enddo !icell
        ! Sum dust_density_o_n_grains * n_grains = 1  over the whole disc
        if (total_sum > tiny_dp) dust_density_o_n_grains(l,:) = dust_density_o_n_grains(l,:) / total_sum
     enddo !l
  endif


  ! Dust normalization: recalculate total mass per zone from density (useful when edge /= 0)
  dust_mass(:) = 0.0_dp
  if (lvariable_dust) then
     do pop=1, n_pop
        d_p => dust_pop(pop)
        total_sum = 0.0_dp
        do icell=1, n_cells
           do l=d_p%ind_debut, d_p%ind_fin
              total_sum = total_sum + dust_density_o_n_grains(l,icell) * n_grains(l) * M_grain(l) * volume(icell)
           enddo
        enddo
        total_sum =  total_sum * AU3_to_cm3 * g_to_Msun

        if (total_sum > tiny_dp) then
           ! f: total dust mass given by the caller (e.g. from the hydro dump) relative to
           ! the parameter file. It was only applied without variable dust
           factor = f * d_p%mass / total_sum
           do icell=1, n_cells
              do l=d_p%ind_debut, d_p%ind_fin
                 dust_density_o_n_grains(l,icell) = dust_density_o_n_grains(l,icell) * factor
                 dust_mass(icell) = dust_mass(icell) + (dust_density_o_n_grains(l,icell)* n_grains(l) * M_grain(l) * volume(icell))
              enddo
           enddo
        endif
     enddo
  else   ! case .not.lvariable_dust
     do izone=1, n_zones
        dz=disk_zone(izone)
        if (dz%geometry /= 5) then
           total_sum = 0.0_dp
           do icell=1,n_cells
              total_sum = total_sum + dust_density_o_n_grains(izone,icell) * volume(icell)
           enddo

           if (total_sum > tiny_dp) then
              ! We scale dust_density_o_n_grains(izone,:) so it integrates to the total mass of the zone in g
              factor = (dz%diskmass * f) / (total_sum * AU3_to_cm3 * g_to_Msun)
              dust_density_o_n_grains(izone,:) =  dust_density_o_n_grains(izone,:) * factor

              do pop=1, n_pop
                 if (dust_pop(pop)%zone == izone) then
                    do icell=1,n_cells
                       ! dust_density_o_n_grains already contains the total zone mass in g/cm3
                       ! We still need to multiply by populate mass fraction to get dust_mass(icell)
                       dust_mass(icell) = dust_mass(icell) + &
                            dust_density_o_n_grains(izone,icell) * dust_pop(pop)%frac_mass * volume(icell)
                    enddo
                 endif
              enddo
           endif
        endif
     enddo
  endif

  dust_mass(:) = dust_mass(:) * AU3_to_cm3

  write(*,*) 'Total dust mass in model:', real(sum(dust_mass)*g_to_Msun),' Msun'
  if (sum(dust_mass) < tiny_dp) call error("Something went wrong, there is no dust in the disk")

  if (lcorrect_density) then
     write(*,*) "Correcting density ..."
     do i=1, n_rad
        icell = cell_map(i,1,1)
        if ((r_grid(icell) >= correct_density_Rin).and.(r_grid(icell) <= correct_density_Rout)) then
           do j=j_start,nz
              if (j==0) cycle
              do k=1, n_az
                 icell = cell_map(i,j,k)
                 dust_density_o_n_grains(:,icell) = dust_density_o_n_grains(:,icell) * correct_density_factor
                 dust_mass(icell) = dust_mass(icell) *  correct_density_factor
              enddo !k
           enddo ! j
        endif
     enddo

     write(*,*) 'Total corrected dust mass in model:', real(sum(dust_mass)*g_to_Msun),' Msun'
  endif

  ! Zero padding for z > zmax points sent to index j=0
  ! Only valid for cylindrical case, but no issue for spherical case
  ! if (lcylindrical) dust_density_o_n_grains(:,nz+1,:,:) = dust_density_o_n_grains(:,nz,:,:)

  call find_non_empty_cell()

  return

end subroutine normalize_dust_density

!**********************************************************

subroutine find_non_empty_cell()

  integer :: icell

  search_not_empty : do icell=1,n_cells
     if (dust_mass(icell) > tiny_real) then
        icell_not_empty = icell
        exit search_not_empty
     endif
  enddo search_not_empty

  write(*,*) "Reference cell is #", icell_not_empty

  return

end subroutine find_non_empty_cell

!**********************************************************

subroutine read_Sigma_file()
  ! New routine to read a surface density
  ! C. Pinte
  ! 22/01/15

  integer :: status, readwrite, unit, blocksize,nfound,group,firstpix,npixels, bitpix
  integer :: nullval, alloc_status
  integer, dimension(2) :: naxes
  logical :: anynull
  character(len=80) :: comment
  real, dimension(:,:), allocatable :: sigma_sp

  ! Data reading
  status=0
  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou(unit,status)
  if (status /= 0) call error("surface density file, cannot get a free unit")
  write(*,*) "Reading surface density file : "//trim(sigma_file)

  if (n_zones > 1) then
     write(*,*) "This surface density will be applied to zone 1"
     ! todo : a verifier apres reordering
  endif

  readwrite=0
  call ftopen(unit,sigma_file,readwrite,blocksize,status)
  if (status /= 0) call error("surface density file needed")

  group=1
  firstpix=1
  nullval=-999

  ! Determine the size of density file
  nfound = 0 ! to fix ifort bug
  call ftgknj(unit,'NAXIS',1,2,naxes,nfound,status)
  if ((nfound < 1).or.(nfound > 2)) then
     write(*,*) "nfound = ", nfound, "instead of 1 or 2"
     call error('failed to read the NAXISn keywords of '//trim(sigma_file)//' file.')
  endif

  if ((naxes(1) /= n_rad)) then
     write(*,*) "Axis #1 (radius) :  fits_file vs mcfost_grid"
     write(*,*) naxes(1), n_rad
     call error(trim(sigma_file)//" does not have the right dimensions.")
  endif

  if (nfound==2) then
     if ((naxes(2) /= n_az)) then
        write(*,*) "Axis #2 (azimuth):  fits_file vs mcfost_grid"
        write(*,*) naxes(1), n_az
        call error(trim(sigma_file)//" does not have the right dimensions.")
     endif
     npixels = naxes(1) * naxes(2)
  else
     npixels = naxes(1)
  endif

  bitpix = 0
  call ftgkyj(unit,"bitpix",bitpix,comment,status)

  ! read_image
  allocate(Surface_density(n_rad,n_az), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error Sigma')
  Surface_density = 0.0_dp

  if (bitpix==-32) then
     allocate(sigma_sp(n_rad,n_az))
     sigma_sp = 0.0_dp
     call ftgpve(unit,group,firstpix,npixels,nullval,sigma_sp,anynull,status)
     surface_density = real(sigma_sp,kind=dp)
     deallocate(sigma_sp)
  else if (bitpix==-64) then
     call ftgpvd(unit,group,firstpix,npixels,nullval,surface_density,anynull,status)
  else
     call error("cannot read bitpix in fits file")
  endif

  ! Au cas ou
  surface_density = max(surface_density,tiny_dp)

  call ftclos(unit, status)
  call ftfiou(unit, status)

  return

end subroutine read_Sigma_file

!**********************************************************************

real(kind=dp) function omega_tau(rho,H,l)
  ! For Sebastien Fromang's calculations
  ! rho must be in g.cm-3

  real(kind=dp), intent(in) :: rho, H
  integer, intent(in) :: l

  integer :: ipop

  ipop = grain(l)%pop
  !write(*,*) ipop, dust_pop(ipop)%rho1g_avg, rho
  if (rho > tiny_dp) then
     omega_tau = dust_pop(ipop)%rho1g_avg*(r_grain(l)*mum_to_cm) / (rho * mu_mH/m_to_cm**3 * H*AU_to_cm)
  else
     omega_tau = huge_dp
  endif

  return

end function omega_tau

!**********************************************************************

subroutine densite_Seb_Charnoz()

  integer :: Nr_Seb, Nz_Seb, Na_Seb
  real(kind=dp), dimension(n_grains_tot) :: density_Seb, taille_grains_Seb, N_grains
  real(kind=dp) :: Rmin, Dr, Zmin, Dz
  real(kind=dp) :: Rmin_mcfost, Dr_mcfost, Zmin_mcfost, Dz_mcfost

  real(kind=dp) :: total_sum
  integer :: ii, jj, i, j, k, l, icell

  write(*,*) "***********************************************"
  write(*,*) "Reading results from Sebastien Charnoz ..."
  open(unit=1,file="/Volumes/home/cpinte/Seb_C/twhydra_simuturb_mcfost.dat",status="old")
  read(1,*)
  read(1,*) Nr_Seb, Nz_Seb, Na_Seb

  if ((Nr_Seb /= n_rad).or.(Nz_Seb /= nz)) call error("Spatial grid does not match!")
  if (Na_Seb /= n_grains_tot) call error("Grain size grid does not match!")

  read(1,*)
  read(1,*) taille_grains_Seb
  r_grain(:) = taille_grains_Seb(:) * m_to_mum ! conversion to micron

  read(1,*)
  total_sum = 0.
  do i=1,n_rad
     do j=1, nz
        Rmin_mcfost = r_lim(i-1)
        Dr_mcfost = r_lim(i) - r_lim(i-1)
        Zmin_mcfost = z_lim(i,j)
        Dz_mcfost = z_lim(i,j+1) -  z_lim(i,j)

        read(1,*)  ii, jj, Rmin, Dr, Zmin, Dz, density_Seb(:)

        if (is_diff(Rmin,Rmin_mcfost).and.(j==1)) write(*,*) "Problem: R cell", i, Rmin, Rmin_mcfost
        if (is_diff(Dr,Dr_mcfost).and.(j==1)) write(*,*) "Problem: Dr cell", i, Dr, Dr_mcfost
        if (is_diff(Zmin,Zmin_mcfost)) write(*,*) "Problem: Z cell", i,j, Zmin, Zmin_mcfost
        if (is_diff(Dz,Dz_mcfost))  write(*,*) "Problem: Dz cell", i,j

        icell = cell_map(i,j,1) ! only 2D
        dust_density_o_n_grains(:,icell) = density_Seb(:) / (volume(icell)*AU3_to_cm3) ! conversion to volume density
        total_sum = total_sum +  1.6 * 4.*pi/3. *  (mum_to_cm)**3 * sum( dust_density_o_n_grains(:,icell) * r_grain(:)**3 )
     enddo ! j
  enddo !i
  write(*,*) "Dust mass from Seb's file :", real(total_sum * g_to_Msun), "Msun"

  ! Re-populating the grain array
  ! the heating methods etc. do not change

  do k=1, n_grains_tot
     total_sum = 0.0_dp
     do icell=1,n_cells
        total_sum = total_sum + dust_density_o_n_grains(k,icell) * volume(icell)
     enddo
     N_grains(k) = total_sum
  enddo
  n_grains(:) = N_grains(:)/sum(N_grains(:))

  ! We need to redivide by n_grains
  do k=1, n_grains_tot
     dust_density_o_n_grains(k,:) = dust_density_o_n_grains(k,:)/ n_grains(k)
  enddo

  do icell=1,n_cells
     do l=1,n_grains_tot
        dust_mass(icell) = dust_mass(icell) + dust_density_o_n_grains(l,icell) * n_grains(l) * M_grain(l) * volume(icell)
     enddo !l
  enddo ! icell

  dust_mass(:) = dust_mass(:) * AU3_to_cm3 * 1600./3500 ! TMP

  write(*,*) 'Total dust mass in model  :', real(sum(dust_mass)*g_to_Msun),'Msun'

  call find_non_empty_cell()

  write(*,*) "Done"
  write(*,*) "***********************************************"

end subroutine densite_Seb_Charnoz

!**********************************************************

subroutine densite_Seb_Charnoz2()

  implicit none

  integer :: status, readwrite, unit, blocksize,nfound,group,firstpix,nbuffer,npixels,j
  integer :: nullval
  integer, dimension(2) :: naxes
  logical :: anynull

  integer :: k, l, i, icell
  real(kind=dp) :: total_sum, somme2

  real, dimension(n_rad,nz) :: dens

  dens = 0.

  ! Data reading
  status=0
  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou(unit,status)

  write(*,*) "Density structure from Seb. Charnoz" ;
  write(*,*) "Reading density file : "//trim(density_files(1))

  readwrite=0
  call ftopen(unit,density_files(1),readwrite,blocksize,status)
  if (status /= 0) call error("density file needed")

  group=1
  firstpix=1
  nullval=-999

  !  determine the size of density file
  call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
  if (nfound /= 2) call error('failed to read the NAXISn keywords of '//trim(density_files(1))//' file.')

  if ((naxes(1) /= n_rad).or.(naxes(2) /= nz) ) then
     write(*,*) "# fits_file vs mcfost_grid"
     write(*,*) naxes(1), n_rad
     write(*,*) naxes(2), nz
     call error(trim(density_files(1))//" does not have the right dimensions.")
  endif

  npixels=naxes(1)*naxes(2)

  nbuffer=npixels
  ! read_image
  call ftgpve(unit,group,firstpix,nbuffer,nullval,dens,anynull,status)

  call ftclos(unit, status)
  call ftfiou(unit, status)

  ! Au cas ou
  dens = dens + tiny_real

  total_sum = 0
  somme2 = 0
  do j=1, nz
     !write(*,*) j, z_lim(1,j+1)-z_lim(1,j)
     somme2 = somme2 + dens(1,j) * (z_lim(1,j+1)-z_lim(1,j)) * AU_to_m * 2. ! SI : kg/m^2
  enddo
  write(*,*) "Surface density at 1st radius (g/cm-2) =", somme2 * 1000. / 100**2 ! g/cm-2
  ! END VERIF


  ! All grains follow the gas
  ! dens is the dust volume density in SI: kg/m^3
  do k=1,n_grains_tot
     do i=1, n_rad
        do j=1,nz
           dust_density_o_n_grains(k,cell_map(i,j,1)) = dens(i,j) ! only 2D
        enddo
     enddo
  enddo

  ! kg/m^3  ---> part/cm^3
  dust_density_o_n_grains = dust_density_o_n_grains / ( (cm_to_m)**3  * dust_pop(1)%avg_grain_mass * 1e3)

  ! BUG fix : missing a factor
  dust_density_o_n_grains = dust_density_o_n_grains * 1e-6
  write(*,*) "Done"

  do icell=1,n_cells
     do l=1,n_grains_tot
        dust_mass(icell) = dust_mass(icell) + dust_density_o_n_grains(l,icell) * n_grains(l) * M_grain(l) * volume(icell)
     enddo !l
  enddo ! icell

  dust_mass(:) = dust_mass(:) * AU3_to_cm3

  write(*,*) 'Total dust mass in model :', real(sum(dust_mass)*g_to_Msun),' Msun'

  call find_non_empty_cell()

  write(*,*) "Density from Seb. Charnoz set up OK"

  return

end subroutine densite_Seb_Charnoz2

!************************************************************

subroutine reduce_density(icell, factor)

  integer, intent(in) :: icell
  real, intent(in) :: factor

  gas_density(icell)     = factor * gas_density(icell)
  gas_mass(icell)       = factor * gas_mass(icell)
  dust_density_o_n_grains(:,icell) = factor * dust_density_o_n_grains(:,icell)
  dust_mass(icell)           = factor * dust_mass(icell)

  return

end subroutine reduce_density

!***********************************************************

end module density
