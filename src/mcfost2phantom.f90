module mcfost2phantom

  implicit none

  ! The arrays sized by the number of cells and of stars are allocated once, on the first
  ! call to run_mcfost_phantom, for the maximum number of particles (max_particles, given
  ! to init_mcfost_phantom, phantom's maxp) and of sinks (size of xyzmh_ptmass).
  integer, save, private :: n_particles_max = 0 ! 0: not given, the first call's number is used
  integer, save, private :: n_cells_alloc = 0   ! 0: not allocated yet
  integer, save, private :: n_stars_alloc = 0   ! number of stars the stellar arrays are allocated for

contains

  subroutine init_mcfost_phantom(mcfost_para_filename, ndusttypes, use_SPH_limits_file, SPH_limits_file, SPH_limits, ierr, &
       keep_particles, fix_star, turn_on_Lacc, turn_on_dust_subl, use_ISM_heating, max_particles)

    use parameters
    use init_mcfost, only : set_default_variables, get_mcfost_utils_dir
    use read_params, only : read_para
    use dust_prop, only : build_grain_size_distribution, init_optical_indices, prop_grains
    use grid, only : define_physical_zones, order_zones
    use wavelengths, only : init_lambda, n_lambda
    use optical_depth, only : no_dark_zone
    use mem, only : alloc_dust_prop
    use SPH2mcfost, only : read_SPH_limits_file
    use messages, only : error
    use sha, only: sha_id
    use mcfost_env, only : mcfost_release

    character(len=*), intent(in) :: mcfost_para_filename, SPH_limits_file
    integer, intent(in) :: ndusttypes
    logical, intent(in) :: use_SPH_limits_file
    real(dp), dimension(6), intent(out) :: SPH_limits
    integer, intent(out) :: ierr
    real, intent(in), optional :: keep_particles
    logical, intent(in), optional :: fix_star, turn_on_Lacc, turn_on_dust_subl, use_ISM_heating
    integer, intent(in), optional :: max_particles ! maximum number of particles (phantom's maxp)
    integer :: lambda

    write(*,*)
    write(*,*) "------------------------------"
    write(*,*) "Initializing MCFOST library"
    write(*,*) "------------------------------"
    write(*,*)
    write(*,*) "You are running MCFOST "//trim(mcfost_release)
    write(*,*) "Git SHA = ", sha_id

    ! Global logical variables
    call set_default_variables()
    lmcfost_lib = .true.
    lsave_n_packet_per_cell = .true. ! xN_abs is allocated below and used for n_packets(:) in run_mcfost_phantom

    if (present(keep_particles)) then
       SPH_keep_particles = keep_particles
       write(*,*) "WARNING: updating SPH_keep_particles to" , SPH_keep_particles
    endif

    lfix_star = .false.
    if (present(fix_star)) then
       if (fix_star) then
          lfix_star = .true.
          write(*,*) "WARNING: using mcfost parameters for the stars"
       endif
    endif

    lturn_off_Lacc = .true.
    if (present(turn_on_Lacc)) then
       if (turn_on_Lacc) then
          lturn_off_Lacc = .false.
          write(*,*) "WARNING: turning on accretion luminosity"
       endif
    endif

    ! n_cells_alloc is not reset: the arrays stay allocated if the library is initialised again
    n_particles_max = 0
    if (present(max_particles)) n_particles_max = max_particles

    lISM_heating = .false.
    if (present(use_ISM_heating)) then
       if (use_ISM_heating) then
          lISM_heating = .true.
          write(*,*) "WARNING: ISM heating is turned on"
       endif
    endif
    ! Model limits
    if (use_SPH_limits_file) then
       call read_SPH_limits_file(SPH_limits_file, SPH_limits)
    else
       SPH_limits = 0.
    endif

    write(*,*) "WARNING: internal heating is turned off in mcfost"
    lno_internal_energy = .true.

    ! Looking for the mcfost utils directory
    call get_mcfost_utils_dir()

    ! parameter file
    call read_para(mcfost_para_filename)

    ! Setting option for the mcfost2phantom interface
    ltemp = .true. ; lsed = .false. ; lsed_complete = .false.
    lVoronoi = .true. ; l3D = .true.
    lsepar_pola = .false.
    lvariable_dust = (ndusttypes > 0)

    ! We do not use a file with limits yet
    llimits_file = .false.

    ! A few modes are not available via the interface
    if (lnRE) then
       call error("Non-equilibrium grains are not yet implemented in libmcfost",ierr=ierr)
       if (ierr /= 0) return
    endif

    if (n_zones > 1) then
       call error("mcfost2phantom only works with a 1zone parameter file",ierr=ierr)
       if (ierr /= 0) return
    endif

    ! Building the wavelength & basic dust properties grid
    call init_lambda()
    call init_optical_indices()

    ! Building the dust grain population
    call build_grain_size_distribution()

    ! Building the model volume and corresponding grid
    call order_zones()
    call define_physical_zones()


    ! Dust properties
    write(*,'(a30, $)') "Computing dust properties ..."
    call alloc_dust_prop()
    do lambda=1,n_lambda
       call prop_grains(lambda)
    enddo !n
    write(*,*) "Done"

    lonly_LTE = .false.
    lonly_nLTE = .false.
    if (lRE_LTE .and. .not.lRE_nLTE .and. .not. lnRE) lonly_LTE = .true.
    if (lRE_nLTE .and. .not.lRE_LTE .and. .not. lnRE) lonly_nLTE = .true.

    if (aniso_method==1) then
       lmethod_aniso1 = .true.
    else
       lmethod_aniso1 = .false.
    endif

    ierr = 0
    return

  end subroutine init_mcfost_phantom

  !*************************************************************************

  subroutine run_mcfost_phantom(np,nptmass,ntypes,ndusttypes,dustfluidtype, &
       npoftype,xyzh,vxyzu,iphase,grainsize,graindens,dustfrac,massoftype,&
       xyzmh_ptmass,vxyz_ptmass,hfact,umass,utime,udist,ndudt,dudt,compute_Frad,SPH_limits,&
       Tphantom, n_packets,mu_gas,ierr,write_T_files,ISM,T_gas,apr_level,use_apr,Frad)

    use parameters
    use constants, only : mu, c_light
    use read_phantom
    use stars, only : E_ISM
    use radiation_field, only : xN_abs, allocate_radiation_pressure, radiation_acceleration, n_Frad_bins
    use thermal_emission, only : L_packet_th
    use cylindrical_grid, only : volume
    use thermal_emission, only : select_wl_em, repartition_energie, init_reemission, &
         temp_finale, temp_finale_nlte, repartition_wl_em, set_min_temperature, E_abs_nRE
    use mem, only : alloc_dynamique
    use naleat, only : seed, stream, gtype
    use SPH2mcfost, only : SPH_to_Voronoi, compute_stellar_parameters
    use Voronoi_grid, only : Voronoi
    use dust_transfer, only : run_thermal_mc
    use utils, only : progress_bar
    use stars, only : star_energy_distribution, ism_energy_distribution
    use grid,only : setup_grid
    use scattering, only : setup_scattering
    use optical_depth, only : no_dark_zone, integ_tau, opacity
    use wavelengths, only : n_lambda, tab_lambda
    use Temperature, only : Tdust
    use mcfost_env
    !$ use omp_lib

#include "sprng_f.h"

    integer, intent(in) :: np, nptmass, ntypes,ndusttypes,dustfluidtype!,maxirad,ivorcl
    real(dp), dimension(4,np), intent(in) :: xyzh,vxyzu
    real(dp), dimension(np), intent(in) :: T_gas
!    real(dp), dimension(maxirad,np), intent(inout) :: radiation
    integer(kind=1), dimension(np), intent(in) :: iphase,apr_level
    real(dp), dimension(ndusttypes,np), intent(in) :: dustfrac
    real(dp), dimension(ndusttypes), intent(in) :: grainsize, graindens
    real(dp), dimension(ntypes), intent(in) :: massoftype
    real(dp), intent(in) :: hfact, umass, utime, udist!, T_to_u
    real(dp), dimension(:,:), intent(in) :: xyzmh_ptmass, vxyz_ptmass
    integer, dimension(ntypes), intent(in) :: npoftype
    integer, parameter :: n_files = 1 ! the library only works on 1 set of phantom particles
    integer(kind=1), dimension(np) :: ifiles

    real(kind=dp), dimension(:,:), allocatable :: nucleation, dust_moments

    logical, intent(in), optional :: write_T_files

    logical, intent(in) :: compute_Frad ! does mcfost need to compute the radiation pressure
    ! Radiation pressure acceleration on each dust type [code units: udist / utime^2], (x, y, z),
    ! needed if compute_Frad; 0 for the particles ignored by mcfost and where no packet went
    real(dp), dimension(:,:,:), intent(out), optional :: Frad ! 3, ndusttypes, np
    logical, intent(in) :: use_apr
    real(dp), dimension(6), intent(in) :: SPH_limits ! not used yet, llimits_file is set to false

    integer, intent(in) :: ndudt
    real(dp), dimension(ndudt), intent(in) :: dudt

    integer, intent(in) :: ISM ! ISM heating: 0 -> no ISM radiation field, 1 -> ProDiMo, 2 -> Bate & Keto

    real(sp), dimension(np), intent(out) :: Tphantom ! mcfost stores Tdust as real, not dp
    real(sp), dimension(np), intent(out) :: n_packets ! number of packets that crossed the cell
    real(dp), intent(out) :: mu_gas
    integer, intent(out) :: ierr

    real, parameter :: Tmin = 1.

    real(dp), dimension(:), allocatable :: x_SPH,y_SPH,z_SPH,h_SPH,rhogas, massgas, vx_SPH,vy_SPH,vz_SPH, SPH_grainsizes
    real(dp), dimension(:), allocatable :: Tgas_SPH
    integer, dimension(:), allocatable :: particle_id, is_ghost
    real(dp), dimension(:,:), allocatable :: rhodust, massdust
    real, dimension(:), allocatable :: extra_heating
    real(dp), dimension(n_files,ntypes) :: massoftype2

    real(kind=dp), dimension(4) :: Stokes
    real(kind=dp) :: nnfot2
    real(kind=dp) :: x,y,z, u,v,w, mass_per_H, acc_code
    real(kind=dp), dimension(:,:), allocatable :: a_cell
    real :: rand, time, cpu_time_begin, cpu_time_end
    integer :: n_SPH, icell, n_photons2, ibar, id, n_photons1_cumul, i_SPH, i, lambda_threshold
    integer :: itime, ieos, alloc_status, n_sinks_max
    logical :: lpacket_alive, lintersect, laffichage, flag_star, flag_scatt, flag_ISM, ldust_moments
    integer :: lambda

    integer, dimension(:), allocatable :: mask ! not allocated as we do not mask particle in live RT hydro

    ldust_moments = .false. ! for now

    lradiation_pressure = compute_Frad
    if (lradiation_pressure) then
       if (.not.present(Frad)) call error("run_mcfost_phantom: compute_Frad needs the Frad argument")
       if (ndusttypes < 1) call error("run_mcfost_phantom: compute_Frad needs dust types")
       if ((size(Frad,1) /= 3) .or. (size(Frad,2) < ndusttypes) .or. (size(Frad,3) < np)) &
            call error("run_mcfost_phantom: Frad must be (3, ndusttypes, np)")
    endif

    ! We use the phantom_2_mcfost interface with 1 file
    ifiles(:) = 1 ; massoftype2(1,:) = massoftype(:)

    write(*,*)
    write(*,*) "------------------------------"
    write(*,*) "Running MCFOST via the library"
    write(*,*) "------------------------------"
    write(*,*)

    ! start of execution
    call system_clock(time_begin,count_rate=time_tick,count_max=time_max)
    call cpu_time(cpu_time_begin)

    ierr = 0
    mu_gas = mu ! Molecular weight

    call phantom_2_mcfost(np,nptmass,ntypes,ndusttypes,ldust_moments,n_files,dustfluidtype,xyzh,&
         vxyzu,T_gas,iphase,grainsize,dustfrac,nucleation,massoftype2(1,1:ntypes),&
         xyzmh_ptmass,vxyz_ptmass,hfact,umass,utime,udist,graindens,ndudt,dudt,ifiles,&
         n_SPH,x_SPH,y_SPH,z_SPH,h_SPH,vx_SPH,vy_SPH,vz_SPH,Tgas_SPH,particle_id,&
         SPH_grainsizes,massgas,massdust,rhogas,rhodust,dust_moments,extra_heating,ieos,apr_level)

    if (.not.(lfix_star .or. lstar_from_phantom)) call compute_stellar_parameters()

    ! Performing the Voronoi tesselation & defining density arrays
    call SPH_to_Voronoi(n_SPH, ndusttypes, particle_id, x_SPH,y_SPH,z_SPH,h_SPH,vx_SPH,vy_SPH,vz_SPH,Tgas_SPH, &
         massgas,massdust,rhogas,rhodust,SPH_grainsizes, SPH_limits, .false., is_ghost, &
         ldust_moments, dust_moments, mass_per_H, mask=mask)

    call setup_grid()
    call setup_scattering()

    ! Arrays sized by the number of cells and of stars: allocated once, for the maximum
    ! numbers of particles and of sinks
    n_sinks_max = max(size(xyzmh_ptmass,2), n_stars)
    if (n_cells_alloc == 0) then
       if (n_particles_max > 0) then
          n_cells_alloc = n_particles_max + n_sinks_max
       else if (use_apr) then
          ! factor 8: value used in phantom (config.F90) for the maximum number of particles with APR
          n_cells_alloc = 8 * n_SPH + n_sinks_max
          write(*,*) "WARNING: max_particles not given to init_mcfost_phantom,"
          write(*,*) "allocating for", n_cells_alloc, "cells (8 x number of particles of this call, APR)"
       else
          n_cells_alloc = n_cells + n_sinks_max
          write(*,*) "WARNING: max_particles not given to init_mcfost_phantom,"
          write(*,*) "allocating for", n_cells_alloc, "cells (number of particles of this call)"
       endif
       n_stars_alloc = n_sinks_max
       call alloc_dynamique(n_cells_max = n_cells_alloc, n_stars_max = n_stars_alloc)
       alloc_status = 0
       allocate(xN_abs(n_cells_alloc,1,nb_proc),  stat=alloc_status)
       if (alloc_status /= 0) call error("Allocation error xN_abs")
    endif
    if (n_cells > n_cells_alloc) then
       write(*,*) "Number of cells =", n_cells, ", allocated for", n_cells_alloc
       call error("mcfost2phantom: more particles than allocated by mcfost", &
            msg2="give the maximum number of particles to init_mcfost_phantom (max_particles)")
    endif
    if (n_stars > n_stars_alloc) then
       write(*,*) "Number of stars =", n_stars, ", allocated for", n_stars_alloc
       call error("mcfost2phantom: more sinks than allocated by mcfost", &
            msg2="pass the full xyzmh_ptmass array (maxptmass columns) to run_mcfost_phantom")
    endif
    if (lradiation_pressure) call allocate_radiation_pressure(n_cells_alloc)
    xN_abs = 0.0 ! number of packets per cell for this call
    call no_dark_zone()
    lapprox_diffusion=.false.

    ! init random number generator
    stream = 0.0
    do i=1, nb_proc
       stream(i) = init_sprng(gtype, i-1,nb_proc,seed,SPRNG_DEFAULT)
    enddo


    ! ToDo : needs to be made parallel
    do lambda=1,n_lambda
       call opacity(lambda)
    enddo !n

    call star_energy_distribution()
    call ism_energy_distribution(ISM)

    ! ToDo : needs to be made parallel
    call init_reemission(lextra_heating,extra_heating)

    !$omp parallel default(none) private(lambda) shared(n_lambda)
    !$omp do schedule(static,1)
    do lambda=1, n_lambda
       call repartition_energie(lambda)
    enddo
    !$omp end do
    !$omp end parallel

    call repartition_wl_em()

    letape_th  = .true.
    laffichage = .true.
    n_photons2 = n_photons_eq_th

    test_tau : do lambda=1,n_lambda
       if (tab_lambda(lambda) > wl_seuil) then
          lambda_threshold=lambda
          exit test_tau
       endif
    enddo test_tau
    write(*,*) "lambda =", real(tab_lambda(lambda_threshold))
    call integ_tau(lambda_threshold)

    call run_thermal_mc()

    call set_min_Temperature(Tmin)

    if (present(write_T_files)) then
       if (write_T_files) call write_mcfost2phantom_temperature()
    endif
    ! SPH particles ignored by mcfost
    Tphantom = -1.
    n_packets = 0.

    ! Remapping to phantom indices
    !radiation(ivorcl,:) = -1.
    do icell=1, n_cells
       i_SPH = Voronoi(icell)%original_id ! this is the particle id number in phantom
       if (i_SPH > 0) then
          Tphantom(i_SPH)  = Tdust(icell)
          n_packets(i_SPH) = sum(xN_abs(icell,1,:))
          !radiation(ivorcl,i_SPH) = icell
       endif
    enddo
    call set_ghost_particle_temperature(np, n_SPH, particle_id, is_ghost, Tphantom, n_packets)

    if (lradiation_pressure) then
       ! SI -> code units: udist [cm], utime [s]
       acc_code = 1.0_dp / (udist * 1.0e-2_dp / utime**2)
       allocate(a_cell(3,n_Frad_bins))
       Frad = 0.0_dp
       do icell=1, n_cells
          i_SPH = Voronoi(icell)%original_id
          if (i_SPH > 0) then
             call radiation_acceleration(icell, L_packet_th / (volume(icell) * c_light), a_cell)
             Frad(:,1:ndusttypes,i_SPH) = a_cell(:,1:ndusttypes) * acc_code
          endif
       enddo
       deallocate(a_cell)
       ! ghosts (particles on top of another one): acceleration of the main particle
       do i=1, n_SPH
          if (is_ghost(i) > 0) Frad(:,1:ndusttypes,particle_id(i)) = Frad(:,1:ndusttypes,is_ghost(i))
       enddo
    endif

    ! Resetting memory state for next call
    do i=1, nb_proc
       if (free_sprng(stream(i)) < 0) call error("cannot free the random number stream")
    enddo
    call reset_mcfost_phantom()

    ! Verifications et codes d'erreur
    if (maxval(Tphantom) < 0.) then
       write(*,*) "***********************************************"
       write(*,*) "ERROR : PB setting T_DUST", n_cells
       write(*,*)  minval(Tphantom), maxval(Tphantom)
       write(*,*) "***********************************************"

       ierr = 1
       return
    endif

    ! Temps d'execution
    call system_clock(time_end)
    if (time_end < time_begin) then
       time = (time_end + (1.0 * time_max)- time_begin)/real(time_tick)
    else
       time = (time_end - time_begin)/real(time_tick)
    endif
    if (time > 60) then
       itime = real(time)
       write (*,'(" Processing complete in ", I0, "h", I3, "m", I3, "s")')  itime/3600, mod(itime/60,60), mod(itime,60)
    else
       itime = int(time)
       write (*,'(" Processing complete in ", F5.2, "s")')  time
    endif
    call cpu_time(cpu_time_end)
    time = cpu_time_end - cpu_time_begin
    if (time > 60) then
       itime = int(time)
       write (*,'(" CPU time used          ", I0, "h", I3, "m", I3, "s")')  itime/3600, mod(itime/60,60), mod(itime,60)
    else
       write (*,'(" CPU time used          ", F5.2, "s")')  time
    endif
    write(*,*)
    write(*,*) "------------------------------"
    write(*,*) "End of MCFOST run"
    write(*,*) "------------------------------"
    write(*,*)

    return

  end subroutine run_mcfost_phantom

!*************************************************************************

  subroutine reset_mcfost_phantom()

    use Voronoi_grid,     only:deallocate_Voronoi
    use mem,              only:deallocate_densities
    use radiation_field,  only:reset_radiation_field
    use thermal_emission, only:reset_temperature

    ! Freeing memory : todo : can we avoid to do that to speed things up
    call deallocate_Voronoi()
    call deallocate_densities()

    ! Reset energy and temperature arrays
    call reset_radiation_field()
    call reset_temperature()

    return

  end subroutine reset_mcfost_phantom

!*************************************************************************

  subroutine write_mcfost2phantom_temperature()

    use mcfost_env, only : data_dir
    use utils, only : system_call, shell_quote
    use output, only : ecriture_temperature, write_disk_struct
    use messages, only : error

    integer, save :: n_call = -1 ! to match phantom's dump numbers
    character(len=1) :: s
    integer :: syst_status

    n_call = n_call + 1
    if (n_call > 9) call error("STOPPING to write T files at dump #9")

    syst_status = 0

    write(s,'(i1)') n_call ; data_dir = "mcfost_"//s
    write(*,*)
    write(*,*) "**************************************************"
    write(*,*) "Saving Temperature structure in "//trim(data_dir)
    write(*,*) "**************************************************"
    write(*,*)

    call system_call("rm -rf "//shell_quote(data_dir)//" ; mkdir -p "//shell_quote(data_dir), syst_status)
    call ecriture_temperature(1)

    call system_call("rm -rf data_disk ; mkdir -p data_disk", syst_status)
    call write_disk_struct(.false., .false.,.false.)
    call system_call("mv data_disk/grid.fits.gz "//shell_quote(data_dir), syst_status)

    return

  end subroutine write_mcfost2phantom_temperature

  !*************************************************************************

  subroutine diffusion_opacity(temp,icell,kappa_diffusion)
    ! Compute current Planck reciprocal mean opacity for all cells
    ! (note : diffusion coefficient needs to be defined with Rosseland opacity in B&W mode)
    ! Diffusion coefficient is D = 1/(rho * opacity)
    ! This opacity/diffusion coefficient includes scattering
    ! See Min et al 2009 and Robitaille et al 2010
    use parameters
    use constants
    use wavelengths, only : n_lambda, tab_lambda, tab_delta_lambda
    use Temperature, only : Tdust
    use dust_prop, only : kappa
    use cylindrical_grid, only : volume
    use density, only : gas_mass, gas_density

    real(dp), intent(in)  :: temp
    integer,  intent(in)  :: icell
    real(dp), intent(out) :: kappa_diffusion ! cm2/g (ie per gram of gas)

    integer :: lambda
    real(dp) :: total_sum, somme2, cst, cst_wl, B, dB_dT, coeff_exp, wl, delta_wl

    if (temp > 1) then
       total_sum  = 0.0_dp
       somme2 = 0.0_dp
       cst    = thermal_const/temp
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
          total_sum  = total_sum  + B/kappa(icell,lambda)*delta_wl
          somme2 = somme2 + B*delta_wl
       enddo
       kappa_diffusion = somme2/total_sum &
          *cm_to_AU/(gas_density(icell)*mu_mH*(cm_to_m)**3) ! cm^2/g
       ! check : somme2/total_sum * cm_to_AU /(gas_mass(icell)/(volume(icell)*AU_to_cm**3))
    else
       kappa_diffusion = 0.
    endif
  end subroutine diffusion_opacity

  !*************************************************************************

  subroutine set_ghost_particle_temperature(np, n_SPH, particle_id, is_ghost, T_phantom, n_packets)
    ! mcfost will detect particles on top of each other and flag them of ghost
    ! Here we set the ghost tenperature == to the main particle temperature.
    ! is_ghost and particle_id are indexed by the mcfost particle index (1:n_SPH),
    ! is_ghost holds the phantom index of the main particle, T_phantom is indexed by the
    ! phantom index

    use mcfost_env, only : sp

    integer, intent(in) :: np, n_SPH
    integer, dimension(n_SPH), intent(in) :: particle_id, is_ghost
    real(sp), dimension(np), intent(inout) :: T_phantom, n_packets

    integer :: i

    do i=1, n_SPH
       if (is_ghost(i) > 0) then
          T_phantom(particle_id(i)) = T_phantom(is_ghost(i))
          n_packets(particle_id(i)) = n_packets(is_ghost(i))
       endif
    end do

    return

  end subroutine set_ghost_particle_temperature

end module mcfost2phantom
