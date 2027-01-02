module dust_transfer

  use parameters
  use photon_packets, only : photon_packet
  use grains
  use naleat, only : seed, stream, gtype
  use dust_prop
  use temperature
  use thermal_emission
  use constants
  use scattering
  use grid
  use cylindrical_grid, only : cell_map_i, cell_map_j
  use optical_depth
  use density
  use PAH
  use thermal_emission
  use disk_physics
  use output
  use input
  use benchmarks
  use diffusion
  use stars
  use mem
  use utils
  use timing
  use ProDiMo
  use init_mcfost
  use SPH2mcfost
  use ML_ProDiMo
  use read_1d_models, only : setup_model1d_to_mcfost !to check
  use mhd2mcfost, only : setup_mhd_to_mcfost !to check
  use read_fargo3d, only : read_fargo3d_files
  use read_athena, only : read_athena_model
  use read_idefix, only : read_idefix_model
  use read_pluto, only : read_pluto_files
  use read_spherical_grid, only : read_spherical_model
  !$ use omp_lib

  implicit none

  ! Adaptive sub-pixel sampling of the ray-traced images (intensite_pixel_dust, refine_subpixel)
  real(kind=dp), parameter :: subpixel_precision = 1.e-2_dp ! relative to the pixel intensity (images and line maps)
  ! Tolerance of the intensities that are not tested: finite, since it is doubled at each level
  ! (huge() would overflow, undefined with -ffinite-math-only, trapped with -fpe0)
  real(kind=dp), parameter, private :: tol_ignore = 1.e200_dp
  real(kind=dp), parameter, private :: f_geo = 0.05_dp ! maximum sub-pixel size / projected distance to the grid centre
  real(kind=dp), parameter, private :: c_rim = 3.0_dp  ! geometric criterion for d_proj < c_rim * inner radius
  integer, parameter, private :: levels_geo_max = 12   ! sub-pixels down to pixel / 4096
  integer, parameter, private :: levels_split = 3      ! heavy pixels split into 4**3 parallel work items

  ! Adaptive sub-pixels, common to the dust and line images (see quadtree_pixel)
  abstract interface
     subroutine ray_function(id,ictx,pos,u0,v0,w0,I)
       import :: dp
       integer, intent(in) :: id, ictx
       real(kind=dp), dimension(3), intent(in) :: pos
       real(kind=dp), intent(in) :: u0,v0,w0
       real(kind=dp), dimension(:), intent(out) :: I
     end subroutine ray_function

     subroutine tolerance_function(ictx,I_mean,tol)
       import :: dp
       integer, intent(in) :: ictx
       real(kind=dp), dimension(:), intent(in) :: I_mean
       real(kind=dp), dimension(:), intent(out) :: tol
     end subroutine tolerance_function
  end interface

  contains

subroutine init_dust_transfer()
! Added the case where Mueller matrices are given as inputs
! 20/04/2023

  use utils
  implicit none

#include "sprng_f.h"

  integer :: lambda_threshold
  integer :: lambda, lambda0, p_lambda
  integer :: i, p_icell
  logical :: laffichage, lcompute_dust_prop
  real, allocatable, dimension(:) :: extra_heating

  ! Packet energy mise a 1
  E_paquet = 1.0_dp

  ! Building the wavelength & basic dust properties grid
  call init_lambda()

  if (lbenchmark_Pascucci) call init_Pascucci_benchmark()
  call init_optical_indices()

  ! Building the model volume and corresponding grid
  call order_zones()
  call define_physical_zones()

  ! Building the dust grain population
  call build_grain_size_distribution()

  laffichage=.true.

  if (lVoronoi) then
     if (lmhd_voronoi) then
        call setup_mhd_to_mcfost() !uses sph_to_voronoi
     else
        call setup_SPH2mcfost(extra_heating)
     endif
     call setup_grid()
  else ! Setting up a regular grid
     call setup_grid()
     call define_grid() ! included in setup_phantom2mcfost
     call stars_cell_indices()

     call allocate_densities()
     if (ldensity_file) then
        call read_density_file()
     else if (lread_Seb_Charnoz) then
        call densite_Seb_Charnoz()
     else if (lread_Seb_Charnoz2) then
        call densite_Seb_Charnoz2()
     else if (lfargo3d) then
        call read_fargo3d_files()
     else if (lathena) then
        call read_athena_model()
     else if (lsphere_model) then
        !on a structured spherical grid
        call read_spherical_model(density_files(1))
     else if (lmodel_1d) then !1d spherically symmetric "stellar atmosphere" models
        call setup_model1d_to_mcfost()
     else if (lidefix) then
        call read_idefix_model()
     else if (lpluto) then
        call read_pluto_files()
     else
        if (lsigma_file) call read_sigma_file()
        call define_density()
     endif

     if (lwall) call define_density_wall3D()
  endif

  call setup_scattering()
  ! Dynamic allocation of all other tables
  call alloc_dust_prop()

  ! Enable per-cell photon-packet counting (xN_abs, in radiation_field) so the
  ! hydrostatic equilibrium convergence test can estimate the Monte Carlo noise
  ! level on Tdust from photon-counting statistics (Min et al. 2009, A&A 497, 155).
  ! packet counts per cell : noise estimate for the hydrostatic and sublimation convergence tests
  if (lhydrostatic .or. ldust_sublimation) lsave_n_packet_per_cell = .true.

  call alloc_dynamique()

  stream = 0.0
  do i=1, nb_proc
     stream(i) = init_sprng(gtype, i-1,nb_proc,seed,SPRNG_DEFAULT)
  enddo

  ! Post-processing (image, SED or molecular lines without temperature calculation):
  ! same grid and density as at the end of the temperature run
  if (lmono .or. (.not.lTemp)) call restore_temperature_run_structure()

  if (lProDiMo) call setup_ProDiMo()
  if (lML) call init_ML()

  if ((ldisk_struct).and.(.not. ldust_sublimation)) then
     ! We write it later if there is sublimation
     if (lastrochem) then
        call write_disk_struct(.true.,.true.,.false.)
     else
        if (n_cells <= 1000000) then
           call write_disk_struct(.true.,lwrite_column_density,lwrite_velocity)
        else ! We do not write the density as the file is big
           call write_disk_struct(.false.,lwrite_column_density,lwrite_velocity)
        endif
     endif
  endif

  if (lmono) then ! monochromatic code: image or SED
     lambda=1
     letape_th = .false.

     if (aniso_method==1) then
        lmethod_aniso1=.true.
     else
        lmethod_aniso1=.false.
        if (laggregate) call error("you must use scattering method 1 when grains are aggregates")
     endif
     call star_energy_distribution()

     if (llimb_darkening) call read_limb_darkening_file(1)

     call timer_start(t_dust_prop)
     call prop_grains(1)
     call timer_stop(t_dust_prop)
     if (lscatt_ray_tracing) then
        call alloc_ray_tracing()
        call init_directions_ray_tracing()
     endif
     call timer_start(t_opacity)
     call opacity(1)
     call timer_stop(t_opacity)
     call integ_tau(1)

     if (loptical_depth_to_cell) call write_optical_depth_to_cell(1)

     write(*,*) ""
     write(*,*) "Dust properties in cell #", icell_not_empty
     p_icell = icell_not_empty
     if (aniso_method==2) write(*,*) "g             ", tab_g_pos(p_icell,1)
     write(*,*) "albedo        ", tab_albedo_pos(p_icell,1)
     if (lsepar_pola.and.(scattering_method == 2)) write(*,*) "polarisability", maxval(-tab_s12_o_s11_pos(:,p_icell,1))
     if (lopacite_only) call exit(0)

     if (l_em_disk_image) then ! the disk is emitting
        if (.not.(ldust_prop.and.lstop_after_init)) then ! we do not need the temperature if we only compute the dust prop
           call lect_Temperature()
        endif
     else ! Only the star is emitting
        Tdust=0.0
     endif !l_em_disk_image

  else ! not lmono

     if (aniso_method==1) then
        lmethod_aniso1 = .true.
     else
        lmethod_aniso1 = .false.
     endif

     ! Number of steps to determine for the thermal calculation
     if (lTemp) then
        letape_th=.true.
     else
        letape_th=.false.
        if (.not.(ldust_prop.and.lstop_after_init)) then ! we do not need the temperature if we only compute the dust prop
           call lect_Temperature()
        endif
     endif
     if (lsed) then
        if (lsed_complete) then
           n_lambda2 = n_lambda
        endif
     endif

     if (lTemp.or.lsed_complete) then
        call star_energy_distribution()
        if (lISM_heating) then
           call ism_energy_distribution(ISR_model)
        else
           E_ISM = 0.0 ;
        endif

        if (lscatt_ray_tracing.and.lsed_complete) then
           call alloc_ray_tracing()
           call init_directions_ray_tracing()
        endif

        ! Try to restore dust calculation from previous run
        call read_saved_dust_prop(letape_th, lcompute_dust_prop)
        if (lcompute_dust_prop) then
           write(*,'(a30, $)') "Computing dust properties ..."
        else
           write(*,'(a46, $)') "Reading dust properties from previous run ..."
        endif

        do lambda=1,n_lambda
           if (lcompute_dust_prop) then
              call timer_start(t_dust_prop)
              call prop_grains(lambda)
              call timer_stop(t_dust_prop)
           endif
           call timer_start(t_opacity)
           call opacity(lambda)!_eqdiff!_data  ! ~ takes 2 seconds  PB : takes a long time in RT as using method 2 for scattering
           call timer_stop(t_opacity)
        enddo !n
        if (lcompute_dust_prop) call save_dust_prop(letape_th)
        write(*,*) "Done"

        if (ldust_sublimation)  then
           ! without temperature calculation, the structure of the temperature run
           ! has already been restored (restore_temperature_run_structure)
           if (lTemp) then
              call compute_othin_sublimation_radius()
              if (.not.lVoronoi) then
                 call define_grid()
                 call define_dust_density()
              endif
           endif

           if (ldisk_struct) call write_disk_struct(.false.,lwrite_column_density,lwrite_velocity)

           if (lTemp) then
              do lambda=1,n_lambda
                 ! recalculation for opacity 2 :peut etre eviter mais implique + meme : garder tab_s11 en mem
                 call timer_start(t_dust_prop)
                 call prop_grains(lambda)
                 call timer_stop(t_dust_prop)
                 call timer_start(t_opacity)
                 call opacity(lambda)
                 call timer_stop(t_opacity)
              enddo
           endif
        endif ! ldust_sublimation

        test_tau : do lambda=1,n_lambda
           if (tab_lambda(lambda) > wl_seuil) then
              lambda_threshold=lambda
              exit test_tau
           endif
        enddo test_tau
        write(*,*) "lambda =", tab_lambda(lambda_threshold)
        call integ_tau(lambda_threshold)
        if (loptical_depth_to_cell) call write_optical_depth_to_cell(lambda_threshold)

        if (lspherical.or.l3D) then
           write(*,*) "No dark zone"
           call no_dark_zone()
           lapprox_diffusion=.false.
        else
           if (lapprox_diffusion) then
              if (lcylindrical) then
                 p_lambda = merge(lambda_threshold, 1, l_p_lambda_is_lambda)
                 call define_dark_zone(lambda_threshold,p_lambda,tau_dark_zone_eq_th,.true.) ! BUG avec 1 cell
              else
                 write(*,*) "No dark zone"
                 call no_dark_zone()
              endif
           else
              write(*,*) "No dark zone"
              call no_dark_zone()
           endif
        endif

        if (lscatt_ray_tracing) then
           if (lspherical.or.l3D) then
              call no_dark_zone()
           endif
        endif

        if (lonly_diff_approx) then
           call lect_temperature()
           call compute_diffusion_approx()
           call diffusion_approx_nLTE_nRE()
           call timer_start(t_output)
           call ecriture_temperature(2)
           call timer_stop(t_output)
           return
        endif

        if (lTemp) call init_reemission(lextra_heating,extra_heating)

        !$omp parallel default(none) private(lambda) shared(n_lambda)
        !$omp do schedule(static,1)
        do lambda=1, n_lambda
           call repartition_energie(lambda)
        enddo
        !$omp end do
        !$omp end parallel

        call repartition_wl_em()
     endif ! lTemp.or.lsed_complete

     if (lTemp.and.lnRE) call init_emissivite_nRE()
  endif ! lmono

  if (laverage_grain_size) call taille_moyenne_grains()

end subroutine init_dust_transfer

!***********************************************************

subroutine restore_temperature_run_structure()
  ! Post-processing runs (image, SED or molecular lines without temperature
  ! calculation) : grid and density at the end of the temperature run, in the
  ! order in which they were set by that run
  !  1. inner zone extended to the saved sublimation radius (new grid)
  !  2. converged hydrostatic density
  !  3. saved sublimation mask

  integer :: latest_iter

  if (ldust_sublimation) then
     call read_sublimation_radius()
     if (.not.lVoronoi) then
        call define_grid()
        call define_dust_density()
     endif
  endif

  if (lhydrostatic .and. (.not.lVoronoi)) then
     latest_iter = find_latest_hydro_iteration()
     if (latest_iter > 0) then
        write(*,*) ""
        write(*,*) "Restoring hydrostatic density from iteration", latest_iter, "for image/SED/mol"
        call read_gas_density_hydro_iter(latest_iter)
        call redistribute_dust_hydrostatic()
        write(*,*) ""
     else
        call warning("lhydrostatic is set but no saved iteration found in data_th/")
        call warning("Using parametric density for image/SED/mol calculation")
     endif
  endif

  if (ldust_sublimation) then
     call init_sublimation()
     call read_sublimation_mask()
     call apply_sublimation()
     call free_sublimation()
  endif

end subroutine restore_temperature_run_structure


!***********************************************************

subroutine recompute_opacities(ltemperature_step)
  ! Recompute the opacity tables across all wavelengths.
  ! Called when the dust density changes during physics iterations (hydrostatic
  ! equilibrium, species removal). The grain properties (prop_grains: Mie/DHS)
  ! only depend on the grain sizes, optical indices and wavelengths, so they are
  ! not recomputed.
  ! C. Pinte
  ! 07/2026

  implicit none

  ! .true. : opacities for the next temperature calculation (physics loop). opacity
  ! only rebuilds the split between equilibrium and non-equilibrium absorption
  ! (kappa_abs_RE, proba_abs_RE, LTE/nLTE fractions) during the temperature step.
  logical, intent(in), optional :: ltemperature_step

  integer :: lambda
  logical :: letape_th_save

  letape_th_save = letape_th
  if (present(ltemperature_step)) letape_th = ltemperature_step

  write(*,'(a30, $)') "Computing opacities ..."
  do lambda = 1, n_lambda
     call timer_start(t_opacity)
     call opacity(lambda)
     call timer_stop(t_opacity)
  enddo
  write(*,*) "Done"

  letape_th = letape_th_save

  return

end subroutine recompute_opacities

!***********************************************************

subroutine update_dark_zone()
  ! Redefines the dark zone after a change of the dust density (physics iterations: hydrostatic
  ! equilibrium, sublimation), with the same criterion as in init_dust_transfer
  ! C. Pinte
  ! 12/2026

  implicit none

  integer :: lambda, lambda_threshold, p_lambda

  if (.not.(lapprox_diffusion .and. lcylindrical) .or. lspherical .or. l3D) return

  lambda_threshold = n_lambda
  do lambda=1,n_lambda
     if (tab_lambda(lambda) > wl_seuil) then
        lambda_threshold = lambda
        exit
     endif
  enddo
  p_lambda = merge(lambda_threshold, 1, l_p_lambda_is_lambda)
  ! .false.: no error if the first radial cell becomes optically thick during the iterations (e.g. dust
  ! re-condensing at the inner edge); the cells next to the inner edge of each region stay out of the
  ! dark zone, and the diffusion domain starts at the third radial cell
  call define_dark_zone(lambda_threshold,p_lambda,tau_dark_zone_eq_th,.false.)
  write(*,'(" Dark zone updated: ", i0, " cells, radial cells ", i0, " to ", i0)') count(l_dark_zone), &
       ri_in_dark_zone(1), ri_out_dark_zone(1)

  return

end subroutine update_dark_zone

!***********************************************************

subroutine update_thermal_emission_tables(n_photons_eq_th_ini)
  ! Rebuild the tables used to convert absorbed energy into temperature and to
  ! sample re-emission wavelengths (init_reemission), and the emission
  ! repartition between star and disk (repartition_energie, repartition_wl_em),
  ! after the dust density or opacities changed (hydrostatic iterations and
  ! restart). They depend on kappa_abs_LTE per cell when the dust varies from
  ! cell to cell.
  ! Tdust is set to 0 while the tables are built, as at initialisation, so that
  ! the disk does not emit at the start of the next temperature calculation.
  ! The state of non-LTE and non-equilibrium grains, and the packet budget and
  ! emissivities modified by emission_nRE, are restored as at initialisation.

  implicit none

  integer, intent(in) :: n_photons_eq_th_ini

  real, dimension(:), allocatable :: Tdust_save
  integer :: lambda

  call reset_thermal_state()
  n_photons_eq_th = n_photons_eq_th_ini
  E_paquet = 1.0_dp

  ! extra heating (dudt) is only set for SPH models, which are not supported
  ! with hydrostatic equilibrium
  if (lextra_heating) call error("update_thermal_emission_tables: extra heating is not supported")

  Tdust_save = Tdust
  Tdust = 0.0

  call init_reemission(lextra_heating)

  !$omp parallel default(none) private(lambda) shared(n_lambda)
  !$omp do schedule(static,1)
  do lambda=1, n_lambda
     call repartition_energie(lambda)
  enddo
  !$omp end do
  !$omp end parallel

  call repartition_wl_em()

  if (lnRE) call init_emissivite_nRE()

  Tdust = Tdust_save
  deallocate(Tdust_save)

  return

end subroutine update_thermal_emission_tables

!***********************************************************

subroutine dust_transfer_sub()
  ! Main entry point for radiative transfer calculation
  ! C. Pinte

  use radiation_field, only : xN_abs
  implicit none

  integer :: iter, n_iter_max, icell, start_iter, latest_iter, n_tested, icell_max, max_i, max_j
  logical :: lconverged, lphysics_iter, lupdate_hydro, lDA
  integer :: n_new_sublimated, n_recondensed, n_frozen, n_photons_eq_th_ini
  real :: max_dT_o_T, mean_dT_o_T, mean_precision, rel_diff
  real :: n_packets_cur, n_packets_prev, sigma_dT_o_T, effective_precision
  real(kind=dp) :: density_residual
  real, allocatable, dimension(:) :: Tdust_hydro_prev, N_packets_hydro_prev
  real, parameter :: hydrostatic_precision = 5.e-2 ! relative Tdust tolerance, same as the nRE convergence check (Temp_nRE)
  ! Monte Carlo photon-noise floor on the per-cell test (Min et al. 2009, A&A 497, 155): for a
  ! grey/LTE radiative-equilibrium temperature, T ~ E^(1/4), so the relative statistical noise on
  ! Tdust from Poisson photon-counting statistics is ~ (1/4) x the relative noise on the absorbed
  ! energy, itself ~ 1/sqrt(N_packets). A cell's effective tolerance is relaxed to hydrostatic_n_sigma
  ! times this estimate when that exceeds hydrostatic_precision, capped at hydrostatic_precision_max,
  ! and only once both iterations being compared have at least min_packets_for_noise_estimate packets
  ! (xN_abs, populated when lsave_n_packet_per_cell is set); otherwise hydrostatic_precision applies as before.
  real, parameter :: hydrostatic_n_sigma = 3.0
  real, parameter :: hydrostatic_precision_max = 0.3
  real, parameter :: min_packets_for_noise_estimate = 10.0

  call timer_start(t_init)
  call init_dust_transfer()
  call timer_stop(t_init)
  if (lonly_diff_approx) return

  ! ── Thermal structure & Physics Iteration Loop ──
  if (letape_th) then
     n_iter_max = 1
     start_iter = 1

     ! Physics modules iterated with the temperature calculation
     lphysics_iter = lhydrostatic .or. ldust_sublimation
     ! packet budget of the temperature calculation (modified by emission_nRE)
     n_photons_eq_th_ini = n_photons_eq_th
     if (ldust_sublimation) then
        n_iter_max = n_iter_physics
        call init_sublimation()
     endif

     if (lhydrostatic) then
        n_iter_max = n_iter_physics ! Default 100 or set via -n_iter_physics command line option
        allocate(Tdust_hydro_prev(n_cells), N_packets_hydro_prev(n_cells))
        N_packets_hydro_prev = 0.0 ! no noise estimate available yet: falls back to hydrostatic_precision

        ! ── Restart detection: look for saved iterations ──
        latest_iter = find_latest_hydro_iteration()
        if (latest_iter > 0) then
           write(*,*) ""
           write(*,*) "Found previous hydrostatic state at iteration", latest_iter
           call read_gas_density_hydro_iter(latest_iter)
           call redistribute_dust_hydrostatic()
           call recompute_opacities(ltemperature_step=.true.)
           call update_thermal_emission_tables(n_photons_eq_th_ini)
           ! Restore T for convergence check in the next iteration
           call read_Tdust_hydro_iter(latest_iter)
           Tdust_hydro_prev(:) = Tdust(:)
           ! Packet counts from the restored iteration were not saved to disk, so
           ! N_packets_hydro_prev stays at 0 and the noise floor falls back to
           ! hydrostatic_precision for the first comparison after a restart.
           start_iter = latest_iter + 1
           if (start_iter <= n_iter_max) then
              write(*,*) "Continuing from iteration", start_iter
           else
              write(*,*) "Maximum iterations (", n_iter_max, ") already reached in previous run."
              write(*,*) "Computing temperature and SED on the saved structure (no density update)."
              ! The loop must still run once : the outputs written after it (temperature,
              ! SED, nLTE/nRE temperatures) need a thermal MC run on the restored structure.
              ! With iter == n_iter_max, the density is not updated.
              n_iter_max = start_iter
           endif
           write(*,*) ""
        endif
     endif

     physics_loop : do iter = start_iter, n_iter_max
        if (lphysics_iter) then
           call run_thermal_mc(lwrite_output=.false.)
           ! diffusion approximation in the dark zone at each iteration: the hydrostatic and
           ! sublimation updates use the temperature of the whole disc
           if (lapprox_diffusion .and. l_is_dark_zone) then
              call compute_diffusion_approx()
              call diffusion_approx_nLTE_nRE()
           endif
        else
           call run_thermal_mc()
        endif

        lconverged = .true.
        lupdate_hydro = .false.
        n_new_sublimated = 0 ; n_recondensed = 0 ; n_frozen = 0

        ! Physics iteration hook: Hydrostatic equilibrium
        if (lhydrostatic) then
           if (iter == 1 .and. start_iter == 1) then
              lconverged = .false. ! always perform at least one hydrostatic update on fresh run
              density_residual = 0.0_dp
              max_dT_o_T = 0.0
              mean_dT_o_T = 0.0
              mean_precision = 0.0
              max_i = 0
              max_j = 0
           else
              ! Converged once Tdust has stopped moving between successive
              ! MC realisations of the (now self-consistent) density structure.
              ! Cells never illuminated stay at the reset_temperature() value
              ! of 1 K and are excluded from the test.
              lconverged = .true.
              max_dT_o_T = 0.0
              mean_dT_o_T = 0.0
              mean_precision = 0.0
              n_tested = 0
              icell_max = 1
              do icell=1, n_cells
                 if (Tdust_hydro_prev(icell) > 1.0) then
                    rel_diff = abs(Tdust(icell)-Tdust_hydro_prev(icell)) / Tdust_hydro_prev(icell)

                    ! Estimate the Monte Carlo photon-noise floor for this cell and relax the
                    ! tolerance up to it when it exceeds hydrostatic_precision (see declarations above).
                    n_packets_cur  = sum(xN_abs(icell,1,:))
                    n_packets_prev = N_packets_hydro_prev(icell)
                    if (n_packets_cur >= min_packets_for_noise_estimate .and. &
                         n_packets_prev >= min_packets_for_noise_estimate) then
                       sigma_dT_o_T = 0.25 * sqrt(1.0/n_packets_cur + 1.0/n_packets_prev)
                       effective_precision = min(max(hydrostatic_precision, hydrostatic_n_sigma * sigma_dT_o_T), &
                            hydrostatic_precision_max)
                    else ! not enough packets in one of the two iterations to trust a noise estimate
                       effective_precision = hydrostatic_precision
                    endif

                    if (rel_diff > max_dT_o_T) then
                       max_dT_o_T = rel_diff
                       icell_max = icell
                    endif
                    mean_dT_o_T = mean_dT_o_T + rel_diff
                    mean_precision = mean_precision + effective_precision
                    n_tested = n_tested + 1
                    if (rel_diff > effective_precision) lconverged = .false.
                 endif
              enddo
              if (n_tested > 0) then
                 mean_dT_o_T = mean_dT_o_T / real(n_tested)
                 mean_precision = mean_precision / real(n_tested)
              endif
              if (allocated(cell_map_i) .and. allocated(cell_map_j)) then
                 max_i = cell_map_i(icell_max)
                 max_j = cell_map_j(icell_max)
              else
                 max_i = 0
                 max_j = 0
              endif

              ! Tdust alone can settle while the density is still relaxing towards
              ! its hydrostatic profile (the under-relaxed update only closes ~30%
              ! of the gap per iteration), which would make the final structure
              ! depend on the iteration at which the loop stops : also require the
              ! density to match the profile implied by the current Tdust.
              call equilibre_hydrostatique(density_residual, lapply=.false.)
              if (density_residual > hydro_density_precision) lconverged = .false.
           endif

           if (lconverged) then
              write(*,'(" Hydrostatic equilibrium converged after ", i0, " iteration(s): max |dT|/T = ", f7.4, &
                   & " at (i=", i0, ", j=", i0, ") (target: ", f6.4, ", noise-adjusted mean target: ", f6.4, &
                   & "), mean = ", f7.4, ", density residual = ", f7.4)') &
                   iter, max_dT_o_T, max_i, max_j, hydrostatic_precision, mean_precision, mean_dT_o_T, density_residual
           else
              Tdust_hydro_prev(:) = Tdust(:)
              N_packets_hydro_prev(:) = sum(xN_abs(:,1,:), dim=2)
              if (iter < n_iter_max) then
                 if (iter == 1 .and. start_iter == 1) then
                    write(*,'(" Updating hydrostatic equilibrium (iteration ", i0, ")")') iter
                 else
                    write(*,'(" Updating hydrostatic equilibrium (iteration ", i0, ")'//new_line('A') &
                         //' max |dT|/T = ", f7.4, &
                         & " at (i=", i0, ", j=", i0, ") (target: ", f6.4, ", noise-adjusted mean target: ", f6.4, &
                         & "), mean = ", f7.4, ", density residual = ", f7.4)') &
                         iter, max_dT_o_T, max_i, max_j, hydrostatic_precision, mean_precision, mean_dT_o_T, density_residual
                 endif
                 lupdate_hydro = .true.
              else
                 write(*,'(" WARNING: hydrostatic equilibrium did not converge after ", i0, " iterations: max |dT|/T = ", &
                      & f7.4, " at (i=", i0, ", j=", i0, ") (target: ", f6.4, ", noise-adjusted mean target: ", f6.4, &
                      & "), mean = ", f7.4, ", density residual = ", f7.4)') &
                      n_iter_max, max_dT_o_T, max_i, max_j, hydrostatic_precision, mean_precision, mean_dT_o_T, density_residual
              endif
           endif

        endif

        ! Physics iteration hook: dust sublimation
        ! Converged once no grain sublimates or re-condenses with the current temperature
        ! (outside the noise hysteresis band, frozen grains excluded)
        if (ldust_sublimation) then
           call update_sublimation(n_new_sublimated, n_recondensed, n_frozen, lapply=.false.)
           if (n_new_sublimated + n_recondensed > sublimation_change_tolerance * count(lsublimated)) then
              lconverged = .false.
              if (iter < n_iter_max) then
                 write(*,'(" Updating dust sublimation (iteration ", i0, "): ", i0, " sublimating, ", i0, &
                      & " re-condensing, ", i0, " frozen (grain or zone, cell) pairs")') &
                      iter, n_new_sublimated, n_recondensed, n_frozen
              else
                 write(*,'(" WARNING: dust sublimation did not converge after ", i0, " iterations: ", i0, &
                      & " sublimating, ", i0, " re-condensing (grain or zone, cell) pairs")') &
                      n_iter_max, n_new_sublimated, n_recondensed
              endif
           else
              write(*,'(" Dust sublimation converged after ", i0, " iteration(s): ", i0, " sublimating, ", i0, &
                   & " re-condensing (below tolerance), ", i0, " frozen (grain or zone, cell) pairs")') &
                   iter, n_new_sublimated, n_recondensed, n_frozen
              n_new_sublimated = 0 ; n_recondensed = 0 ! converged : the mask is not updated
           endif
        endif

        ! Apply the updates of the physics modules, in order : gas structure,
        ! dust redistribution, sublimation, then opacities and emission tables
        if ((.not.lconverged) .and. (iter < n_iter_max)) then
           if (lupdate_hydro) call equilibre_hydrostatique()
           if (ldust_sublimation) then
              if (lupdate_hydro) call set_pristine_dust_density()
              if (n_new_sublimated + n_recondensed > 0) &
                   call update_sublimation(n_new_sublimated, n_recondensed, n_frozen, lapply=.true.)
              if (lupdate_hydro .or. (n_new_sublimated + n_recondensed > 0)) call apply_sublimation()
           endif
           if (lupdate_hydro .or. (n_new_sublimated + n_recondensed > 0)) then
              call recompute_opacities(ltemperature_step=.true.)
              call update_dark_zone()
              call update_thermal_emission_tables(n_photons_eq_th_ini)
           endif
        endif

        ! Save per-iteration state for restart and inspection
        if (lhydrostatic) then
           call timer_start(t_output)
           call ecriture_temperature_hydro_iter(iter)
           call timer_stop(t_output)
           call timer_start(t_output)
           call ecriture_gas_density_hydro_iter(iter)
           call timer_stop(t_output)
        endif
        if (ldust_sublimation .and. (.not.lmcfost_lib)) call write_sublimation_mask(iter)

        if (lconverged) exit physics_loop
     enddo physics_loop

     ! Write final converged temperature and SED once iterations are complete
     if (lphysics_iter) then
        if (lhydrostatic) call print_hydrostatic_scale_height()
        if (ldust_sublimation .and. (.not. lmcfost_lib)) call write_sublimation_mask(0)
        lDA = lapprox_diffusion .and. l_is_dark_zone ! applied after each Monte Carlo step of the loop
        if (.not. lmcfost_lib) then
           call timer_start(t_output)
           call ecriture_temperature(merge(2, 1, lDA))
           call timer_stop(t_output)
           call timer_start(t_output)
           call ecriture_sed(1)
           call timer_stop(t_output)
           if (lradiation_pressure) call write_radiation_pressure()
        endif
        call reset_sed() ! for the next step
     endif

     if (allocated(Tdust_hydro_prev)) deallocate(Tdust_hydro_prev)
     call free_hydrostatic()
     call free_sublimation()
     if (allocated(N_packets_hydro_prev)) deallocate(N_packets_hydro_prev)
  endif

  ! ── Observables (Image / SED) ──
  if (lmono0) then
     call run_image_mc()
  else if (lsed) then
     call run_sed_mc()
  endif

  if (lscatt_ray_tracing) call dealloc_ray_tracing()

  return

end subroutine dust_transfer_sub

!***********************************************************

subroutine mc_photon_loop(lambda_in, n_photons2, n_phot_lim, nnfot1_start, laffichage, lno_capteur)
  ! Monte Carlo photon loop — shared kernel used by thermal, image, and SED modes.
  ! The mode-dependent behaviour is controlled by module-level flags:
  !   letape_th  -> thermal structure (multi-wavelength, re-emission)
  !   lmono      -> monochromatic (forced scattering, image/SED)
  !   lmono0     -> image mode (fixed photon count)
  ! lno_capteur: packets leaving the grid are not binned (MC images and SEDs not
  ! allocated, e.g. scattered continuum of the molecular lines)
  ! C. Pinte
  ! 07/2026 — Extracted from dust_transfer_sub

  implicit none

#include "sprng_f.h"

  integer, intent(in) :: lambda_in, n_photons2, nnfot1_start
  real, intent(in) :: n_phot_lim
  logical, intent(in) :: laffichage
  logical, intent(in), optional :: lno_capteur

  ! Local variables
  type(photon_packet) :: pkt
  logical :: lcapteur
  integer :: id, capt, ibar, n_photons1_cumul, n_photons2_local, nnfot1
  real :: rand
  logical :: lintersect
  real(kind=dp), target :: nnfot2, n_phot_sed2
  real(kind=dp), pointer :: p_nnfot2
  real(kind=dp) :: n_phot_envoyes_in_loop

  ibar = 1
  n_photons1_cumul = 0
  lcapteur = .true.
  if (present(lno_capteur)) lcapteur = .not.lno_capteur

  ! OMP parallel photon transport loop
  !$omp parallel &
  !$omp default(none) &
  !$omp private(pkt, n_photons2_local) &
  !$omp private(id,lintersect,p_nnfot2,nnfot2,n_phot_sed2,n_phot_envoyes_in_loop,rand) &
  !$omp private(capt,nnfot1) &
  !$omp shared(lambda_in, n_photons2, nnfot1_start,n_photons_loop,capt_sup,n_phot_lim,lscatt_ray_tracing1) &
  !$omp shared(n_phot_envoyes,nb_proc,l_p_lambda_is_lambda,lcapteur) &
  !$omp shared(stream,laffichage,lmono,lmono0,lProDiMo,lML,letape_th,tab_lambda,n_photons_lambda, n_photons1_cumul,ibar)
  n_photons2_local = n_photons2
  if (letape_th) then
     p_nnfot2 => nnfot2
  else
     if (lmono0) then
        p_nnfot2 => nnfot2
     else
        p_nnfot2 => n_phot_sed2

        if (lProDiMo.or.lML)  then
           p_nnfot2 => nnfot2  ! Constant number of packets per wavelength
           ! Increase number of packets in the UV
           if (tab_lambda(lambda_in) < 0.5) n_photons2_local = n_photons_lambda * 10
        endif
     endif
  endif

  id = 1 ! For sequential code
  !$ id = omp_get_thread_num() + 1

  !$omp do schedule(dynamic,1)
  do nnfot1=nnfot1_start,n_photons_loop
     nnfot2 = 0.0_dp
     p_nnfot2 = 0.0_dp
     n_phot_envoyes_in_loop = 0.0_dp
     n_phot_sed2 = 0.0_dp
     photon : do while ((p_nnfot2 < n_photons2_local).and.(n_phot_envoyes_in_loop < n_phot_lim))
        nnfot2=nnfot2+1.0_dp
        n_phot_envoyes_in_loop = n_phot_envoyes_in_loop + 1.0_dp

        ! Wavelength choice
        if (.not.lmono) then
           rand = sprng(stream(id))
           call select_wl_em(rand,pkt%lambda)
        else
           pkt%lambda = lambda_in
        endif
        n_phot_envoyes(pkt%lambda,id) = n_phot_envoyes(pkt%lambda,id) + 1.0_dp

        pkt%p_lambda = merge(pkt%lambda, 1, l_p_lambda_is_lambda)

        ! Packet emission
        call emit_packet(id, pkt, lintersect)

        ! Packet propagation
        if (lintersect) call propagate_packet(id, pkt)

        ! The packet has now exited : on le met dans le bon capteur
        if (lcapteur.and.pkt%alive.and.(.not.pkt%flag_ISM)) then
           call capteur(id, pkt, capt)
           if (capt == capt_sup) n_phot_sed2 = n_phot_sed2 + 1.0_dp ! number of photons received for step 2
        endif
     enddo photon !nnfot2

     ! Progress bar
     !$omp atomic
     n_photons1_cumul = n_photons1_cumul+1
     if (laffichage) then
        if (real(n_photons1_cumul) > 0.02*ibar * real(n_photons_loop)) then
           call progress_bar(ibar)
           !$omp atomic
           ibar = ibar+1
        endif
     endif
  enddo !nnfot1
  !$omp end do
  !$omp end parallel
  if (laffichage) call progress_bar(50)

  return

end subroutine mc_photon_loop

!***********************************************************

subroutine run_thermal_mc(lwrite_output)
  ! Runs the thermal structure Monte Carlo calculation
  ! Iterates over non-equilibrium grains (nRE) if needed
  ! Calculates temperature structure and writes output
  ! C. Pinte
  ! 07/2026 — Extracted from dust_transfer_sub

  use radiation_field, only : reset_radiation_field, init_radiation_pressure
  use MRW, only : reset_MRW_counters, print_MRW_counters
  implicit none

  logical, optional, intent(in) :: lwrite_output

  integer :: n_photons2, nnfot1_start, n_iter, itime, lambda
  real :: n_phot_lim, time
  logical :: flag_em_nRE, laffichage, lwrite, lDA
  real(kind=dp) :: n_phot_sed2

  lwrite = .true.
  if (present(lwrite_output)) lwrite = lwrite_output

  ! Reset energy and temperature arrays for clean iteration state
  call reset_radiation_field()
  call init_radiation_pressure()
  call reset_temperature()
  ! With lhydrostatic, run_thermal_mc is called once per iteration with
  ! lwrite_output=.false.: the SED is reset here so iterations do not accumulate,
  ! and kept at the end so dust_transfer_sub can write the converged one.
  call reset_sed()
  call reset_MRW_counters(nb_proc)

  laffichage = .true.
  n_photons2 = n_photons_eq_th
  n_phot_lim = 1.0e30 ! packets are not killed
  nnfot1_start = 1
  n_phot_sed2 = 0.0_dp
  ! energy of the packets: 1 at the start of a temperature calculation (modified by
  ! emission_nRE between the nRE iterations). Not set by the library path otherwise
  ! (mcfost2phantom), where the packets carried no energy
  E_paquet = 1.0_dp

  lambda = 1

  letape_th = .true.

  write(*,*) "Computing temperature structure ..."
  if (laffichage) call progress_bar(0)

  n_iter = 0
  do
     n_photons2 = n_photons_eq_th

     ! Todo : we do no need to pass lambda here
     call timer_start(t_mc_temperature)
     call mc_photon_loop(lambda, n_photons2, n_phot_lim, nnfot1_start, laffichage)
     call timer_stop(t_mc_temperature)

     letape_th = .false. ! A priori, on a calcule la temperature
     call timer_start(t_temperature)
     if (lRE_LTE) then
        call Temp_finale()
        if (lreemission_stats) call reemission_stats()
     endif
     if (lRE_nLTE) then
        call Temp_finale_nLTE()
     endif
     call timer_stop(t_temperature)
     if (lnRE) then
        call timer_start(t_temperature_nRE)
        call Temp_nRE(flag_em_nRE)
        if (lbenchmark_SHG) then
           ! imposed radiation field: nothing to re-emit, no iteration
           flag_em_nRE = .true.
        else
           call update_proba_abs_nRE()
        endif
        call timer_stop(t_temperature_nRE)
        if (n_iter > 10) then
           flag_em_nRE = .true.
           write(*,*) "WARNING: Reaching the maximum number of iterations"
           write(*,*) "radiation field may not be converged"
        endif

        if (.not.flag_em_nRE) then ! need to iterate
           call timer_start(t_temperature_nRE)
           call emission_nRE()
           call timer_stop(t_temperature_nRE)
           letape_th = .true.
           n_iter = n_iter + 1
           write(*,*) "Starting iteration", n_iter
        endif
     endif

     if (.not.letape_th) exit
  enddo
  if (lMRW) call print_MRW_counters(real(n_photons_eq_th,dp) * n_photons_loop * (n_iter + 1))

  ! diffusion approximation in the dark zone (cells at T_min in the Monte Carlo step)
  lDA = lapprox_diffusion .and. l_is_dark_zone .and. lwrite
  if (lDA) then
     call compute_diffusion_approx()
     call diffusion_approx_nLTE_nRE()
  endif

  if ((.not. lmcfost_lib) .and. lwrite) then
     call timer_start(t_output)
     call ecriture_temperature(merge(2, 1, lDA))
     call timer_stop(t_output)
     call timer_start(t_output)
     call ecriture_sed(1)
     call timer_stop(t_output)
  endif

  ! Reset for the next step
  if (lwrite) call reset_sed()

  call system_clock(time_end)
  if (time_end < time_begin) then
     time=(time_end + (1.0 * time_max)- time_begin)/real(time_tick)
  else
     time=(time_end - time_begin)/real(time_tick)
  endif
  if (time > 60) then
     itime = int(time)
     write (*,'(" Temperature calculation complete in ", I0, "h", I3, "m", I3, "s")')  &
          itime/3600, mod(itime/60,60), mod(itime,60)
  else
     itime = int(time)
     write (*,'(" Temperature calculation complete in ", F5.2, "s")')  time
  endif
  if (loutput_J_step1) call ecriture_J(1)
  ! returned to phantom in library mode; with hydrostatic or sublimation iterations, written once
  ! after the loop (lwrite_output=.false. during the iterations)
  if (lradiation_pressure .and. lwrite .and. (.not.lmcfost_lib)) call write_radiation_pressure()

  return

end subroutine run_thermal_mc

!***********************************************************

subroutine run_image_mc()
  ! Runs monochromatic image calculation (MC photon loop + ray-tracing maps)
  ! C. Pinte
  ! 07/2026 — Extracted from dust_transfer_sub

  implicit none

  integer :: lambda, p_lambda
  integer :: ibin, iaz, itime, i
  integer :: nnfot1_start, n_photons2
  real :: n_phot_lim, time
  integer(kind=8) :: time_1, time_2, time_RT, time_source_fct
  logical :: laffichage

  time_source_fct = 0 ; time_RT = 0
  lmono = .true.
  E_paquet = 1.0_dp
  laffichage = .true.
  nnfot1_start = 1
  n_photons2 = n_photons_image
  n_phot_lim = 1.0e30

  lambda = 1
  p_lambda = 1

  call timer_start(t_step2_setup)
  ! The scattering matrices of the image wavelength are computed by opacity(1) in init_dust_transfer
  ! (per cell with method 2, always used for ray-traced images: select_scattering_method)

  if (lspherical.or.l3D) then
     call no_dark_zone()
  else
     if (lcylindrical) call define_dark_zone(lambda,p_lambda,tau_dark_zone_obs,.false.)
  endif

  if (lweight_emission) call define_proba_weight_emission(lambda)

  call repartition_energie(lambda)
  call timer_stop(t_step2_setup)

  write(*,*) "frac. energy emitted by star(s) : ", real(frac_E_stars(1))
  if (n_stars > 1) then
     write(*,*) "Relative fraction of energy emitted by each star:"
     do i=1, n_stars
        write(*,*) "Star #", i, "-->", real(prob_E_star(1,i))
     enddo
  endif

  write(*,*) "Computing MC radiation field ..."
  if (laffichage) call progress_bar(0)

  ! MC photon loop

  ! todo : lambda and p_lambda are always 1 here : it does not look like we need to pass lambda as input here
  call timer_start(t_mc_step2)
  call mc_photon_loop(lambda, n_photons2, n_phot_lim, nnfot1_start, laffichage)
  call timer_stop(t_mc_step2)

  ! Stokes FITS output from MC packets
  if (loutput_mc) then
     call timer_start(t_output)
     call write_stokes_fits()
     call timer_stop(t_output)
  endif

  ! Ray-tracing map
  if (lscatt_ray_tracing) then

     call system_clock(time_end)
     time=(time_end - time_begin)/real(time_tick)
     if (time > 60) then
        itime = int(time)
        write (*,'(" Time = ", I0, "h", I3, "m", I3, "s")')  itime/3600, mod(itime/60,60), mod(itime,60)
     else
        write (*,'(" Time = ", F5.2, "s")')  time
     endif

     ! thermal emissivity, independent of the inclination
     call timer_start(t_source_fct)
     call calc_Jth(lambda)
     call timer_stop(t_source_fct)

     do ibin=1,RT_n_incl
        if (lscatt_ray_tracing1) then
           do iaz=1, RT_n_az
              call system_clock(time_1)
              call timer_start(t_source_fct)
              call init_dust_source_fct1(lambda,ibin,iaz)
              call timer_stop(t_source_fct)
              call system_clock(time_2)
              time_source_fct = time_source_fct + (time_2 - time_1)

              time_1 = time_2
              call timer_start(t_ray_tracing)
              call dust_map(lambda,ibin,iaz)
              call timer_stop(t_ray_tracing)
              if (ltau_surface) call compute_tau_surface_map(lambda,tau_surface, ibin,iaz)
              if (ltau_map) call compute_tau_map(lambda, ibin, iaz)
              call system_clock(time_2)
              time_RT = time_RT + (time_2 - time_1)
           enddo
        else
           iaz=1
           call system_clock(time_1)
           call timer_start(t_source_fct)
           call init_dust_source_fct2(lambda,p_lambda,ibin)
           call timer_stop(t_source_fct)
           call system_clock(time_2)
           time_source_fct = time_source_fct + (time_2 - time_1)

           time_1 = time_2
           call timer_start(t_ray_tracing)
           call dust_map(lambda,ibin,iaz)
           call timer_stop(t_ray_tracing)
           if (ltau_surface) call compute_tau_surface_map(lambda,tau_surface, ibin,iaz)
           if (ltau_map) call compute_tau_map(lambda, ibin, iaz)
           call system_clock(time_2)
           time_RT = time_RT + (time_2 - time_1)
        endif

        call system_clock(time_end)
        time=(time_end - time_begin)/real(time_tick)
        if (time > 60) then
           itime = int(time)
           write (*,'(" Time = ", I0, "h", I3, "m", I3, "s")')  itime/3600, mod(itime/60,60), mod(itime,60)
        else
           write (*,'(" Time = ", F5.2, "s")')  time
        endif
     enddo

     call timer_start(t_output)
     call ecriture_map_ray_tracing()
     call timer_stop(t_output)
     if (ltau_surface) call write_tau_surface(0) ! 0 for continuum
     if (ltau_map) call write_tau_map(0)
     write(*,*) "Source fct time", time_source_fct/real(time_tick), "s"
     write(*,*) "RT time        ", time_RT/real(time_tick), "s"
  endif

  return

end subroutine run_image_mc

!***********************************************************

subroutine run_sed_mc()
  ! Runs multi-wavelength SED calculation (MC photon loop + ray-tracing + output)
  ! Handles both lsed_complete (.true. and .false.) paths internally.
  ! C. Pinte
  ! 07/2026 — Extracted from dust_transfer_sub

  implicit none

  integer :: lambda, p_lambda
  integer :: ibin, iaz, itime, nnfot1_start, n_photons2, nnfot1, n_lambda_sed, id, icell
  type(photon_packet) :: pkt
  real :: n_phot_lim, time, tau
  real(kind=dp) :: x, y, z, u, v, w, nnfot2, lmin, lmax
  real(kind=dp), dimension(4) :: Stokes
  integer(kind=8) :: time_1, time_2, time_RT, time_source_fct
  logical :: laffichage, lscatt_ray_tracing1_save, lscatt_ray_tracing2_save
  logical :: lintersect, lcompute_dust_prop

  time_source_fct = 0 ; time_RT = 0
  lmono = .true.
  E_paquet = 1.0_dp
  laffichage = .false.
  n_photons2 = n_photons_lambda
  n_phot_lim = n_photons_lim
  nnfot1_start = 1

  call timer_start(t_step2_setup)
  ! Setup step 2 for non-complete SED (separate wavelength grid)
  if (.not.lsed_complete) then
     call setup_scattering()
     call realloc_step2()
     call init_lambda2()
     call init_optical_indices()
     call star_energy_distribution()
     E_ISM = 0.0

     if (lscatt_ray_tracing) then
        call alloc_ray_tracing()
        call init_directions_ray_tracing()
     endif

     call read_saved_dust_prop(letape_th, lcompute_dust_prop)
     if (lcompute_dust_prop) then
        write(*,'(a30, $)') "Computing dust properties ..."
     else
        write(*,'(a46, $)') "Reading dust properties from previous run ..."
     endif
     do lambda=1,n_lambda2
        if (lcompute_dust_prop) then
           call timer_start(t_dust_prop)
           call prop_grains(lambda)
           call timer_stop(t_dust_prop)
        endif
        call timer_start(t_opacity)
        call opacity(lambda)
        call timer_stop(t_opacity)
     enddo
     if (lcompute_dust_prop) call save_dust_prop(letape_th)
     write(*,*) "Done"

     n_lambda_sed = n_lambda2
  else
     n_lambda_sed = n_lambda
  endif

  ! Ray-tracing needs per-cell Mueller matrices: switch to method 2 unless they are
  ! already stored for every wavelength (both wavelength grids: with a separate SED grid,
  ! method 1 can still be forced in the parameter file)
  if (lscatt_ray_tracing .and. (lscattering_method1 .or. .not.l_p_lambda_is_lambda)) then
     call realloc_ray_tracing_scattering_matrix()
     ! The per-grain Mueller matrices of method 1 are normalised to S11 = 1 (normalise_Mueller_matrix):
     ! recompute them with the method 2 normalisation (S11 normalised to Qsca) used by
     ! calc_local_scattering_matrices, otherwise the ray-traced scattered light is wrong
     do lambda=1,n_lambda_sed
        call prop_grains(lambda)
     enddo
  endif
  call timer_stop(t_step2_setup)

  ! Loop over SED wavelengths
  do lambda = 1, n_lambda_sed
     call timer_start(t_step2_setup)
     p_lambda = merge(lambda, 1, l_p_lambda_is_lambda)

     ! Scattering data stored for a single wavelength (p_lambda = 1, separate SED wavelength
     ! grid or after the switch to method 2): recomputed for each wavelength, with or without
     ! ray tracing, as the Monte Carlo scattering also reads them (they held the last wavelength)
     if (.not.l_p_lambda_is_lambda) then
        if (lscattering_method1) then
           call opacity(lambda) ! ksca_CDF(:,:,1)
        else
           call calc_local_scattering_matrices(lambda)
        endif
     endif

     if (lspherical.or.l3D) then
        call no_dark_zone()
     else
        if (lcylindrical) call define_dark_zone(lambda,p_lambda,tau_dark_zone_obs,.false.)
     endif

     if (lweight_emission) call define_proba_weight_emission(lambda)

     call repartition_energie(lambda)

     if (lambda == 1) then
        write(*,*) "# Wavelength [mum]  frac. E star     tau midplane"
     endif

     ! Optical depth along midplane
     x=0.0 ; y=0.0 ; z=0.0
     Stokes = 0.0_dp ; Stokes(1) = 1.0_dp
     w = 0.0 ; u = 1.0 ; v = 0.0
     call index_cell(x,y,z, icell)
     call optical_length_tot(1,lambda,Stokes,icell,x,y,z,u,v,w,tau,lmin,lmax)
     write(*,*) "", real(tab_lambda(lambda)) ,"  ", real(frac_E_stars(lambda)), "  ", tau

     ! MC photon loop
     call timer_stop(t_step2_setup)
     call timer_start(t_mc_step2)
     call mc_photon_loop(lambda, n_photons2, n_phot_lim, nnfot1_start, laffichage)
     call timer_stop(t_mc_step2)

     ! Interstellar radiation field
     if ((.not.letape_th).and.(lProDiMo.or.lML)) then
        lscatt_ray_tracing1_save = lscatt_ray_tracing1
        lscatt_ray_tracing2_save = lscatt_ray_tracing2
        lscatt_ray_tracing1 = .false.
        lscatt_ray_tracing2 = .false.

        if (lProDiMo) call save_J_ProDiMo(lambda)
        if (lML)      call save_J_ML(lambda,.false.)

        !$omp parallel &
        !$omp default(none) &
        !$omp shared(lambda,p_lambda,n_photons_lambda,n_photons_loop,n_phot_envoyes_ISM) &
        !$omp private(id, nnfot1, pkt, lintersect, nnfot2)

        !$omp do schedule(dynamic,1)
        do nnfot1=1,n_photons_loop
           id = 1
           !$ id = omp_get_thread_num() + 1
           nnfot2 = 0.0_dp
           photon_ISM : do while (nnfot2 < n_photons_lambda)
              n_phot_envoyes_ISM(lambda,id) = n_phot_envoyes_ISM(lambda,id) + 1.0_dp

              call emit_packet_ISM(id, pkt%icell,pkt%x,pkt%y,pkt%z,pkt%u,pkt%v,pkt%w,pkt%Stokes,lintersect)
              pkt%flag_ISM = .true.
              pkt%flag_star = .false.
              pkt%flag_direct_star = .false.
              pkt%flag_scatt = .false.
              pkt%alive = .true.
              pkt%ct = 0.0_dp

              if (.not.lintersect) then
                 cycle photon_ISM
              else
                 nnfot2 = nnfot2 + 1.0_dp
                 pkt%lambda = lambda   ! propagate_packet changes the wavelength of absorbed packets
                 pkt%p_lambda = p_lambda
                 call propagate_packet(id, pkt)
              endif
           enddo photon_ISM
        enddo
        !$omp end do
        !$omp end parallel

        lscatt_ray_tracing1 = lscatt_ray_tracing1_save
        lscatt_ray_tracing2 = lscatt_ray_tracing2_save

        if (lML) call save_J_ML(lambda,.true.)
     endif

     ! SED ray-tracing
     if (lscatt_ray_tracing) then
        ! thermal emissivity, independent of the inclination
        call timer_start(t_source_fct)
        call calc_Jth(lambda)
        call timer_stop(t_source_fct)

        do ibin=1,RT_n_incl
           if (lscatt_ray_tracing1) then
              do iaz=1, RT_n_az
                 call system_clock(time_1)
                 call timer_start(t_source_fct)
                 call init_dust_source_fct1(lambda,ibin,iaz)
                 call timer_stop(t_source_fct)
                 call system_clock(time_2)
                 time_source_fct = time_source_fct + (time_2 - time_1)

                 time_1 = time_2
                 call timer_start(t_ray_tracing)
                 call dust_map(lambda,ibin,iaz)
                 call timer_stop(t_ray_tracing)
                 call system_clock(time_2)
                 time_RT = time_RT + (time_2 - time_1)
              enddo
           else
              iaz=1
              call system_clock(time_1)
              call timer_start(t_source_fct)
              call init_dust_source_fct2(lambda,p_lambda,ibin)
              call timer_stop(t_source_fct)
              call system_clock(time_2)
              time_source_fct = time_source_fct + (time_2 - time_1)

              time_1 = time_2
              call timer_start(t_ray_tracing)
              call dust_map(lambda,ibin,iaz)
              call timer_stop(t_ray_tracing)
              call system_clock(time_2)
              time_RT = time_RT + (time_2 - time_1)
           endif
        enddo

        ! Reset for the next wavelength, one thread per copy: these arrays have a copy
        ! per thread (0.8 GB with 16 threads for the W5 benchmark) and a serial reset
        ! took longer than the ray tracing itself
        !$omp parallel do default(none) shared(lscatt_ray_tracing1,xI_scatt,I_spec,I_spec_star,nb_proc) &
        !$omp private(id) schedule(static,1)
        do id=1, nb_proc
           if (lscatt_ray_tracing1) then
              xI_scatt(:,:,:,:,:,id) = 0.0_dp
           else
              I_spec(:,:,:,:,id) = 0.0_dp ; I_spec_star(:,id) = 0.0_dp
           endif
        enddo
        !$omp end parallel do
     endif

  enddo ! lambda

  ! Write outputs after completing all wavelengths
  call timer_start(t_output)
  call ecriture_sed(2)
  call timer_stop(t_output)
  if (lscatt_ray_tracing) then
     call timer_start(t_output)
     call ecriture_sed_ray_tracing()
     call timer_stop(t_output)
     write(*,*) "Source fct time", time_source_fct/real(time_tick), "s"
     write(*,*) "RT time        ", time_RT/real(time_tick), "s"
  endif
  if (lProDiMo) call mcfost2ProDiMo()
  if (loutput_UV_field) call ecriture_UV_field()
  if (loutput_J) call ecriture_J(2)

  return

end subroutine run_sed_mc


!***********************************************************

subroutine emit_packet(id, pkt, lintersect)
  ! Emits a packet at wavelength pkt%lambda (set by the caller): position, direction, Stokes vector,
  ! cell and flags
  ! C. Pinte
  ! 27/05/09

  integer, intent(in) :: id
  type(photon_packet), intent(inout) :: pkt
  logical, intent(out) :: lintersect

  real :: rand, rand2, rand3, rand4
  integer :: i_star

  real(kind=dp) :: w02

  real :: hc_lk, correct_spot, cos_thet_spot, x_spot, y_spot, z_spot


  associate(lambda => pkt%lambda, icell => pkt%icell, x0 => pkt%x, y0 => pkt%y, z0 => pkt%z, &
       u0 => pkt%u, v0 => pkt%v, w0 => pkt%w, Stokes => pkt%Stokes, &
       flag_star => pkt%flag_star, flag_ISM => pkt%flag_ISM)

  lintersect = .true.
  pkt%flag_scatt = .false.
  pkt%flag_direct_star = .false. ! set by propagate_packet
  pkt%alive = .true.
  pkt%ct = 0.0_dp

  rand = sprng(stream(id))
  if (rand <= frac_E_stars(lambda)) then ! Emission depuis �toile
     flag_star=.true.
     flag_ISM=.false.

     rand = sprng(stream(id))
     ! Choix de l'�toile
     call select_star(lambda,rand,i_star)
     ! Emission depuis l'�toile
     rand  = sprng(stream(id))
     rand2 = sprng(stream(id))
     rand3 = sprng(stream(id))
     rand4 = sprng(stream(id))
     call emit_packet_uniform_sphere(id, i_star,rand,rand2,rand3,rand4, icell,x0,y0,z0,u0,v0,w0,w02,lintersect)
     ! Unpolarized light emanant de l'star
     Stokes(1) = E_paquet ; Stokes(2) = 0.0 ; Stokes(3) = 0.0 ; Stokes(4) = 0.0

     !********************************************************
     ! Hot spot parameters
     !********************************************************

     if (lspot) then
        !write(*,*) "*******************"
        !write(*,*) "*  Adding a spot  *"
        !write(*,*) "*******************"
        ! Not very smart, it calculates for each packet

        ! Position
        z_spot = cos(theta_spot/180.*pi)
        x_spot = sin(theta_spot/180.*pi) * cos(phi_spot/180.*pi)
        y_spot = sin(theta_spot/180.*pi) * sin(phi_spot/180.*pi)

        ! Angle subtended by the spot
        cos_thet_spot = sqrt(1.0 - surf_fraction_spot)

        ! If the photon is in the spot, the intensity is corrected
        ! Multiply by r_star car x0, y0, et z0 ont ete multiplies par r_star
        !write(*,*) "test"
        if (x_spot*x0+y_spot*y0+z_spot*z0  > cos_thet_spot * star(1)%r) then
           !  Rapport des intensites point chaud / star
           hc_lk = hp * c_light / (tab_lambda(lambda)*1e-6 * kb)
           correct_spot = (exp(hc_lk/star(1)%T) - 1)/(exp(hc_lk/T_spot) - 1)

           ! Packet energy correction
           Stokes(:) = Stokes(:) * correct_spot
        endif
     endif ! lspot

  else  if (rand <= frac_E_disk(lambda)) then! Emission from the Disk
     flag_star=.false.
     flag_ISM=.false.

     ! Initial position
     rand = sprng(stream(id))
     call select_cellule(lambda,rand, icell)

     rand  = sprng(stream(id))
     rand2 = sprng(stream(id))
     rand3 = sprng(stream(id))
     call  pos_em_cell(icell, rand,rand2,rand3,x0,y0,z0)

     ! Flight direction (uniform)
     call random_isotropic_direction(id, u0,v0,w0)

     ! Stokes parameters : lumi�re non polaris�e
     Stokes(1) = E_paquet ; Stokes(2) = 0.0 ; Stokes(3) = 0.0 ; Stokes(4) = 0.0

     if (lweight_emission) then
        Stokes(1) = Stokes(1) * correct_E_emission(icell)
     endif
  else ! Emission ISM
     flag_star=.false.
     flag_ISM=.true.
     call emit_packet_ISM(id,icell,x0,y0,z0,u0,v0,w0,stokes,lintersect)
  endif !(rand < prob_E_star)

  end associate

  return

end subroutine emit_packet

!***********************************************************

subroutine propagate_packet(id, pkt)
  ! C. Pinte
  ! 27/05/09
  ! Added the case where Mueller matrices are given as inputs
  ! 20/04/2023

  ! - flag_star_direct and flag_scatt to initialize : on a besoin des 2
  ! - separate 1st scattering and the rest
  ! - lom deleted !

  use MRW, only : make_MRW_step, gamma_MRW, mrw_wall_safety, n_min_interactions_MRW, n_mrw_step_max, &
       mrw_chain_mode, z_extrap_MRW, lmrw_after_abs, lmrw_cutoff, gamma_cut_MRW, make_MRW_step_cutoff, &
       n_MRW_walks, n_MRW_leaks
  use thermal_emission, only : compute_MRW_opacities, im_reemission_LTE, compute_MRW_band_opacities, &
       im_reemission_LTE_band, chi_tr_MRW, save_radiation_pressure_MRW
  use radiation_field, only : xKJ_abs, xN_abs

  integer, intent(in) :: id
  type(photon_packet), intent(inout) :: pkt

  real(kind=dp), dimension(4,4) :: M
  real(kind=dp) :: u1,v1,w1, phi, cospsi
  real(kind=dp) :: d, d_step, chi_trans_cell, kappa_abs_ref, ct, sigma_leak
  real(kind=dp) :: x_w, y_w, z_w ! start of a walk, for the radiation pressure estimator
  logical :: lmrw_done, lleak
  integer :: step_count
  integer :: igrain, itheta
  integer :: n_iteractions_in_cell, icell_old
  integer :: p_icell ! dust cell: icell with variable dust, icell1 otherwise (only physical_length changes icell)
  real :: tau, dvol
  ! Random numbers in double precision: sprng returns a double in [0,1), which a single-precision
  ! variable rounds to 1.0 for 3e-8 of the draws (>= 1 - 2**-25)
  real(kind=dp) :: rand, rand2, rand_tau

  logical :: flag_sortie

  associate(lambda => pkt%lambda, p_lambda => pkt%p_lambda, icell => pkt%icell, &
       x => pkt%x, y => pkt%y, z => pkt%z, u => pkt%u, v => pkt%v, w => pkt%w, Stokes => pkt%Stokes, &
       flag_star => pkt%flag_star, flag_direct_star => pkt%flag_direct_star, flag_ISM => pkt%flag_ISM, &
       flag_scatt => pkt%flag_scatt, lpacket_alive => pkt%alive)

  flag_scatt = .false.
  flag_sortie = .false.

  if (flag_star) then
     flag_direct_star = .true.
  else
     flag_direct_star = .false.
  endif

  p_icell = merge(icell, icell1, lvariable_dust)

  ! Loop over packet interactions:
  ! - advance the packet
  ! - make it interact with dust if needed
  n_iteractions_in_cell = 0
  infinie : do

     ! Packet propagation until next interaction
     !if (.not.letape_th) then
     !   if (.not.flag_star) Stokes=0.
     !endif

     ! Modified Random Walk (MRW, Min et al. 2009; Robitaille 2010):
     ! Accelerate photon diffusion in optically thick cells during thermal equilibrium calculation
     ! Radiation pressure: a walk adds its displacement to the flux estimator (save_radiation_pressure_walk)
     if (lMRW .and. letape_th .and. lonly_LTE .and. (.not. lmono) .and. (.not. lxJ_abs_step1) .and. &
          (.not. flag_star) .and. (.not. flag_ISM) .and. (n_iteractions_in_cell >= n_min_interactions_MRW) .and. &
          (.not. (lmrw_after_abs .and. flag_scatt)) .and. (icell > 0) .and. (icell <= n_cells)) then
        ! flag_scatt: the last event was a scattering (cleared by an absorption and after a walk)
        ! chi_max_MRW: upper bound of chi_trans in the cell (0 if the MRW cannot trigger): the
        ! temperature and the MRW opacities are only computed if d * chi_max_MRW can exceed gamma
        if (associated(distance_to_closest_wall) .and. (chi_max_MRW(icell) > 0.0_dp)) then
           d = distance_to_closest_wall(icell, x, y, z)
           if (lmrw_cutoff .and. (d * chi_max_MRW(icell) > gamma_MRW)) then
              ! Frequency cutoff (MRW.f90): walk of the thick band only, if the packet wavelength is in it
              d_step = (1.0_dp - mrw_wall_safety) * d
              if (chi_tr_MRW(lambda, p_icell) * kappa_factor(icell) * d_step >= gamma_cut_MRW) then
                 call compute_MRW_band_opacities(id, icell, d_step, chi_trans_cell, kappa_abs_ref, sigma_leak)
                 if (d_step * chi_trans_cell > gamma_MRW) then
                    x_w = x ; y_w = y ; z_w = z
                    call make_MRW_step_cutoff(id, pkt, d_step, chi_trans_cell, sigma_leak, ct, lleak)
                    n_MRW_walks(id) = n_MRW_walks(id) + 1
                    if (lleak) n_MRW_leaks(id) = n_MRW_leaks(id) + 1

                    ! Continuous path-length absorption deposition of the thick band
                    xKJ_abs(icell, id) = xKJ_abs(icell, id) + kappa_abs_ref * ct * Stokes(1)
                    if (lsave_n_packet_per_cell) xN_abs(icell, 1, id) = xN_abs(icell, 1, id) + 1.0_dp
                    ! thick band
                    if (lradiation_pressure) call save_radiation_pressure_MRW(id, icell, d_step, .true., &
                         Stokes(1), x_w,y_w,z_w, x,y,z)

                    ! Wavelength at the updated temperature: thin band after a leak (the packet is then
                    ! transported explicitly), thick band after an escape through the sphere surface
                    rand = sprng(stream(id))
                    call im_reemission_LTE_band(id, icell, p_icell, d_step, .not.lleak, rand, lambda)
                    p_lambda = merge(lambda, 1, l_p_lambda_is_lambda)

                    Stokes(2) = 0.0_dp
                    Stokes(3) = 0.0_dp
                    Stokes(4) = 0.0_dp
                    flag_star = .false.
                    flag_direct_star = .false.
                    flag_scatt = .false.
                    flag_ISM = .false.
                    n_iteractions_in_cell = 0
                 endif
              endif
           else if (d * chi_max_MRW(icell) > gamma_MRW) then
              call compute_MRW_opacities(id, icell, chi_trans_cell, kappa_abs_ref)
              if (d * chi_trans_cell > gamma_MRW) then
                 lmrw_done = .false.
                 step_count = 0
                 do while (d * chi_trans_cell > gamma_MRW)
                    step_count = step_count + 1
                    if (step_count > n_mrw_step_max) exit

                    d_step = (1.0_dp - mrw_wall_safety) * d
                    x_w = x ; y_w = y ; z_w = z
                    if ((mrw_chain_mode == 2) .and. (step_count > 1)) then
                       call make_MRW_step(id, pkt, d_step, chi_trans_cell, ct, 0.0_dp)
                    else
                       call make_MRW_step(id, pkt, d_step, chi_trans_cell, ct, z_extrap_MRW)
                    endif

                    ! Continuous path-length absorption deposition (matching save_radiation_field)
                    xKJ_abs(icell, id) = xKJ_abs(icell, id) + kappa_abs_ref * ct * Stokes(1)
                    if (lsave_n_packet_per_cell) xN_abs(icell, 1, id) = xN_abs(icell, 1, id) + 1.0_dp
                    if (lradiation_pressure) call save_radiation_pressure_MRW(id, icell, d_step, .false., &
                         Stokes(1), x_w,y_w,z_w, x,y,z)

                    lmrw_done = .true.
                    n_MRW_walks(id) = n_MRW_walks(id) + 1
                    ! One step per walk: the next walk starts after n_min_interactions_MRW real
                    ! interactions, with a fresh direction (see mrw_chain_mode)
                    if (mrw_chain_mode == 0) exit

                    ! Distance from the new sphere boundary point
                    d = distance_to_closest_wall(icell, x, y, z)
                    if (d <= 0.0_dp) exit

                    ! Live update of opacities for the next MRW step
                    call compute_MRW_opacities(id, icell, chi_trans_cell, kappa_abs_ref)
                 enddo

                 if (lmrw_done) then
                    ! Resample exit wavelength from LTE emission at local updated dust temperature
                    rand = sprng(stream(id)) ; rand2 = sprng(stream(id))
                    call im_reemission_LTE(id, icell, p_icell, rand, rand2, lambda)
                    p_lambda = merge(lambda, 1, l_p_lambda_is_lambda)

                    ! Thermal dust emission is unpolarized
                    Stokes(2) = 0.0_dp
                    Stokes(3) = 0.0_dp
                    Stokes(4) = 0.0_dp

                    ! Reset interaction flags and in-cell counter
                    flag_star = .false.
                    flag_direct_star = .false.
                    flag_scatt = .false.
                    flag_ISM = .false.
                    n_iteractions_in_cell = 0
                 endif
              endif
           endif
        endif
     endif

     ! Flight length, drawn after a possible walk (one draw per iteration), in double precision:
     ! sprng returns a double in [0,1), which a single-precision variable rounds to 1.0 for 3e-8
     ! of the draws (>= 1 - 2**-25); the packet then had tau = 1e30 and left the grid in a
     ! straight line through any optical depth
     rand_tau = sprng(stream(id))
     tau = real(-log(1.0_dp - rand_tau))

     ! now that MRW is done, we perform the normal propagation
     icell_old = icell
     call physical_length(id,pkt,tau,dvol,flag_sortie)
     if (lvariable_dust) p_icell = icell
     if (icell == icell_old) then
        n_iteractions_in_cell = n_iteractions_in_cell + 1
        !write(*,*) "icell=", icell, n_iteractions_in_cell
     else
        n_iteractions_in_cell = 0
     endif

     if (flag_sortie) return ! Photon life finished

!     if ((icell>n_cells).and.(.not.flag_sortie)) then
!        write(*,*) "*********************"
!        write(*,*) "PB cell", icell, id, x,y,z,u,v,w
!        write(*,*) flag_star,flag_direct_star,tau,dvol,flag_sortie
!        write(*,*) "*********************"
!     endif

     ! Otherwise the photon life continues : il y a interaction
     ! Scattering or absorption
     flag_direct_star = .false.
     if (lmono) then   ! Forced scattering: multiply packet energy by albedo
        ! dark zone test
        if (l_dark_zone(icell)) then ! skip the photon
           lpacket_alive = .false.
           return
        endif

        ! Multiply by albedo
        Stokes(:)=Stokes(:)*tab_albedo_pos(p_icell,lambda)
        if (Stokes(1) < tiny_real_x1e6)then ! skip the photon
           lpacket_alive = .false.
           return
        endif

        ! Diffusion forcee: rand < albedo
        rand = -1.0
     else ! Choose absorption or scattering
        rand = sprng(stream(id))
     endif ! lmono


     if (rand < tab_albedo_pos(p_icell,lambda)) then ! Scatttering event
        flag_scatt=.true.
        flag_direct_star = .false.

        if (lscattering_method1) then ! method 1: choice of scattering grain
           rand = sprng(stream(id))
           igrain = select_scattering_grain(lambda,p_icell, rand) ! ok, not too bad, not much smaller

           rand = sprng(stream(id))
           rand2 = sprng(stream(id))
           if (lmethod_aniso1) then ! Mie phase function
              call angle_diff_theta(lambda,igrain,rand,rand2,itheta,cospsi)
              rand = sprng(stream(id))
              !  call angle_diff_phi(l,Stokes(1),Stokes(2),Stokes(3),itheta,rand,phi)
              PHI = PI * ( 2.0 * rand - 1.0 )
              ! propagation direction after scattering
              call cdapres(cospsi, phi, u, v, w, u1, v1, w1)
              if (lsepar_pola) then
                 call get_Mueller_matrix_per_grain(lambda,itheta,rand2,igrain, M)
                 call update_Stokes(Stokes,u,v,w,u1,v1,w1,M)
              endif
           else ! HG phase function
              call hg(tab_g(igrain,lambda),rand, itheta, COSPSI) !HG
              if (lisotropic) then ! Isotropic scattering
                 itheta=1
                 cospsi=2.0*rand-1.0
              endif
              rand = sprng(stream(id))
              !  call angle_diff_phi(l,Stokes(1),Stokes(2),Stokes(3),itheta,rand,phi)
              PHI = PI * ( 2.0 * rand - 1.0 )
              ! propagation direction after scattering
              call cdapres(cospsi, phi, u, v, w, u1, v1, w1)
           endif

        else ! method 2: scattering on the grain population
           rand = sprng(stream(id))
           rand2= sprng(stream(id))
           if (lmethod_aniso1) then ! Mie phase function
              call angle_diff_theta_pos(p_lambda,p_icell, rand, rand2, itheta, cospsi)
              if (lisotropic) then ! Isotropic scattering
                 itheta=1
                 cospsi=2.0*rand-1.0
              endif
              rand = sprng(stream(id))
              ! call angle_diff_phi(l,Stokes(1),Stokes(2),Stokes(3),itheta,rand,phi)
              PHI = PI * ( 2.0 * rand - 1.0 )
              ! propagation direction after scattering
              call cdapres(cospsi, phi, u, v, w, u1, v1, w1)
              if (lsepar_pola) then
                 call get_Mueller_matrix_per_cell(p_lambda,itheta,rand2,p_icell, M)
                 call update_Stokes(Stokes,u,v,w,u1,v1,w1,M)
	      endif
           else ! HG phase function
              call hg(tab_g_pos(p_icell,lambda),rand, itheta, cospsi) !HG
              if (lisotropic)  then ! Isotropic scattering
                 itheta=1
                 cospsi=2.0*rand-1.0
              endif
              rand = sprng(stream(id))
              ! call angle_diff_phi(l,STOKES(1),STOKES(2),STOKES(3),itheta,rand,phi)
              phi = pi * ( 2.0 * rand - 1.0 )
              ! propagation direction after scattering
              call cdapres(cospsi, phi, u, v, w, u1, v1, w1)
           endif
        endif

        ! Flight direction update
        u = u1 ; v = v1 ; w = w1

     else ! Absorption + eventual re-emission

        if ((.not.lmono).and.lnRE) then
           ! energy fraction absorbed by non-equilibrium grains
           E_abs_nRE_id(id) = E_abs_nRE_id(id) + Stokes(1) * (1.0_dp - proba_abs_RE(icell,lambda))
           ! Multiply by probability of absorption by grain in radiative equilibrium
           Stokes = Stokes * proba_abs_RE(icell,lambda)

           if (Stokes(1) < tiny_real)  then ! skip the photon
              lpacket_alive = .false.
              return
           endif
        endif ! lnRE

        flag_star=.false.
        flag_scatt=.false.
        flag_direct_star = .false.
        flag_ISM=.false.

        ! Wavelength choice
        if (lonly_LTE) then
           rand = sprng(stream(id)) ; rand2 = sprng(stream(id))
           call im_reemission_LTE(id,icell,p_icell,rand,rand2,lambda)
        else if (lonly_NLTE) then
           rand = sprng(stream(id)) ; rand2 = sprng(stream(id))
           call im_reemission_NLTE(id,icell,p_icell,rand,rand2,lambda)
        else
           ! We need to select which type of dust grain will re-emit
           rand = sprng(stream(id))
           if (rand <= Proba_abs_RE_LTE(icell,lambda)) then
              ! Case RE - LTE
              rand = sprng(stream(id)) ; rand2 = sprng(stream(id))
              call im_reemission_LTE(id,icell,p_icell,rand,rand2,lambda)
           else if (rand <= Proba_abs_RE_LTE_p_nLTE(icell,lambda)) then
              ! Case RE - nLTE
              rand = sprng(stream(id)) ; rand2 = sprng(stream(id))
              call im_reemission_NLTE(id,icell,p_icell,rand,rand2,lambda)
           else
              ! Case nRE - qRE
              rand = sprng(stream(id)) ; rand2 = sprng(stream(id))
              call im_reemission_qRE(id,icell,p_icell,rand,rand2,lambda)
           endif
        endif ! only_LTE
        p_lambda = merge(lambda, 1, l_p_lambda_is_lambda)

        ! New packet direction: isotropic emission
        call random_isotropic_direction(id, u, v, w)

        ! Dust emission is unpolarised, resetimg Stokes vector
        Stokes(2)=0.0 ; Stokes(3)=0.0 ; Stokes(4)=0.0
     endif ! tab_albedo_pos

  enddo infinie

  end associate

  write(*,*) "BUG propagate_packet"
  return

end subroutine propagate_packet

!***********************************************************

subroutine dust_map(lambda,ibin,iaz)
  ! Creation of the dust emission map
  ! by ray-tracing in a given direction
  ! C. Pinte
  ! 24/01/08

  implicit none

#include "sprng_f.h"

  integer, intent(in) :: lambda, ibin, iaz
  real(kind=dp) :: u,v,w

  real(kind=dp), dimension(3) :: uvw, x_plan_image, x, y_plan_image, center, dx, dy, Icorner
  real(kind=dp), dimension(3,nb_proc) :: pixelcorner

  real(kind=dp) :: taille_pix, l, x0, y0, z0
  integer :: i,j, k, id, npix_x_max, n_iter_max, n_iter_min, ri_RT, phi_RT, ech_method


  integer, parameter :: n_rad_RT = 128, n_phi_RT = 30  ! OK, it works with n_rad_RT = 1000
  real(kind=dp), dimension(n_rad_RT) :: tab_r
  real(kind=dp) :: rmin_RT, rmax_RT, fact_r, r, phi, fact_A, cst_phi
  logical :: lresolved
  logical, dimension(:,:), allocatable :: lheavy
  integer, dimension(:), allocatable :: ih, jh
  real(kind=dp), dimension(:,:), allocatable :: I_heavy

  ! Viewing direction for ray-tracing
  u = tab_u_RT(ibin,iaz) ;  v = tab_v_RT(ibin,iaz) ;  w = tab_w_RT(ibin) ;
  uvw = (/u,v,w/)

  ! Definition of image plane basis vectors in the universal frame

  ! Image x-vector without PA : il est dans le plan (x,y) et orthogonal a uvw
  x = (/cos(tab_RT_az(iaz) * deg_to_rad), sin(tab_RT_az(iaz) * deg_to_rad),0._dp/)

  ! Image x-vector with PA
  if (abs(ang_disque) > tiny_real) then
     ! Todo: can be simpler because rotation axis is perpendicular to x
     x_plan_image = rotation_3d(uvw, ang_disque, x)
  else
     x_plan_image = x
  endif

  ! Image y-vector with PA: orthogonal to x_plan_image and uvw
  y_plan_image = -cross_product(x_plan_image, uvw)


  if (lmono0) then
     write(*,*) "Ray-tracing ..."
     write(*,*) "i=", tab_RT_incl(ibin), "az=", tab_RT_az(iaz)
     write(*,*) "Vector to observer =", real(u),real(v),real(w)
     write(*,*) "x-image =           ", real(x_plan_image(:))
     write(*,*) "y-image =           ", real(y_plan_image(:))
  endif

  ! Initial position outside model (observer side)
  ! = image center
  l = 10.*Rmax  ! stay far away

  x0 = u * l  ;  y0 = v * l  ;  z0 = w * l
  center(1) = x0 ; center(2) = y0 ; center(3) = z0

  ! Method 1 = log sampling in r and uniform in phi
  ! Method 2 = linear sampling of pixels (square) with iteration on sub-pixels
  if (lsed) then
     ech_method = RT_sed_method
  else ! image
     ech_method = 2
  endif

  if (ech_method==1) then
     ! No sub-pixels because pixels are not square
     n_iter_min = 1
     n_iter_max = 1

     ! dx and dy are only required for stellar map here
     taille_pix = (map_size/zoom)  ! en AU
     dx(:) = 0.
     dy(:) = 0.

     i = 1
     j = 1
     lresolved = .false.

     rmin_RT = 0.01_dp * Rmin
     rmax_RT = 2.0_dp * Rmax

     tab_r(1) = rmin_RT
     fact_r = exp( (1.0_dp/(real(n_rad_RT,kind=dp) -1))*log(rmax_RT/rmin_RT) )

     do ri_RT = 2, n_rad_RT
        tab_r(ri_RT) = tab_r(ri_RT-1) * fact_r
     enddo

     fact_A = sqrt(pi * (fact_r - 1.0_dp/fact_r)  / n_phi_RT )

     if (l_sym_ima) then
        cst_phi = pi  / real(n_phi_RT,kind=dp)
     else
        cst_phi = two_pi  / real(n_phi_RT,kind=dp)
     endif

     ! Loop over sampling radii
     !$omp parallel &
     !$omp default(none) &
     !$omp private(ri_RT,id,r,taille_pix,phi_RT,phi,pixelcorner) &
     !$omp shared(tab_r,fact_A,x_plan_image,y_plan_image,center,dx,dy,u,v,w,i,j,ibin,iaz) &
     !$omp shared(n_iter_min,n_iter_max,lambda,l_sym_ima,cst_phi)
     id = 1 ! For sequential code

     !$omp do schedule(dynamic,1)
     do ri_RT=1, n_rad_RT
        !$ id = omp_get_thread_num() + 1

        r = tab_r(ri_RT)
        taille_pix =  fact_A * r ! square root of pixel area

        do phi_RT=1,n_phi_RT ! from 0 to pi
           phi = cst_phi * (real(phi_RT,kind=dp) -0.5_dp)

           pixelcorner(:,id) = center(:) + r * sin(phi) * x_plan_image + r * cos(phi) * y_plan_image ! This is actually the center because dx = dy = 0.
           ! this is of course the expensive line:
           call intensite_pixel_dust(id,ibin,iaz,n_iter_min,n_iter_max,lambda,i,j,pixelcorner(:,id),taille_pix,dx,dy,u,v,w)
        enddo !j
     enddo !i
     !$omp end do
     !$omp end parallel

     ! We need dx and dy /= 0 for star_map now
     dx(:) = x_plan_image * taille_pix
     dy(:) = y_plan_image * taille_pix
  else ! method 2: linear sampling with sub-pixels
     lresolved = .true.

     ! Vectors defining pixels (dx,dy) in the universal frame
     taille_pix = (map_size/zoom) / real(max(npix_x,npix_y),kind=dp) ! en AU
     dx(:) = x_plan_image * taille_pix
     dy(:) = y_plan_image * taille_pix

     ! Bottom-left corner of the image
     Icorner(:) = center(:) - ( 0.5 * npix_x * dx(:) +  0.5 * npix_y * dy(:))

     if (l_sym_ima) then
        npix_x_max = npix_x/2 + modulo(npix_x,2)
     else
        npix_x_max = npix_x
     endif

     n_iter_min = 2
     n_iter_max = 6

     ! Pixels refined geometrically around the stars (inner rims): up to ~1e4 rays each, split
     ! into sub-pixels computed in parallel
     allocate(lheavy(npix_x_max,npix_y))
     call heavy_pixels(ray_dust,tolerance_dust,lambda,N_type_flux,n_iter_min-1,n_iter_max-1,npix_x_max,Icorner,dx,dy, &
          -u,-v,-w,lheavy,ih,jh,I_heavy)
     ! stored in the slot of the first thread (the image is the sum over the threads), times the
     ! pixel solid angle (as in intensite_pixel_dust)
     do k = 1, size(ih)
        if (lsed) then
           Stokes_ray_tracing(lambda,ih(k),jh(k),ibin,iaz,:,1) = Stokes_ray_tracing(lambda,ih(k),jh(k),ibin,iaz,:,1) &
                + I_heavy(:,k) * (taille_pix / (distance*pc_to_AU) )**2
        else
           Stokes_ray_tracing(lambda,ih(k),jh(k),ibin,iaz,:,1) = I_heavy(:,k) * (taille_pix / (distance*pc_to_AU) )**2
        endif
     enddo
     deallocate(ih, jh, I_heavy)

     ! Loop over image pixels
     !$omp parallel &
     !$omp default(none) &
     !$omp private(i,j,id) &
     !$omp shared(Icorner,lambda,pixelcorner,dx,dy,u,v,w,taille_pix,npix_x_max,npix_y,n_iter_min,n_iter_max,ibin,iaz,lheavy)
     id =1 ! For sequential code
     !$ id = omp_get_thread_num() + 1

     ! collapse: pixels distributed one by one, their cost varies by orders of magnitude (the
     ! scheduling overhead is negligible, >= 5 rays per pixel)
     !$omp do schedule(dynamic,1) collapse(2)
     do i = 1, npix_x_max ! We only compute half the map if it is symmetric
        do j = 1,npix_y
           if (lheavy(i,j)) cycle
           ! Bottom-left corner of the pixel
           pixelcorner(:,id) = Icorner(:) + (i-1) * dx(:) + (j-1) * dy(:)
           call intensite_pixel_dust(id,ibin,iaz,n_iter_min,n_iter_max,lambda,i,j,pixelcorner(:,id),taille_pix,dx,dy,u,v,w)
        enddo !j
     enddo !i
     !$omp end do
     !$omp end parallel
     deallocate(lheavy)
  endif ! method

  ! Adding stellar contribution
  call compute_stars_map(lambda, ibin, iaz, u,v,w, taille_pix,dx,dy, lresolved)

  id = 1 ! We add the map on the first cpu id
  Stokes_ray_tracing(lambda,:,:,ibin,iaz,1,id) = Stokes_ray_tracing(lambda,:,:,ibin,iaz,1,id) + stars_map(:,:,1)
  if (lsepar_contrib) then
     Stokes_ray_tracing(lambda,:,:,ibin,iaz,n_Stokes+1,id) = Stokes_ray_tracing(lambda,:,:,ibin,iaz,n_Stokes+1,id) &
          + stars_map(:,:,1)
  endif
  if (lsepar_pola.and.llimb_darkening) then
     Stokes_ray_tracing(lambda,:,:,ibin,iaz,2:3,id) = Stokes_ray_tracing(lambda,:,:,ibin,iaz,2:3,id) &
          + stars_map(:,:,2:3)
  endif

  if (lmono0) write(*,*) "Done"

  return

end subroutine dust_map

!***********************************************************

subroutine compute_stars_map(lambda, ibin, iaz, u,v,w, taille_pix, dx_map, dy_map, lresolved)
  ! Make a ray-traced map of the stars
  ! Also save the projected location of the stars in the map (in arcsec)

  use utils, only : interp

  integer, intent(in) :: lambda, ibin, iaz
  real(kind=dp), intent(in) :: u,v,w, taille_pix
  real(kind=dp), dimension(3), intent(in) :: dx_map, dy_map ! normalized to taille_pix
  logical, intent(in) :: lresolved

  integer, parameter :: n_ray_star_SED = 1024

  real(kind=dp), dimension(4) :: Stokes
  real(kind=dp), dimension(3) :: dx_screen, dy_screen, vec, xyz
  real(kind=dp) :: factor, factor2, lmin, lmax, norm, x, y, z, argmt, srw02, tau_avg
  real(kind=dp) :: delta, norm_screen2, offset_x, offset_y, fx, fy
  real :: cos_thet, rand, rand2, tau, pix_size, LimbDarkening, Pola_LimbDarkening, P, phi, factor_pix
  integer, dimension(n_stars) :: n_ray_star
  integer :: id, icell, iray, istar, i,j, x_center, y_center, alloc_status
  logical :: in_map, lpola, is_in_image

  integer, parameter :: nx_screen = 10
  real(kind=dp), dimension(-nx_screen:nx_screen,-nx_screen:nx_screen) :: tau_screen

  ! ToDo : this is not optimum as there can be many pixels & most of them do not contain a star
  ! allacatable array as it can be big and not fit in stack memory
  real, dimension(:,:,:), allocatable :: map_1star, Q_1star, U_1star

  stars_map(:,:,:) = 0.0
  if (n_stars < 1) return

  factor_pix = 1.0 / (taille_pix*distance)

  alloc_status = 0
  allocate(map_1star(npix_x,npix_y,nb_proc),stat=alloc_status)
  map_1star = 0.0

  alloc_status = 0

  lpola = .false.
  if (lsepar_pola.and.llimb_darkening) then
     lpola = .true.
     allocate(Q_1star(npix_x,npix_y,nb_proc),U_1star(npix_x,npix_y,nb_proc),stat=alloc_status)
     Q_1star = 0.0 ; U_1star = 0.0
  endif

  if (alloc_status/=0) call error("Allocation error in compute_stars_map")

  x_center = npix_x/2 + 1
  y_center = npix_y/2 + 1

  ! Energy: lambda.F_lambda [W.m-2] = pi B_lambda (R/d)^2 lambda, with
  ! E_stars = 4 pi R[AU]^2 / ((exp(hc/lambda kT)-1) lambda[m]^5) (stars.f90):
  ! lambda.F_lambda = E_stars * lambda[m] * (h c^2 / 2) / d[AU]^2
  ! (the constant was approximated by 1.35e-12 / AU_to_Rsun^2, i.e. 2 % too low)
  factor = E_stars(lambda) * tab_lambda(lambda) * 1.0e-6 &
       * 0.5_dp * hp * c_light**2 / (distance*pc_to_AU)**2

  ! Test if star is resolved
  n_ray_star(:) = max(n_ray_star_SED / n_stars,1)

  if (lresolved) then
     pix_size = map_size/zoom / max(npix_x,npix_y)
     do istar=1, n_stars
        if (2*star(istar)%r > pix_size) then
           ! on average 100 rays per pixels
           n_ray_star(istar) = max(100 * int(4*pi*(star(istar)%r/pix_size)**2), n_ray_star_SED)
           if (istar==1) write(*,*) ""
           write(*,*) "Star #",istar,"is resolved, using",n_ray_star(istar),"rays for the stellar disk"
        endif
     enddo
  endif

  do istar=1, n_stars
     ! if (star(istar)%icell == 0) cycle ! star is not in the grid ! We don't need to skip those stars anymore

     ! Compute optical depth screen in front of the star at limited resolution, e.g. 10x10
     delta = star(istar)%r / nx_screen
     norm_screen2 = 1./delta**2

     dx_screen(:) = delta * dx_map(:)/norm2(dx_map(:))
     dy_screen(:) = delta * dy_map(:)/norm2(dy_map(:))

     ! One independent ray per point of the screen, in parallel: it was serial, about 0.9 s per star and
     ! view for a Phantom dump (441 rays through the Voronoi mesh), the floor of the image and line
     ! ray tracing beyond ~16 threads (review X113)
     !$omp parallel do schedule(dynamic,1) collapse(2) default(none) &
     !$omp shared(istar,star,dx_screen,dy_screen,lambda,u,v,w,tau_screen,index_cell) &
     !$omp private(i,j,id,x,y,z,icell,Stokes,tau,lmin,lmax)
     do j=-nx_screen, nx_screen
        do i=-nx_screen, nx_screen
           id = 1
           !$ id = omp_get_thread_num() + 1
           x = star(istar)%x + dx_screen(1) * i +  dy_screen(1) * j
           y = star(istar)%y + dx_screen(2) * i +  dy_screen(2) * j
           z = star(istar)%z + dx_screen(3) * i +  dy_screen(3) * j

           icell = star(istar)%icell
           call index_cell(x,y,z, icell)

           Stokes = 0.0_dp
           call optical_length_tot(id,lambda,Stokes,icell,x,y,z,u,v,w,tau,lmin,lmax)

           tau_screen(i,j) = tau
        enddo ! j
     enddo ! i
     !$omp end parallel do

     map_1star(:,:,:) = 0.0
     if (lpola) then
        Q_1star(:,:,:) = 0.0
        U_1star(:,:,:) = 0.0
     endif

     norm = 0.0_dp
     tau_avg = 0.0_dp

     ! star ponctuelle
     !  x0=0.0_dp ;  y0= 0.0_dp ; z0= 0.0_dp
     !  Stokes = 0.0_dp
     !  call optical_length_tot(1,lambda,Stokes,i,j,x0,y0,z0,u,v,w,tau,lmin,lmax)
     !  Flux_etoile =  exp(-tau)
     !  write(*,*)  "F0", Flux_etoile

     ! star non ponctuelle
     !$omp parallel &
     !$omp default(none) &
     !$omp shared(stream,istar,n_ray_star,llimb_darkening,limb_darkening,mu_limb_darkening,lsepar_pola) &
     !$omp shared(pola_limb_darkening,lambda,u,v,w,tab_RT_az,lsed,star,l3D,RT_sed_method,lpola,lmono0) &
     !$omp shared(x_center,y_center,taille_pix,dx_map,dy_map,nb_proc,map_1star,Q_1star,U_1star,lresolved) &
     !$omp shared(tau_screen,dx_screen,dy_screen,norm_screen2) &
     !$omp private(id,i,j,iray,rand,rand2,x,y,z,srw02,argmt,cos_thet,LimbDarkening,Stokes,fx,fy,offset_x,offset_y,vec) &
     !$omp private(Pola_LimbDarkening,icell,tau,lmin,lmax,in_map,P,phi,is_in_image) &
     !$omp reduction(+:norm,tau_avg)
     in_map = .true. ! for SED
     LimbDarkening = 1.0

     id = 1 ! For sequential code
     !$ id = omp_get_thread_num() + 1

     !$omp do schedule(static,n_ray_star(istar)/nb_proc)
     do iray=1,n_ray_star(istar)
        ! Random position on the stellar Disk
        rand  = sprng(stream(id))
        rand2 = sprng(stream(id))

        ! Random starting position on a sphere of radius 1
        z = 2.0_dp * rand - 1.0_dp
        srw02 = sqrt(1.0-z*z)
        argmt = pi*(2.0_dp*rand2-1.0_dp)
        x = srw02 * cos(argmt)
        y = srw02 * sin(argmt)

        cos_thet = abs(x*u + y*v + z*w) ;

        if (llimb_darkening) then
           LimbDarkening = interp(limb_darkening, mu_limb_darkening, cos_thet)
           if (lsepar_pola) then
              Pola_LimbDarkening = interp(pola_limb_darkening, mu_limb_darkening, cos_thet)
           endif
        endif

        ! Random starting position on a sphere of radius r_star
        vec = (/x,y,z/) * star(istar)%r ! offset vector from center of star
        x = star(istar)%x + vec(1)
        y = star(istar)%y + vec(2)
        z = star(istar)%z + vec(3)

        ! Compute exact optical depth for each point
        !icell = star(istar)%icell
        !Stokes = 0.0_dp
        !call optical_length_tot(id,lambda,Stokes,icell,x,y,z,u,v,w,tau,lmin,lmax)

        ! Todo : we need to add a test to check if that ray will intersect another star


        ! Interpolation of optical depth : bilinear interpolation on the precomputed screen
        ! offset in in # of screen pixels (dx_screen is propto delta, so there is a delta**2 normlization)
        is_in_image = .true.
        offset_x = dot_product(vec,dx_screen) * norm_screen2 ; i = floor(offset_x) ; fx = offset_x - i
        if ((i < -nx_screen).or.(i >= nx_screen)) is_in_image = .false.

        offset_y = dot_product(vec,dy_screen) * norm_screen2 ; j = floor(offset_y) ; fy = offset_y - j
        if ((j < -nx_screen).or.(j >= nx_screen)) is_in_image = .false.

        if (is_in_image) then
           tau =  tau_screen(i,j)     * (1-fx) * (1-fy) &
                + tau_screen(i+1,j)   * fx * (1-fy) &
                + tau_screen(i,j+1)   * (1-fx) * fy &
                + tau_screen(i+1,j+1) * fx * fy
        else
           tau = 0.0_dp
        endif


        ! Average optical depth to the star
        if (lmono0) tau_avg = tau_avg + tau

        ! Coordonnees pixel
        if (lresolved) then
           call find_pixel(x,y,z, taille_pix, dx_map, dy_map, i,j,in_map)
        else
           i=1 ; j=1
        endif

        if (in_map) then
           map_1star(i,j,id) = map_1star(i,j,id) + exp(-tau) * cos_thet * LimbDarkening
           if (lpola) then ! Average polarisation in the pixel
              P = exp(-tau) * cos_thet * LimbDarkening * Pola_LimbDarkening

              ! Todo : this is temporary, only works for a star centered
              ! to be fixed : phi needs to be calculated properly
              phi = atan2((j-y_center)*1.0,(i-x_center)*1.0)

              Q_1star(i,j,id) = Q_1star(i,j,id) + P * cos(2*phi)
              U_1star(i,j,id) = U_1star(i,j,id) + P * sin(2*phi)
           endif
        endif
        norm = norm + cos_thet * LimbDarkening
     enddo ! iray
     !$omp end do
     !$omp end parallel

     ! Normalizing map and adding all the stars
     factor2 =  (factor * prob_E_star(lambda,istar)) / norm

     do id=1, nb_proc
        stars_map(:,:,1) = stars_map(:,:,1) + map_1star(:,:,id) * factor2
     enddo

     if (lpola) then
        ! Normalizing maps and adding all the stars
        stars_map(:,:,2) = stars_map(:,:,2) + sum(Q_1star(:,:,:),dim=3) * factor2
        stars_map(:,:,3) = stars_map(:,:,3) + sum(U_1star(:,:,:),dim=3) * factor2
     endif

     if (lmono0) then
        tau_avg = tau_avg/n_ray_star(istar)
        write(*,fmt='(" Optical depth from star #", i2, " is ", E12.5)') istar, tau_avg
     endif


     !---  Projected position of centres of each star
     xyz(1) = star(istar)%x ; xyz(2) = star(istar)%y ; xyz(3) = star(istar)%z

     ! Offset from map center in arcsec
     star_position(istar,ibin,iaz,1) = - dot_product(xyz, dx_map) * factor_pix ! RA negative axis
     star_position(istar,ibin,iaz,2) = dot_product(xyz, dy_map) * factor_pix

     ! Radial velocities
     star_vr(istar,ibin,iaz) = star(istar)%vx * u + star(istar)%vy * v + star(istar)%vz * w

  enddo ! n_stars

  deallocate(map_1star)
  if (lpola) deallocate(Q_1star, U_1star)

  return

end subroutine compute_stars_map

!***********************************************************

subroutine find_pixel(x,y,z,taille_pix, dx_map,dy_map, i, j, in_map)

  real(kind=dp), intent(in) :: x,y,z, taille_pix
  real(kind=dp), dimension(3), intent(in) :: dx_map, dy_map ! normalized to taille_pix
  integer, intent(out) :: i,j
  logical, intent(out) :: in_map

  real(kind=dp), dimension(3) :: xyz
  real(kind=dp) :: x_map, y_map, factor

  xyz(1) = x ; xyz(2) = y ; xyz(3) = z

  factor = 1.0 / taille_pix**2 ! dx_map length is taille_pix and we want the p[rojection in unit of taille_pix

  ! Offset from map center in units of pixel size
  x_map = dot_product(xyz, dx_map) * factor !/ taille_pix**2
  y_map = dot_product(xyz, dy_map) * factor !/ taille_pix**2

  if (modulo(npix_x,2) == 1) then
     i = nint(x_map) + npix_x/2 + 1
  else
     i = nint(x_map + 0.5) + npix_x/2
  endif
  if (modulo(npix_y,2) == 1) then
     j = nint(y_map) + npix_y/2 + 1
  else
     j = nint(y_map + 0.5) + npix_y/2
  endif

  if ((i<1).or.(i>npix_x).or.(j<1).or.(j>npix_y)) then
     in_map = .false.
  else
     in_map = .true.
  endif

  return

end subroutine find_pixel

!***********************************************************

subroutine intensite_pixel_dust(id,ibin,iaz,n_iter_min,n_iter_max,lambda,ipix,jpix,pixelcorner,pixelsize,dx,dy,u,v,w)
  ! Intensity of a square pixel of arbitrary size, position and orientation, by ray tracing
  ! (u,v,w) points towards the observer
  ! Unit: W.m-2: nu.F_nu
  ! Adaptive sub-pixels, see quadtree_pixel; tolerance on the total intensity (tolerance_dust)
  ! n_iter_max = 1: single ray at pixelcorner (log-polar sampling of the SED, dx = dy = 0)

  implicit none

  integer, intent(in) :: lambda, ibin, iaz,ipix,jpix,id, n_iter_min, n_iter_max
  real(kind=dp), dimension(3), intent(in) :: pixelcorner,dx,dy
  real(kind=dp), intent(in) :: pixelsize,u,v,w

  real(kind=dp), dimension(N_type_flux) :: Stokes

  ! Ray tracing: propagating in the other direction
  if (n_iter_max <= 1) then
     call ray_dust(id,lambda,pixelcorner,-u,-v,-w,Stokes)
  else
     call quadtree_pixel(id,ray_dust,tolerance_dust,lambda,pixelcorner,dx,dy,-u,-v,-w, &
          n_iter_min-1,n_iter_max-1,Stokes)
  endif

  ! Take pixel surface into account (in sr)
  Stokes = Stokes * (pixelsize / (distance*pc_to_AU) )**2

  if (lsed) then
     ! Implicit summation over pixels
     Stokes_ray_tracing(lambda,ipix,jpix,ibin,iaz,:,id) = Stokes_ray_tracing(lambda,ipix,jpix,ibin,iaz,:,id) + Stokes(:)
  else
     Stokes_ray_tracing(lambda,ipix,jpix,ibin,iaz,:,id) = Stokes(:)
  endif

  return

end subroutine intensite_pixel_dust

!***********************************************************

subroutine ray_dust(id,lambda,pos,u0,v0,w0,Stokes)
  ! Specific intensity (all Stokes parameters and contributions) of the ray arriving at pos
  ! (outside the grid, on the observer side), propagating backwards along (u0,v0,w0)

  integer, intent(in) :: id, lambda
  real(kind=dp), dimension(3), intent(in) :: pos
  real(kind=dp), intent(in) :: u0,v0,w0
  real(kind=dp), dimension(:), intent(out) :: Stokes

  real(kind=dp) :: x0,y0,z0
  integer :: icell
  logical :: lintersect

  Stokes(:) = 0.0_dp
  x0 = pos(1) ; y0 = pos(2) ; z0 = pos(3)
  call move_to_grid(id, x0,y0,z0,u0,v0,w0, icell,lintersect)
  if (lintersect) Stokes(:) = integ_ray_dust(lambda,icell,x0,y0,z0,u0,v0,w0)

end subroutine ray_dust

!***********************************************************

subroutine tolerance_dust(lambda,Stokes_mean,tol)
  ! Tolerance of the sub-pixels of a pixel of mean intensity Stokes_mean (see refine_subpixel):
  ! precision x total intensity, the other Stokes parameters and contributions are not tested

  integer, intent(in) :: lambda
  real(kind=dp), dimension(:), intent(in) :: Stokes_mean
  real(kind=dp), dimension(:), intent(out) :: tol

  tol(:) = tol_ignore
  tol(1) = subpixel_precision * abs(Stokes_mean(1))

end subroutine tolerance_dust

!***********************************************************

subroutine quadtree_pixel(id,ray,tolerance,ictx,pixelcorner,dx,dy,u0,v0,w0,level_min,level_max,I_pix)
  ! Mean intensity of a square pixel (corner pixelcorner, edge vectors dx, dy), adaptive quadtree
  ! sampling, rays propagating backwards along (u0,v0,w0). Common to the dust and line images:
  ! ray(id,ictx,pos,u0,v0,w0,I) gives the intensities (any number) of a ray, tolerance(ictx,
  ! I_mean,tol) the tolerance on each of them for a pixel of mean intensities I_mean, ictx being
  ! passed to both (wavelength or molecule index).
  ! Each sub-pixel is split into 4 independently
  !  - when it is larger than f_geo * max(d_proj, Rmin), d_proj being the distance of the sub-pixel to
  !    the grid centre projected on the sky: a ray passing at d_proj from the centre meets no dust
  !    closer to it than d_proj, and the structures of the disc (scale height, inner rim) scale with
  !    the distance to the centre. This resolves small inner rims in large pixels, which a flux
  !    criterion alone can miss entirely (up to levels_geo_max). Cylindrical and spherical grids only
  !  - or when the mean of its 4 children differs from its central ray by more than the tolerance
  !    of the pixel x 2^level, from level level_min to level_max. A sub-pixel covers 4^-level of the
  !    pixel and an edge crosses ~2^level of them: the error on the pixel stays within the
  !    tolerance, as with a uniform 2^k x 2^k refinement, but only the sub-pixels that are not
  !    converged are refined. level_max = 0: geometric criterion only

  integer, intent(in) :: id, ictx, level_min, level_max
  procedure(ray_function) :: ray
  procedure(tolerance_function) :: tolerance
  real(kind=dp), dimension(3), intent(in) :: pixelcorner, dx, dy
  real(kind=dp), intent(in) :: u0,v0,w0
  real(kind=dp), dimension(:), intent(out) :: I_pix

  real(kind=dp), dimension(:), allocatable :: I_c, tol ! on the heap: line maps can have many intensities
  real(kind=dp), dimension(3) :: center

  allocate(I_c(size(I_pix)), tol(size(I_pix)))
  center(:) = pixelcorner(:) + 0.5_dp * (dx(:) + dy(:))
  call ray(id,ictx,center,u0,v0,w0,I_c)
  tol(:) = -1.0_dp ! set from the 4 children of the pixel
  call refine_subpixel(id,ray,tolerance,ictx,center,dx,dy,sqrt(sum(dx(:)**2)),u0,v0,w0,0,level_min,level_max, &
       tol,I_c,I_pix)

end subroutine quadtree_pixel

!***********************************************************

recursive subroutine refine_subpixel(id,ray,tolerance,ictx,center,sdx,sdy,side,u0,v0,w0,level,level_min,level_max, &
     tol_in,I_c,I_sub)
  ! Mean intensities of the sub-pixel of centre center, edge vectors sdx, sdy (length side) at
  ! depth level of the quadtree, given the intensities I_c of its central ray (see quadtree_pixel).
  ! tol_in: tolerances on the intensities of the sub-pixel, tolerance of the whole pixel x 2^level
  ! (the error of the pixel stays within the tolerance, and dark sub-pixels of a bright pixel are
  ! not refined for nothing); < 0 for the pixel itself (level 0): set from the mean of its 4
  ! children

  integer, intent(in) :: id, ictx, level, level_min, level_max
  procedure(ray_function) :: ray
  procedure(tolerance_function) :: tolerance
  real(kind=dp), dimension(3), intent(in) :: center, sdx, sdy
  real(kind=dp), intent(in) :: side, u0,v0,w0
  real(kind=dp), dimension(:), intent(in) :: tol_in, I_c
  real(kind=dp), dimension(:), intent(out) :: I_sub

  real(kind=dp), dimension(:,:), allocatable :: I_child
  real(kind=dp), dimension(:), allocatable :: I_mean, I_tmp, tol
  real(kind=dp), dimension(3,4) :: child_center
  integer :: k, n
  logical :: lgeo

  lgeo = geometric_refinement(center,side,u0,v0,w0,level)

  if ((.not.lgeo) .and. (level >= level_max)) then
     I_sub(:) = I_c(:)
     return
  endif

  ! Children: centres of the 4 quarters (allocatable: line images can have many intensities)
  n = size(I_c)
  allocate(I_child(n,4), I_mean(n), I_tmp(n), tol(n))
  do k=1,4
     child_center(:,k) = center(:) + (merge(-0.25_dp, 0.25_dp, k <= 2)) * sdx(:) &
          + (merge(-0.25_dp, 0.25_dp, mod(k,2) == 1)) * sdy(:)
     call ray(id,ictx,child_center(:,k),u0,v0,w0,I_child(:,k))
  enddo
  I_mean(:) = 0.25_dp * sum(I_child, dim=2)
  if (tol_in(1) < 0.0_dp) then
     call tolerance(ictx,I_mean,tol)
  else
     tol(:) = tol_in(:)
  endif

  if ((.not.lgeo) .and. (level+1 >= level_min)) then
     if (all(abs(I_mean(:) - I_c(:)) <= tol(:))) then
        I_sub(:) = I_mean(:) ! converged: mean of the 4 children
        return
     endif
  endif

  ! Recursion into each quarter, with its central ray already computed
  I_sub(:) = 0.0_dp
  do k=1,4
     call refine_subpixel(id,ray,tolerance,ictx,child_center(:,k),0.5_dp*sdx,0.5_dp*sdy,0.5_dp*side,u0,v0,w0, &
          level+1,level_min,level_max,2.0_dp*tol,I_child(:,k),I_tmp)
     I_sub(:) = I_sub(:) + 0.25_dp * I_tmp(:)
  enddo

end subroutine refine_subpixel

!***********************************************************

subroutine heavy_pixels(ray,tolerance,ictx,n,level_min,level_max,npix_x_max,Icorner,dx,dy,u0,v0,w0, &
     lheavy,ih,jh,I_heavy)
  ! Pixels of an image (square pixels, see quadtree_pixel) refined geometrically down to at least
  ! levels_split (pixels around an inner rim much smaller than a pixel, see geometric_refinement):
  ! a few pixels with up to ~1e4 rays each, which would leave the other threads idle in the pixel
  ! loop. Each is split into 4**levels_split sub-pixels, refined independently (refine_subpixel)
  ! in a parallel loop. lheavy flags these pixels for the pixel loop, which skips them; ih, jh
  ! are their indices and I_heavy(n,:) their mean intensities (n per ray).
  ! Same result as quadtree_pixel, except that the flux criterion is not tested above
  ! levels_split in these pixels (refined at least down to levels_split)

  procedure(ray_function) :: ray
  procedure(tolerance_function) :: tolerance
  integer, intent(in) :: ictx, n, level_min, level_max, npix_x_max
  real(kind=dp), dimension(3), intent(in) :: Icorner, dx, dy
  real(kind=dp), intent(in) :: u0, v0, w0
  logical, dimension(npix_x_max,npix_y), intent(out) :: lheavy
  integer, dimension(:), allocatable, intent(out) :: ih, jh
  real(kind=dp), dimension(:,:), allocatable, intent(out) :: I_heavy

  real(kind=dp), dimension(:,:), allocatable :: I_item, tol_pix
  real(kind=dp), dimension(:), allocatable :: I_c, I_mean, I_ray ! on the heap: line maps can have many intensities
  real(kind=dp), dimension(3) :: center, sdx, sdy, pos
  real(kind=dp) :: side
  integer :: i, j, n_heavy, n_sub, n_side, ih_item, it, a, b, k, id, alloc_status

  side = sqrt(sum(dx(:)**2))

  ! Heavy pixels: geometric refinement needed at least down to levels_split, i.e. for sub-pixels of
  ! level levels_split-1 at the nearest point of the pixel to the centre. Pixels needing fewer
  ! levels (e.g. around a cavity resolved by a few pixels) stay in the pixel loop
  lheavy(:,:) = .false.
  n_heavy = 0
  if (.not.lVoronoi) then
     do i = 1, npix_x_max
        do j = 1, npix_y
           center(:) = Icorner(:) + (i-0.5_dp) * dx(:) + (j-0.5_dp) * dy(:)
           lheavy(i,j) = geometric_criterion(projected_distance(center,side,u0,v0,w0), side / 2**(levels_split-1))
        enddo
     enddo
     n_heavy = count(lheavy)
  endif

  allocate(ih(n_heavy), jh(n_heavy), I_heavy(n,n_heavy), tol_pix(n,n_heavy), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error heavy_pixels')
  if (n_heavy == 0) return
  k = 0
  do i = 1, npix_x_max
     do j = 1, npix_y
        if (lheavy(i,j)) then
           k = k + 1 ; ih(k) = i ; jh(k) = j
        endif
     enddo
  enddo

  n_side = 2**levels_split
  n_sub = n_side**2
  sdx(:) = dx(:) / n_side ; sdy(:) = dy(:) / n_side
  allocate(I_item(n, n_heavy*n_sub), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error heavy_pixels')

  !$omp parallel default(none) &
  !$omp shared(n_heavy,n_sub,n_side,ih,jh,tol_pix,I_item,Icorner,dx,dy,sdx,sdy,side,u0,v0,w0) &
  !$omp shared(ictx,level_min,level_max,n) &
  !$omp private(it,ih_item,a,b,k,center,pos,I_c,I_mean,I_ray,id)
  id = 1
  !$ id = omp_get_thread_num() + 1
  allocate(I_c(n), I_mean(n), I_ray(n))

  ! Tolerance of each pixel, from the mean of the rays at the centres of its 4 quarters (as in
  ! refine_subpixel at the pixel level), only if the flux criterion is tested below levels_split
  !$omp do schedule(dynamic,1)
  do ih_item = 1, n_heavy
     if (level_max > levels_split) then
        center(:) = Icorner(:) + (ih(ih_item)-0.5_dp) * dx(:) + (jh(ih_item)-0.5_dp) * dy(:)
        I_mean(:) = 0.0_dp
        do k = 1, 4
           pos(:) = center(:) + (merge(-0.25_dp, 0.25_dp, k <= 2)) * dx(:) + (merge(-0.25_dp, 0.25_dp, mod(k,2) == 1)) * dy(:)
           call ray(id,ictx,pos,u0,v0,w0,I_ray)
           I_mean(:) = I_mean(:) + 0.25_dp * I_ray(:)
        enddo
        call tolerance(ictx,I_mean,tol_pix(:,ih_item))
        tol_pix(:,ih_item) = tol_pix(:,ih_item) * 2**levels_split
     else
        tol_pix(:,ih_item) = tol_ignore
     endif
  enddo
  !$omp end do

  !$omp do schedule(dynamic,1)
  do it = 1, n_heavy * n_sub
     ih_item = (it-1) / n_sub + 1
     k = mod(it-1, n_sub)
     a = k / n_side ; b = mod(k, n_side)
     center(:) = Icorner(:) + (ih(ih_item)-1) * dx(:) + (jh(ih_item)-1) * dy(:) &
          + (a+0.5_dp) * sdx(:) + (b+0.5_dp) * sdy(:)
     call ray(id,ictx,center,u0,v0,w0,I_c)
     call refine_subpixel(id,ray,tolerance,ictx,center,sdx,sdy,side/n_side,u0,v0,w0,levels_split,level_min,level_max, &
          tol_pix(:,ih_item),I_c,I_item(:,it))
  enddo
  !$omp end do
  deallocate(I_c, I_mean, I_ray)
  !$omp end parallel

  ! Mean over the sub-pixels
  do ih_item = 1, n_heavy
     I_heavy(:,ih_item) = sum(I_item(:,(ih_item-1)*n_sub+1:ih_item*n_sub), dim=2) / n_sub
  enddo

  deallocate(I_item, tol_pix)

end subroutine heavy_pixels

!***********************************************************

logical function geometric_refinement(center,side,u0,v0,w0,level)
  ! Geometric refinement criterion of a sub-pixel (centre center, edge length side, ray
  ! direction (u0,v0,w0)) at depth level of the quadtree, see geometric_criterion.
  ! Cylindrical and spherical grids only: the inner radii of the regions are not defined for a
  ! Voronoi mesh (cells uniform, flux criterion only)

  real(kind=dp), dimension(3), intent(in) :: center
  real(kind=dp), intent(in) :: side, u0,v0,w0
  integer, intent(in) :: level

  geometric_refinement = .false.
  if (lVoronoi .or. (level >= levels_geo_max)) return
  geometric_refinement = geometric_criterion(projected_distance(center,side,u0,v0,w0), side)

end function geometric_refinement

!***********************************************************

real(kind=dp) function projected_distance(center,side,u0,v0,w0)
  ! Distance to the grid centre, projected on the sky, of the nearest point of the sub-pixel of
  ! centre center and edge length side, for rays along (u0,v0,w0). The component along the ray is
  ! subtracted before squaring: center is at ~10 Rmax from the origin, much larger than the
  ! inner radii

  real(kind=dp), dimension(3), intent(in) :: center
  real(kind=dp), intent(in) :: side, u0,v0,w0

  real(kind=dp) :: l

  l = center(1)*u0 + center(2)*v0 + center(3)*w0
  projected_distance = sqrt((center(1)-l*u0)**2 + (center(2)-l*v0)**2 + (center(3)-l*w0)**2)
  projected_distance = max(projected_distance - side * sqrt(0.5_dp), 0.0_dp)

end function projected_distance

!***********************************************************

logical function geometric_criterion(d_proj, side)
  ! True if a sub-pixel of edge length side, at projected distance d_proj from the grid centre,
  ! is larger than f_geo * max(d_proj, R_in) while d_proj < c_rim * R_in for the inner radius
  ! R_in of a region. A ray passing at d_proj from the centre meets no dust closer to it than
  ! d_proj: near an inner rim or a cavity wall, the pixel can contain a structure much smaller
  ! than itself that the flux criterion alone can miss. Elsewhere the flux criterion applies.
  ! The regions are centred on the grid centre, whatever the positions of the stars

  real(kind=dp), intent(in) :: d_proj, side

  integer :: i_region

  geometric_criterion = .false.
  do i_region = 1, n_regions
     if (d_proj < c_rim * regions(i_region)%Rmin) then
        if (side > f_geo * max(d_proj, regions(i_region)%Rmin)) then
           geometric_criterion = .true.
           return
        endif
     endif
  enddo

end function geometric_criterion

!***********************************************************

subroutine compute_tau_surface_map(lambda,tau,ibin,iaz)

  real, intent(in) :: tau
  integer, intent(in) :: lambda, ibin, iaz
  real(kind=dp) :: u,v,w

  real(kind=dp), dimension(3) :: uvw, x_plan_image, x, y_plan_image, center, dx, dy, Icorner
  real(kind=dp), dimension(3,nb_proc) :: pixelcenter

  integer :: i,j, id, p_lambda

  real :: ltot
  real(kind=dp) :: l, taille_pix, x0, y0, z0
  logical :: lintersect, flag_sortie

  type(photon_packet) :: pkt

  p_lambda=lambda

  ! Viewing direction for ray-tracing
  u = tab_u_RT(ibin,iaz) ;  v = tab_v_RT(ibin,iaz) ;  w = tab_w_RT(ibin) ;
  uvw = (/u,v,w/)

  ! Definition of image plane basis vectors in the universal frame

  ! Image x-vector without PA : il est dans le plan (x,y) et orthogonal a uvw
  x = (/cos(tab_RT_az(iaz) * deg_to_rad), sin(tab_RT_az(iaz) * deg_to_rad),0._dp/)

  ! Image x-vector with PA
  if (abs(ang_disque) > tiny_real) then
     ! Todo: can be simpler because rotation axis is perpendicular to x
     x_plan_image = rotation_3d(uvw, ang_disque, x)
  else
     x_plan_image = x
  endif

  ! Image y-vector with PA: orthogonal to x_plan_image and uvw
  y_plan_image = -cross_product(x_plan_image, uvw)

  ! Initial position outside model (observer side)
  ! = image center
  l = 10.*Rmax  ! stay far away

  x0 = u * l  ;  y0 = v * l  ;  z0 = w * l
  center(1) = x0 ; center(2) = y0 ; center(3) = z0


  ! Vectors defining pixels (dx,dy) in the universal frame
  taille_pix = (map_size/zoom) / real(max(npix_x,npix_y),kind=dp) ! en AU
  dx(:) = x_plan_image * taille_pix
  dy(:) = y_plan_image * taille_pix

  ! Bottom-left corner of the image
  Icorner(:) = center(:) - ( 0.5 * npix_x * dx(:) +  0.5 * npix_y * dy(:))

  ! Loop over image pixels
  !$omp parallel &
  !$omp default(none) &
  !$omp private(i,j,id,pkt,lintersect,ltot,flag_sortie) &
  !$omp shared(tau,Icorner,lambda,P_lambda,pixelcenter,dx,dy,u,v,w) &
  !$omp shared(taille_pix,npix_x,npix_y,ibin,iaz,tau_surface_map,move_to_grid)
  id = 1 ! For sequential code

  !$omp do schedule(dynamic,1)
  do i = 1, npix_x
     !$ id = omp_get_thread_num() + 1
     do j = 1,npix_y
        ! Bottom-left corner of the pixel
        pixelcenter(:,id) = Icorner(:) + (i-0.5_dp) * dx(:) + (j-0.5_dp) * dy(:)

        ! Stokes = 0: physical_length stores the radiation field along the path, and a non-zero
        ! energy would add a spurious source to the scattered-light images (X135)
        pkt = photon_packet(x = pixelcenter(1,id), y = pixelcenter(2,id), z = pixelcenter(3,id), &
             u = -u, v = -v, w = -w, & ! Ray tracing: propagating in the other direction
             Stokes = 0.0_dp, lambda = lambda, p_lambda = p_lambda)

        ! Go to the grid edge: reverse propagation
        call move_to_grid(id, pkt%x,pkt%y,pkt%z,pkt%u,pkt%v,pkt%w, pkt%icell,lintersect)

        if (lintersect) then ! If hitting the grid, potentially have flux
           call physical_length(id,pkt,tau,ltot,flag_sortie)
           if (flag_sortie) then ! We do not reach the surface tau=1
              tau_surface_map(i,j,ibin,iaz,:,id) = 0.0
           else
              tau_surface_map(i,j,ibin,iaz,1,id) = pkt%x
              tau_surface_map(i,j,ibin,iaz,2,id) = pkt%y
              tau_surface_map(i,j,ibin,iaz,3,id) = pkt%z
           endif
        else ! We do not reach the disk
           tau_surface_map(i,j,ibin,iaz,:,id) = 0.0
        endif

     enddo !j
  enddo !i
  !$omp end do
  !$omp end parallel

  return

end subroutine compute_tau_surface_map

!***********************************************************

subroutine compute_tau_map(lambda,ibin,iaz)

  integer, intent(in) :: lambda, ibin, iaz
  real(kind=dp) :: u,v,w

  real(kind=dp), dimension(3) :: uvw, x_plan_image, x, y_plan_image, center, dx, dy, Icorner
  real(kind=dp), dimension(3,nb_proc) :: pixelcenter

  integer :: i,j, id, p_lambda, icell

  real(kind=dp) :: lmin, lmax
  real :: tau
  real(kind=dp) :: l, taille_pix, x0, y0, z0, u0, v0, w0
  logical :: lintersect, flag_star, flag_direct_star, flag_sortie, lpacket_alive

  real(kind=dp), dimension(4) :: Stokes

  p_lambda=lambda
  Stokes(1) = 1 ; Stokes(2:4) = 0.

  ! Viewing direction for ray-tracing
  u = tab_u_RT(ibin,iaz) ;  v = tab_v_RT(ibin,iaz) ;  w = tab_w_RT(ibin) ;
  uvw = (/u,v,w/)

  ! Definition of image plane basis vectors in the universal frame

  ! Image x-vector without PA : il est dans le plan (x,y) et orthogonal a uvw
  x = (/cos(tab_RT_az(iaz) * deg_to_rad), sin(tab_RT_az(iaz) * deg_to_rad),0._dp/)

  ! Image x-vector with PA
  if (abs(ang_disque) > tiny_real) then
     ! Todo: can be simpler because rotation axis is perpendicular to x
     x_plan_image = rotation_3d(uvw, ang_disque, x)
  else
     x_plan_image = x
  endif

  ! Image y-vector with PA: orthogonal to x_plan_image and uvw
  y_plan_image = -cross_product(x_plan_image, uvw)

  ! Initial position outside model (observer side)
  ! = image center
  l = 10.*Rmax  ! stay far away

  x0 = u * l  ;  y0 = v * l  ;  z0 = w * l
  center(1) = x0 ; center(2) = y0 ; center(3) = z0


  ! Vectors defining pixels (dx,dy) in the universal frame
  taille_pix = (map_size/zoom) / real(max(npix_x,npix_y),kind=dp) ! en AU
  dx(:) = x_plan_image * taille_pix
  dy(:) = y_plan_image * taille_pix

  ! Bottom-left corner of the image
  Icorner(:) = center(:) - ( 0.5 * npix_x * dx(:) +  0.5 * npix_y * dy(:))

  ! Loop over image pixels
  !$omp parallel &
  !$omp default(none) &
  !$omp private(i,j,id,Stokes,icell,lintersect,x0,y0,z0,u0,v0,w0) &
  !$omp private(flag_star,flag_direct_star,flag_sortie,lpacket_alive,tau,lmin,lmax) &
  !$omp shared(Icorner,lambda,P_lambda,pixelcenter,dx,dy,u,v,w) &
  !$omp shared(taille_pix,npix_x,npix_y,ibin,iaz,tau_map,move_to_grid)
  id = 1 ! For sequential code

  !$omp do schedule(dynamic,1)
  do i = 1, npix_x
     !$ id = omp_get_thread_num() + 1
     do j = 1,npix_y
        ! Bottom-left corner of the pixel
        pixelcenter(:,id) = Icorner(:) + (i-0.5_dp) * dx(:) + (j-0.5_dp) * dy(:)

        x0 = pixelcenter(1,id)
        y0 = pixelcenter(2,id)
        z0 = pixelcenter(3,id)

        ! Ray tracing: propagating in the other direction
        u0 = -u ; v0 = -v ; w0 = -w

        ! Go to the grid edge: reverse propagation
        call move_to_grid(id, x0,y0,z0,u0,v0,w0, icell,lintersect)

        if (lintersect) then ! If hitting the grid, potentially have flux
           call optical_length_tot(id,lambda,Stokes,icell,x0,y0,z0,u0,v0,w0,tau,lmin,lmax)
           tau_map(i,j,ibin,iaz,id) = tau
        else ! We do not reach the disk
           tau_map(i,j,ibin,iaz,id) = 0.0
        endif

     enddo !j
  enddo !i
  !$omp end do
  !$omp end parallel

  return

end subroutine compute_tau_map

end module dust_transfer
