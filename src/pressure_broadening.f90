module pressure_broadening
  ! Pressure (collisional) broadening of the molecular lines in the ray-traced maps
  ! (-pressure_broadening): Voigt profile, with the Lorentzian half width at half maximum
  !   Gamma_nu = c sum_X gamma_X(T_ref) (T_ref/T)^n_X p_X,   X = H2, He,  p_X = n_X k T
  !   Gamma_v  = c Gamma_nu / nu_0
  ! (gamma in cm^-1 atm^-1, n: HITRAN line-shape parameters, T_ref = 296 K),
  ! e.g. Yoshida et al. 2022, ApJL 937, L14, Appendix B.
  ! -pressure_broadening_lamda: width from the inelastic collision rates of the molecular file
  !   Gamma_nu = 1/(4 pi) sum_X n_X [sum_k k_X(u->k) + sum_k k_X(l->k)]
  ! (upward rates from detailed balance), at the kinetic temperature of the cell. Elastic
  ! (dephasing) collisions are not included. The He term is taken from HITRAN when the molecular
  ! file has no He rates and the line is in pressure_broadening.dat.
  ! Normalised profile: phi(v) = H(a,u) / (sqrt(pi) Delta), u = v / Delta, a = Gamma_v / Delta,
  ! with Delta the Doppler width (dv_line). The NLTE level populations keep the Gaussian profile.
  !
  ! a << 1 in discs: H(a,u) = exp(-u^2) + a L1(u) + O(a^2), L1 = (2/sqrt(pi)) (2u D(u) - 1),
  ! D the Dawson function. Both terms are common to all the transitions, so the profile is
  ! computed once per cell crossing as for the Gaussian. Where a > a_first_order for one of
  ! the ray-traced transitions, H(a,u) is evaluated exactly (Humlicek 1982) for each transition.
  !
  ! C. Pinte, 12/2026

  use parameters
  use constants
  use mcfost_env, only : dp, mol_dir
  use messages
  use utils, only : in_dir
  use grid, only : n_cells
  use density, only : gas_density
  use molecular_emission, only : transfreq, mol, nTrans_tot, dv_line, Tcin, norme_phiProf_m1, sigma2_phiProf_m1, &
       tab_abundance, lcompute_molRT, nLevels, Level_energy, stat_weight_g, iTransUpper, iTransLower, &
       nCollPart, nCollTrans, iCollUpper, iCollLower, collPartner, coll_H2, coll_pH2, coll_oH2, coll_He, &
       coll_partner_name, tau_collision, collision_partner_densities
  use voigts, only : VoigtHumlicek

  implicit none
  private

  public :: init_pressure_broadening, free_pressure_broadening, voigt_profiles, L1_voigt, dawson
  public :: lvoigt_profile, pb_index

  ! Voigt profile in use (ray tracing of the line maps only, not the NLTE iterations)
  logical :: lvoigt_profile = .false.

  real(kind=dp), parameter :: a_first_order = 0.02_dp ! error of the first-order profile ~ a^2
  real(kind=dp), parameter :: T_ref = 296.0_dp ! [K] HITRAN reference temperature
  real(kind=dp), parameter :: atm = 101325.0_dp ! [Pa]
  character(len=*), parameter :: pb_filename = "pressure_broadening.dat"

  real(kind=dp), dimension(:,:), allocatable :: pb_a ! (nTrans_raytracing, n_cells): a = Gamma_v / Delta
  real(kind=dp), dimension(:), allocatable :: pb_amax ! n_cells: max of a over the ray-traced transitions
  integer, dimension(:), allocatable :: pb_index ! nTrans_tot: position in the ray-traced list (0: none)

contains

  subroutine init_pressure_broadening(imol)
    ! Line-shape parameters of the ray-traced transitions (HITRAN file, or LAMDA collision rates
    ! with -pressure_broadening_lamda) and Voigt parameter a in each cell

    integer, intent(in) :: imol

    integer, parameter :: n_max = 10000
    real(kind=dp), dimension(n_max) :: f_file, gH2_file, nH2_file, gHe_file, nHe_file
    real(kind=dp), dimension(:), allocatable :: gH2, nexpH2, gHe, nexpHe, nu0
    real(kind=dp), dimension(nLevels) :: R_out
    logical, dimension(nLevels) :: lneeded
    real(kind=dp), dimension(nCollPart) :: n_coll
    character(len=512) :: dir, line
    integer :: ios, n, i, it, iTrans, icell, nTrans_rt, k, n_exact, iPart, iu, il
    real(kind=dp) :: n_part, n_H2, n_He, T, p_H2, p_He, Gamma_nu, Gamma_v, f, k_ul
    logical :: lhitran_file, lHe_lamda

    nTrans_rt = mol(imol)%nTrans_raytracing

    ! LAMDA widths: partners with a density in MCFOST; He from HITRAN only if absent from the file
    lHe_lamda = .false.
    if (lpressure_broadening_lamda) then
       if (count((collPartner == coll_H2) .or. (collPartner == coll_pH2) .or. (collPartner == coll_oH2) &
            .or. (collPartner == coll_He)) == 0) &
            call error("-pressure_broadening_lamda: no collision partner with a known density (H2, p-H2, o-H2, He)")
       lHe_lamda = any(collPartner == coll_He)
       write(*,*) "Pressure broadening: widths from the inelastic collision rates of the molecular file, partners:"
       do iPart=1, nCollPart
          select case(collPartner(iPart))
          case(coll_H2, coll_pH2, coll_oH2, coll_He)
             write(*,*) "  ", trim(coll_partner_name(collPartner(iPart)))
          end select
       enddo
    endif

    ! Line-shape parameters: freq [GHz], gamma_H2 [cm^-1 atm^-1], n_H2, gamma_He, n_He
    ! (required with HITRAN widths, He term only with LAMDA widths)
    n = 0
    lhitran_file = .false.
    if (.not.lHe_lamda) then
       dir = in_dir(pb_filename, mol_dir, status=ios)
       if (ios /= 0) then
          if (.not.lpressure_broadening_lamda) call error("-pressure_broadening: cannot find "//pb_filename// &
               " (line-shape parameters from HITRAN, in the current directory or in the Molecules directory)")
          write(*,*) "Pressure broadening: no "//pb_filename//", no He term"
       else
          lhitran_file = .true.
       endif
    endif
    if (lhitran_file) then
       open(unit=1, file=trim(dir)//pb_filename, status="old", iostat=ios)
       if (ios /= 0) call error("cannot open "//trim(dir)//pb_filename)
       do
          read(1,'(a)', iostat=ios) line
          if (ios /= 0) exit
          line = adjustl(line)
          if ((len_trim(line) == 0) .or. (line(1:1) == "!") .or. (line(1:1) == "#")) cycle
          n = n + 1
          if (n > n_max) call error(pb_filename//": too many lines")
          read(line,*, iostat=ios) f_file(n), gH2_file(n), nH2_file(n), gHe_file(n), nHe_file(n)
          if (ios /= 0) call error(pb_filename//": cannot read line: "//trim(line))
          if ((gH2_file(n) < 0.0_dp) .or. (gHe_file(n) < 0.0_dp)) &
               call error(pb_filename//": negative broadening parameter: "//trim(line))
       enddo
       close(unit=1)
       write(*,*) "Pressure broadening: line-shape parameters read from "//trim(dir)//pb_filename
    endif

    ! Ray-traced transitions
    allocate(gH2(nTrans_rt), nexpH2(nTrans_rt), gHe(nTrans_rt), nexpHe(nTrans_rt), nu0(nTrans_rt))
    gH2 = 0.0_dp ; nexpH2 = 0.0_dp ; gHe = 0.0_dp ; nexpHe = 0.0_dp
    if (allocated(pb_index)) deallocate(pb_index)
    allocate(pb_index(nTrans_tot))
    pb_index = 0
    do it=1, nTrans_rt
       iTrans = mol(imol)%index_trans_ray_tracing(it)
       pb_index(iTrans) = it
       nu0(it) = transfreq(iTrans)
       f = nu0(it) * 1e-9_dp
       ! closest line, within 1e-5 (a few lines of other isotopologues or vibrational states are
       ! closer than that at high J)
       k = 0
       do i=1, n
          if (abs(f_file(i) - f) < 1e-5_dp * f) then
             if (k == 0) then
                k = i
             else if (abs(f_file(i) - f) < abs(f_file(k) - f)) then
                k = i
             endif
          endif
       enddo
       if (lpressure_broadening_lamda) then
          if (lHe_lamda) then
             write(*,'(a,f12.6,a)') "  nu =", f, " GHz: He from the molecular file"
          else if (k == 0) then
             write(*,'(a,f12.6,a)') "  nu =", f, " GHz: no He term (line not in "//pb_filename//")"
          else ! HITRAN He term only
             gHe(it) = gHe_file(k) ; nexpHe(it) = nHe_file(k)
             write(*,'(a,f12.6,a,f12.6,a,2f8.4)') "  nu =", f, " GHz: He from HITRAN (line at", f_file(k), &
                  " GHz): gamma_He, n_He =", gHe(it), nexpHe(it)
          endif
       else
          if (k == 0) then
             write(*,*) "Transition at", real(f), "GHz"
             call error("-pressure_broadening: no line-shape parameters for this transition in "//pb_filename)
          endif
          gH2(it) = gH2_file(k) ; nexpH2(it) = nH2_file(k) ; gHe(it) = gHe_file(k) ; nexpHe(it) = nHe_file(k)
          write(*,'(a,f12.6,a,f12.6,a,4f8.4)') "  nu =", f, " GHz (line at", f_file(k), &
               " GHz): gamma_H2, n_H2, gamma_He, n_He =", gH2(it), nexpH2(it), gHe(it), nexpHe(it)
       endif
    enddo

    ! LAMDA widths: rates out of the levels of the ray-traced transitions only
    lneeded = .false.
    do it=1, nTrans_rt
       iTrans = mol(imol)%index_trans_ray_tracing(it)
       lneeded(iTransUpper(iTrans)) = .true. ; lneeded(iTransLower(iTrans)) = .true.
    enddo

    if (allocated(pb_a)) deallocate(pb_a, pb_amax)
    allocate(pb_a(nTrans_rt,n_cells), pb_amax(n_cells))
    pb_a = 0.0_dp ; pb_amax = 0.0_dp
    !$omp parallel do default(none) schedule(dynamic,100) &
    !$omp shared(n_cells,lcompute_molRT,tab_abundance,gas_density,Tcin,dv_line,nTrans_rt,gH2,nexpH2,gHe,nexpHe) &
    !$omp shared(nu0,pb_a,pb_amax,lpressure_broadening_lamda,nCollPart,nCollTrans,iCollUpper,iCollLower) &
    !$omp shared(Level_energy,stat_weight_g,mol,imol,iTransUpper,iTransLower,lneeded) &
    !$omp private(icell,n_part,T,n_H2,n_He,p_H2,p_He,it,Gamma_nu,Gamma_v,n_coll,R_out,iPart,i,iu,il,k_ul,iTrans)
    do icell=1, n_cells
       ! no molecule (e.g. freeze-out, photo-dissociation): a = 0, the line does not contribute
       if ((.not.lcompute_molRT(icell)) .or. (tab_abundance(icell) <= tiny_real)) cycle
       n_part = gas_density(icell)
       T = Tcin(icell)
       if ((n_part <= 0.0_dp) .or. (T <= 0.0_dp) .or. (dv_line(icell) <= 0.0)) cycle
       n_H2 = n_part / (1.0_dp + x_He) ; n_He = x_He * n_H2
       p_H2 = n_H2 * kb * T / atm ; p_He = n_He * kb * T / atm ! [atm]

       if (lpressure_broadening_lamda) then
          ! total collisional rate out of each level [s^-1]
          call collision_partner_densities(icell, n_coll)
          R_out = 0.0_dp
          do iPart=1, nCollPart
             if (n_coll(iPart) <= 0.0_dp) cycle
             do i=1, nCollTrans(iPart)
                iu = iCollUpper(iPart,i) ; il = iCollLower(iPart,i)
                if (.not.(lneeded(iu) .or. lneeded(il))) cycle
                k_ul = tau_collision(real(T), iPart, i) * n_coll(iPart)
                if (lneeded(iu)) R_out(iu) = R_out(iu) + k_ul
                if (lneeded(il)) R_out(il) = R_out(il) + k_ul * stat_weight_g(iu)/stat_weight_g(il) &
                     * exp(-abs(Level_energy(iu)-Level_energy(il)) * ev_to_J / (kb*T))
             enddo
          enddo
       endif

       do it=1, nTrans_rt
          ! HWHM [Hz]: HITRAN [cm^-1] (x c in cm/s), or LAMDA rates out of both levels / (4 pi)
          Gamma_nu = (gH2(it) * (T_ref/T)**nexpH2(it) * p_H2 + gHe(it) * (T_ref/T)**nexpHe(it) * p_He) &
               * c_light * 100.0_dp
          if (lpressure_broadening_lamda) then
             iTrans = mol(imol)%index_trans_ray_tracing(it)
             Gamma_nu = Gamma_nu + (R_out(iTransUpper(iTrans)) + R_out(iTransLower(iTrans))) / (4.0_dp * pi)
          endif
          Gamma_v = c_light * Gamma_nu / nu0(it) ! [m/s]
          pb_a(it,icell) = Gamma_v / dv_line(icell)
       enddo
       if (nTrans_rt > 0) pb_amax(icell) = maxval(pb_a(:,icell))
    enddo
    !$omp end parallel do

    n_exact = count(pb_amax > a_first_order)
    write(*,*) "Pressure broadening: max a =", real(maxval(pb_amax)), ",", n_exact, &
         "cells with the exact Voigt profile (a >", real(a_first_order), ")"

    deallocate(gH2, nexpH2, gHe, nexpHe, nu0)
    return

  end subroutine init_pressure_broadening

  !***********************************************************

  subroutine free_pressure_broadening()

    lvoigt_profile = .false.
    if (allocated(pb_a)) deallocate(pb_a)
    if (allocated(pb_amax)) deallocate(pb_amax)
    if (allocated(pb_index)) deallocate(pb_index)

  end subroutine free_pressure_broadening

  !***********************************************************

  subroutine voigt_profiles(icell, n_vpoints, velocity, ispeed, tab_speed, nTrans, tab_Trans, Pt)
    ! Voigt profiles of the transitions tab_Trans (ray-traced) in cell icell, averaged over the
    ! n_vpoints velocities along the path in the cell (as local_line_profile), normalised as
    ! phiProf (to be divided by the frequency)

    integer, intent(in) :: icell, n_vpoints, nTrans
    real(kind=dp), dimension(n_vpoints), intent(in) :: velocity
    integer, dimension(2), intent(in) :: ispeed
    real(kind=dp), dimension(ispeed(1):ispeed(2)), intent(in) :: tab_speed
    integer, dimension(nTrans), intent(in) :: tab_Trans
    real(kind=dp), dimension(ispeed(1):ispeed(2),nTrans), intent(out) :: Pt

    real(kind=dp), dimension(ispeed(1):ispeed(2)) :: u, PG, PL
    real(kind=dp) :: norme, inv_delta
    integer :: ivpoint, i, it, n

    norme = norme_phiProf_m1(icell)
    inv_delta = sqrt(sigma2_phiProf_m1(icell))
    n = ispeed(2) - ispeed(1) + 1

    if (pb_amax(icell) <= a_first_order) then
       ! First order in a: two profiles common to all the transitions
       PG = 0.0_dp ; PL = 0.0_dp
       do ivpoint=1, n_vpoints
          u(:) = (tab_speed(:) - velocity(ivpoint)) * inv_delta
          PG(:) = PG(:) + exp(-u(:)**2)
          PL(:) = PL(:) + L1_voigt(u(:))
       enddo
       do i=1, nTrans
          it = pb_index(tab_Trans(i))
          Pt(:,i) = (PG(:) + pb_a(it,icell) * PL(:)) * (norme / n_vpoints)
       enddo
    else
       ! Exact Voigt profile for each transition
       Pt = 0.0_dp
       do ivpoint=1, n_vpoints
          u(:) = (tab_speed(:) - velocity(ivpoint)) * inv_delta
          do i=1, nTrans
             it = pb_index(tab_Trans(i))
             Pt(:,i) = Pt(:,i) + VoigtHumlicek(n, pb_a(it,icell), u)
          enddo
       enddo
       Pt = Pt * (norme / n_vpoints)
    endif

    return

  end subroutine voigt_profiles

  !***********************************************************

  elemental real(kind=dp) function L1_voigt(u)
    ! First-order term in a of the Voigt function: H(a,u) = exp(-u^2) + a L1(u) + O(a^2)
    ! L1 = (2/sqrt(pi)) (2u D(u) - 1) -> 1/(sqrt(pi) u^2) in the wings (asymptotic series
    ! for |u| > 6, avoiding the cancellation in 2u D(u) - 1)

    real(kind=dp), intent(in) :: u
    real(kind=dp) :: u2

    u2 = u*u
    if (u2 > 36.0_dp) then
       L1_voigt = (1.0_dp/(sqrtpi*u2)) * (1.0_dp + 1.5_dp/u2 + 3.75_dp/(u2*u2) + 13.125_dp/(u2*u2*u2))
    else
       L1_voigt = (2.0_dp/sqrtpi) * (2.0_dp*u*dawson(u) - 1.0_dp)
    endif

  end function L1_voigt

  !***********************************************************

  elemental real(kind=dp) function dawson(x)
    ! Dawson integral D(x) = exp(-x^2) int_0^x exp(t^2) dt, Rybicki's method
    ! (Rybicki 1989, Computers in Physics 3, 85; Press et al., Numerical Recipes, Sect. 6.10)

    real(kind=dp), intent(in) :: x

    integer, parameter :: nmax = 6
    real(kind=dp), parameter :: h = 0.4_dp, a1 = 2.0_dp/3.0_dp, a2 = 0.4_dp, a3 = 2.0_dp/7.0_dp
    ! c(i) = exp(-((2i-1) h)^2)
    real(kind=dp), dimension(nmax), parameter :: c = [exp(-0.16_dp), exp(-1.44_dp), exp(-4.0_dp), &
         exp(-7.84_dp), exp(-12.96_dp), exp(-19.36_dp)]
    real(kind=dp) :: x2, xx, xp, e1, e2, d1, d2, sm
    integer :: i, n0

    if (abs(x) < 0.2_dp) then
       x2 = x*x
       dawson = x * (1.0_dp - a1*x2*(1.0_dp - a2*x2*(1.0_dp - a3*x2)))
    else
       xx = abs(x)
       n0 = 2 * nint(0.5_dp*xx/h)
       xp = xx - real(n0,kind=dp)*h
       e1 = exp(2.0_dp*xp*h)
       e2 = e1*e1
       d1 = real(n0+1,kind=dp)
       d2 = d1 - 2.0_dp
       sm = 0.0_dp
       do i=1, nmax
          sm = sm + c(i) * (e1/d1 + 1.0_dp/(d2*e1))
          d1 = d1 + 2.0_dp ; d2 = d2 - 2.0_dp
          e1 = e1*e2
       enddo
       dawson = (1.0_dp/sqrtpi) * sign(exp(-xp*xp), x) * sm
    endif

  end function dawson

end module pressure_broadening
