module MRW
  use mcfost_env, only : dp
  use constants, only : pi
  use photon_packets, only : photon_packet

  implicit none

  integer, parameter :: n = 10000
  real(dp), dimension(n), save :: zeta, y_MRW

  ! gamma: minimum sphere radius in transport mean free paths. In the thick midplane cells just
  ! inside the dark zone (Pinte 2009 tau = 1e5-1e6), T is low by 7 % (gamma = 2) and 2-3 % (5)
  ! without the extrapolation length and exit law below, 3 % and <= 1 % with them
  real(dp) :: gamma_MRW = 5.0_dp
  real(dp), parameter :: cst_ct = 3.0_dp / (pi * pi)
  ! Extrapolation length of the diffusion solution at a free boundary, in mean free paths:
  ! Hopf constant q(inf) = 0.7104 of the Milne problem (Chandrasekhar 1950; 2/3 in the
  ! Eddington approximation). The exact transport walk leaves a sphere of radius R0 as the
  ! diffusion solution with an absorbing boundary at R0 + z_extrap / chi: mean path
  ! (gamma + 0.71)^2 / 2 instead of gamma^2 / 2 mean free paths. Using R0 underestimates the
  ! time spent in the sphere, hence the deposited energy (cause given by Min et al. 2009, Sect. 3.2)
  real(dp), parameter :: z_extrap_MRW = 0.7104_dp
  ! Chaining of the MRW steps while d * chi_trans > gamma. A chained step restarts from the exit
  ! point as if the packet had just been scattered isotropically and loses its outward
  ! direction: with z_extrap on every step the chain diffuses too slowly (D = gamma^2 / (3
  ! (gamma + z_extrap)^2) instead of 1/3) and over-deposits, +16 % (gamma 2) to +6 % (gamma 5)
  ! in a grey slab (mrw_study/test_slab_hybrid.py). Without chaining, every walk starts after
  ! n_min_interactions_MRW real interactions and the MRW reproduces exact transport to 0.5 %.
  !   0: no chaining (default), 1: chained, z_extrap on every step,
  !   2: chained, z_extrap on the first step only (the chained steps are then consistent, D = 1/3)
  integer :: mrw_chain_mode = 0
  ! Walk started only immediately after an absorption. The MRW step assumes an isotropic start
  ! with the re-emission spectrum. After a scattering by forward-scattering dust, the packet
  ! still carries the direction of the net flux over about one transport mean free path: an
  ! isotropic restart then loses it, -10 % in energy (-2.4 % in T) at gamma 2 in an irradiated
  ! slab with live temperatures, -0.2 % with this condition (mrw_study/test_slab_bw_afterabs.py)
  logical :: lmrw_after_abs = .true.
  real(dp), parameter :: mrw_wall_safety = 1.0e-5_dp
  integer, parameter :: n_min_interactions_MRW = 3
  integer, parameter :: n_mrw_step_max = 100000
  ! Frequency cutoff. For dust with kappa ~ nu^beta, beta >~ 1.5 (small grains in the far-IR), the
  ! walk of a non-grey packet has a heavy tail: re-emissions at wavelengths where the sphere is
  ! transparent escape in a few long flights, which a diffusion step at the Rosseland mean cannot
  ! represent (extrapolation length growing as sqrt(gamma); -5 to -10 % absorbed energy and -1 to
  ! -5 % in T in slabs at 20-100 K, mrw_study/test_slab_cold.py, test_slab_bw_cold.py). With the
  ! cutoff, the walk only represents the wavelengths at which the sphere is thick,
  ! chi_tr(lambda) * R >= gamma_cut_MRW: diffusion at the dB/dT Rosseland mean of this band,
  ! deposition at its dB/dT mean absorption opacity, and a re-emission into the thin band (rate
  ! kappa_ref,thick * p_thin per unit path) ends the walk inside the sphere, the packet being then
  ! transported explicitly (Densmore et al. 2012; Keady & Cleveland 2017). The walk only starts
  ! if the packet wavelength is in the thick band. Every thick wavelength has chi_tr * R >=
  ! gamma_cut, hence so has their Rosseland mean: for gamma_MRW <= gamma_cut_MRW, the walks are
  ! set by gamma_cut alone (gamma_MRW 2 and 5 give identical runs). Slab errors within 2 % in
  ! energy and 1-1.7 % in T at 10-1250 K at gamma_cut = 5 (mrw_study/test_slab_cutoff.py)
  logical :: lmrw_cutoff = .true.
  real(dp) :: gamma_cut_MRW = 5.0_dp

  ! Leak position: radial density at time t of a packet diffusing from the centre of a sphere of
  ! radius R_e (absorbing boundary), conditioned on not having left it,
  !   p(s | tau) ~ s * Sum_n n sin(n pi s) exp(-n^2 pi^2 tau),  s = r / R_e,  tau = D t / R_e^2,
  ! tabulated as inverse CDF (quantiles) on a log grid in tau; free diffusion below tau_min_leak
  integer, parameter :: n_tau_leak = 161, n_q_leak = 257
  real(dp), parameter :: tau_min_leak = 0.01_dp, tau_max_leak = 2.0_dp

  ! Diagnostics: walks (MRW steps) and leaks per thread during a temperature calculation,
  ! reset at its start and printed at its end (run_thermal_mc)
  integer(kind=8), dimension(:), allocatable :: n_MRW_walks, n_MRW_leaks
  real(dp), dimension(n_q_leak, n_tau_leak), save :: s_leak_table
  logical, save :: lleak_table_initialized = .false.

contains

  subroutine reset_MRW_counters(n_threads)
    integer, intent(in) :: n_threads
    if (allocated(n_MRW_walks)) then
       if (size(n_MRW_walks) /= n_threads) deallocate(n_MRW_walks, n_MRW_leaks)
    endif
    if (.not.allocated(n_MRW_walks)) allocate(n_MRW_walks(n_threads), n_MRW_leaks(n_threads))
    n_MRW_walks(:) = 0
    n_MRW_leaks(:) = 0
  end subroutine reset_MRW_counters

  !***********************************************************

  subroutine print_MRW_counters(n_packets)
    ! Number of walks per emitted packet; leaks only with the frequency cutoff
    real(dp), intent(in) :: n_packets
    integer(kind=8) :: nw, nl
    if (.not.allocated(n_MRW_walks)) return
    nw = sum(n_MRW_walks) ; nl = sum(n_MRW_leaks)
    write(*,'(" MRW: ", I0, " walks (", ES9.2, " per packet)")', advance="no") nw, real(nw,dp) / max(n_packets, 1.0_dp)
    if (nw > 0 .and. lmrw_cutoff) then
       write(*,'(", leaks: ", F5.1, " %")') 100.0_dp * real(nl,dp) / real(nw,dp)
    else
       write(*,*)
    endif
  end subroutine print_MRW_counters

  !***********************************************************

  pure real(dp) function cumulative_zeta_from_y(y_val) result(z_val)
    ! Evaluate Min et al. (2009) Eq. (7):
    !   P(t) = 2 * Sum_{j=1}^{infinity} (-1)^(j+1) * y^(j^2)
    ! For y <= 0.5, the direct series converges in <= 8 terms without cancellation.
    ! For y > 0.5, use the Jacobi theta_4 Poisson summation identity:
    !   P(t) = 1 - 2 * sqrt(pi / (-ln y)) * Sum_{k=0}^{infinity} exp(-pi^2 * (k + 1/2)^2 / (-ln y))
    ! which converges in <= 3 positive terms with zero catastrophic cancellation as y -> 1.
    real(dp), intent(in) :: y_val

    integer :: j
    real(dp) :: term, tau, s, expo

    if (y_val <= 0.0_dp) then
       z_val = 0.0_dp
    else if (y_val >= 1.0_dp) then
       z_val = 1.0_dp
    else if (y_val <= 0.5_dp) then
       s = 0.0_dp
       j = 0
       do
          j = j + 1
          term = y_val**(j * j)
          if (term < 1.0e-18_dp) exit
          if (mod(j, 2) == 0) then
             s = s - term
          else
             s = s + term
          endif
       enddo
       z_val = 2.0_dp * s
    else
       tau = -log(y_val)
       s = 0.0_dp
       j = 0
       do
          expo = (pi * pi) * ((real(j, dp) + 0.5_dp)**2) / tau
          if (expo > 100.0_dp) exit
          term = exp(-expo)
          s = s + term
          if (term < 1.0e-18_dp * s) exit
          j = j + 1
       enddo
       z_val = max(0.0_dp, min(1.0_dp, 1.0_dp - 2.0_dp * sqrt(pi / tau) * s))
    endif

  end function cumulative_zeta_from_y

  !----------------------------------------------

  subroutine initialize_cumulative_zeta()
    ! Pre-compute the inverse table y_MRW(zeta) on a uniform zeta grid in [0, 1]
    ! by bisection on Min et al. (2009) Eq. (7), enabling O(1) runtime sampling.

    implicit none

    logical, save :: lzeta_initialized = .false.
    integer :: i, iter
    real(dp) :: y_lo, y_hi, y_mid

    if (lzeta_initialized) return

    zeta(1) = 0.0_dp
    y_MRW(1) = 0.0_dp

    do i = 2, n - 1
       zeta(i) = real(i - 1, dp) / real(n - 1, dp)
       y_lo = y_MRW(i - 1)
       y_hi = 1.0_dp
       do iter = 1, 60
          y_mid = 0.5_dp * (y_lo + y_hi)
          if (cumulative_zeta_from_y(y_mid) < zeta(i)) then
             y_lo = y_mid
          else
             y_hi = y_mid
          endif
       enddo
       y_MRW(i) = 0.5_dp * (y_lo + y_hi)
    enddo

    zeta(n) = 1.0_dp
    y_MRW(n) = 1.0_dp
    lzeta_initialized = .true.

    return

  end subroutine initialize_cumulative_zeta

  !----------------------------------------------

  pure real(dp) function interp_y_from_zeta(zeta_val) result(y_val)
    ! O(1) lookup of y in (0, 1] from uniform random variate zeta_val in [0, 1).
    ! Clamps zeta_val away from 0 so -log(y_val) is always finite.
    real(dp), intent(in) :: zeta_val

    real(dp) :: xi, pos, frac
    integer :: idx

    xi = min(max(zeta_val, 1.0e-30_dp), 1.0_dp - epsilon(1.0_dp))
    pos = xi * real(n - 1, dp)
    idx = min(int(pos) + 1, n - 1)
    frac = min(max(pos - real(idx - 1, dp), 0.0_dp), 1.0_dp)
    y_val = y_MRW(idx) * (1.0_dp - frac) + y_MRW(idx + 1) * frac

  end function interp_y_from_zeta

  !----------------------------------------------

  real(dp) function sample_zeta(id)

    use naleat, only : stream
    use messages, only : error
#include "sprng_f.h"

    integer, intent(in) :: id

    real(dp) :: zeta_random

    ! the table is initialised in init_MRW_cells, before the transport (y_MRW(n) = 1 once set)
    if (y_MRW(n) < 1.0_dp) call error("MRW: zeta table not initialised")
    zeta_random = real(sprng(stream(id)), kind=dp)
    sample_zeta = interp_y_from_zeta(zeta_random)

  end function sample_zeta

  !----------------------------------------------

  pure real(dp) function exit_cosine(gam, xi) result(mu)
    ! Exit cosine (to the outward normal) of a packet that interacts in a sphere of gam transport
    ! mean free paths, for a cumulative probability xi: exact law of the walk from the centre with
    ! isotropic scattering (emergent intensity of a point source at the centre of the sphere,
    ! mrw_exit_law.py), tabulated in MRW_exit_table.f90 and interpolated in log(gam) and
    ! u = 2/pi asin(sqrt(xi)). Tends to the Milne law mu H(mu) (<mu> = 0.7104) for large spheres,
    ! more forward-peaked for small ones (<mu> = 0.81 at gam = 2, 0.76 at 5, 0.73 at 10).
    ! gam is clamped to the table, 2-100 (at gam = 100 the law is within 0.003 of the Milne law)
    use MRW_exit_table, only : mu_exit_table, n_u_exit, n_gam_exit, gam_min_exit, gam_max_exit
    real(dp), intent(in) :: gam, xi

    real(dp) :: t, w, s, a
    integer :: i, j

    t = log(min(max(gam, gam_min_exit), gam_max_exit) / gam_min_exit) / log(gam_max_exit / gam_min_exit) &
         * real(n_gam_exit - 1, dp)
    j = min(int(t), n_gam_exit - 2)
    w = t - real(j, dp)
    j = j + 1
    s = 2.0_dp / pi * asin(sqrt(min(max(xi, 0.0_dp), 1.0_dp))) * real(n_u_exit - 1, dp)
    i = min(int(s), n_u_exit - 2)
    a = s - real(i, dp)
    i = i + 1
    mu = (1.0_dp - w) * ((1.0_dp - a) * mu_exit_table(i, j) + a * mu_exit_table(i + 1, j)) &
         + w * ((1.0_dp - a) * mu_exit_table(i, j + 1) + a * mu_exit_table(i + 1, j + 1))
    mu = min(max(mu, 0.0_dp), 1.0_dp)

  end function exit_cosine

  !----------------------------------------------

  subroutine sample_exit_direction(id, un, vn, wn, u, v, w, gam)
    ! Sample the direction of a packet leaving the MRW sphere, around the unit outward normal
    ! (un, vn, wn), phi = 2*pi*xi_2. Sphere of gam transport mean free paths: the packet leaves
    ! without interaction with probability exp(-gam) (mu = 1), otherwise mu is drawn from the exact
    ! exit law (exit_cosine). Without gam: large sphere (Milne limit). A Lambertian exit
    ! (p = 2 mu, <mu> = 2/3, Min et al. 2009) is too oblique.
    use naleat, only : stream
#include "sprng_f.h"

    integer, intent(in) :: id
    real(dp), intent(in) :: un, vn, wn
    real(dp), intent(out) :: u, v, w
    real(dp), intent(in), optional :: gam

    real(dp) :: rand1, rand2, rand3, cpsi, spsi, phi, a, b, c, inv_c

    rand1 = real(sprng(stream(id)), kind=dp)
    rand2 = real(sprng(stream(id)), kind=dp)

    if (present(gam)) then
       rand3 = real(sprng(stream(id)), kind=dp)
       if (rand3 < exp(-gam)) then
          cpsi = 1.0_dp
       else
          cpsi = exit_cosine(gam, rand1)
       endif
    else
       cpsi = exit_cosine(huge(1.0_dp), rand1)
    endif
    spsi = sqrt(max(0.0_dp, 1.0_dp - cpsi * cpsi))
    phi = 2.0_dp * pi * rand2
    a = spsi * cos(phi)
    b = spsi * sin(phi)

    if (abs(wn) <= 0.9_dp) then
       c = sqrt(1.0_dp - wn * wn)
       inv_c = 1.0_dp / c
       u = (a * wn * un - b * vn) * inv_c + cpsi * un
       v = (a * wn * vn + b * un) * inv_c + cpsi * vn
       w = cpsi * wn - a * c
    else
       c = sqrt(1.0_dp - un * un)
       inv_c = 1.0_dp / c
       u = cpsi * un - a * c
       v = (a * un * vn - b * wn) * inv_c + cpsi * vn
       w = (a * un * wn + b * vn) * inv_c + cpsi * wn
    endif

  end subroutine sample_exit_direction

  !----------------------------------------------

  subroutine make_MRW_step(id, pkt, d, chi_trans, ct, z_extrap)
    ! Moves the packet to the surface of the sphere of radius d and draws its exit direction;
    ! ct: path in the walk [AU], added to the packet time
    ! z_extrap: extrapolation length [transport mean free paths], default z_extrap_MRW

    use naleat, only : random_isotropic_direction

    integer, intent(in) :: id
    type(photon_packet), intent(inout) :: pkt
    real(kind=dp), intent(out) :: ct
    real(kind=dp), intent(in) :: d, chi_trans
    real(kind=dp), intent(in), optional :: z_extrap

    real(dp) :: un, vn, wn, y_sample, z_ex

    ! Place photon randomly on sphere of radius d (R0) around current position
    call random_isotropic_direction(id, un, vn, wn)
    pkt%x = pkt%x + un * d
    pkt%y = pkt%y + vn * d
    pkt%z = pkt%z + wn * d

    ! Outgoing direction on the sphere surface
    call sample_exit_direction(id, un, vn, wn, pkt%u, pkt%v, pkt%w, d * chi_trans)

    ! Sample y0 from cumulative exit distribution P(t) and solve Eq. (8) of Min et al. (2009):
    ! D = 1 / (3 * chi_trans), cst_ct = 3 / pi^2, where chi_trans [AU^-1] is the local
    ! Rosseland transport mean extinction (including kappa_factor) in B&W mode. The absorbing
    ! boundary of the diffusion solution is at the extrapolated radius d + z_extrap / chi_trans
    ! (the packet is still moved by d): reproduces the path distribution of the exact walk
    z_ex = z_extrap_MRW
    if (present(z_extrap)) z_ex = z_extrap
    y_sample = sample_zeta(id)
    ct = -log(y_sample) * cst_ct * chi_trans * (d + z_ex / chi_trans)**2
    pkt%ct = pkt%ct + ct

    return

  end subroutine make_MRW_step

  !----------------------------------------------

  subroutine initialize_leak_table()
    ! Quantiles of s = r / R_e of the survival-conditioned diffusion density, on a log grid in tau
    integer, parameter :: n_s = 2001
    integer :: k, i, j, nmax, m
    real(dp) :: tau, s(n_s), p(n_s), c(n_s), q

    if (lleak_table_initialized) return

    do i = 1, n_s
       s(i) = real(i - 1, dp) / real(n_s - 1, dp)
    enddo
    do k = 1, n_tau_leak
       tau = tau_min_leak * (tau_max_leak / tau_min_leak)**(real(k - 1, dp) / real(n_tau_leak - 1, dp))
       nmax = min(200, int(sqrt(50.0_dp / (pi * pi * tau))) + 2)
       do i = 1, n_s
          p(i) = 0.0_dp
          do m = 1, nmax
             p(i) = p(i) + real(m, dp) * sin(real(m, dp) * pi * s(i)) * exp(-(real(m, dp) * pi)**2 * tau)
          enddo
          p(i) = max(s(i) * p(i), 0.0_dp)
       enddo
       c(1) = 0.0_dp
       do i = 2, n_s
          c(i) = c(i - 1) + 0.5_dp * (p(i) + p(i - 1))
       enddo
       c = c / c(n_s)
       i = 1
       do j = 1, n_q_leak
          q = real(j - 1, dp) / real(n_q_leak - 1, dp)
          do while ((i < n_s - 1) .and. (c(i + 1) < q))
             i = i + 1
          enddo
          if (c(i + 1) > c(i)) then
             s_leak_table(j, k) = s(i) + (q - c(i)) / (c(i + 1) - c(i)) * (s(i + 1) - s(i))
          else
             s_leak_table(j, k) = s(i)
          endif
       enddo
       s_leak_table(1, k) = 0.0_dp
       s_leak_table(n_q_leak, k) = 1.0_dp
    enddo
    lleak_table_initialized = .true.

  end subroutine initialize_leak_table

  !----------------------------------------------

  real(dp) function sample_leak_radius(id, tau) result(s_val)
    ! s = r / R_e of the survival-conditioned diffusion at reduced time tau (bilinear interpolation
    ! in log tau and quantile); tau < tau_min_leak: free diffusion, s = sqrt(2 tau) |N(0, I_3)|
    use naleat, only : stream
    use messages, only : error
#include "sprng_f.h"

    integer, intent(in) :: id
    real(dp), intent(in) :: tau

    real(dp) :: x, a, u, b, r1, r2, g1, g2, g3
    integer :: j, i

    if (.not. lleak_table_initialized) call error("MRW: leak table not initialised")
    if (tau < tau_min_leak) then
       ! three normal deviates (Box-Muller)
       r1 = max(real(sprng(stream(id)), kind=dp), 1.0e-300_dp) ; r2 = real(sprng(stream(id)), kind=dp)
       g1 = sqrt(-2.0_dp * log(r1)) * cos(2.0_dp * pi * r2)
       g2 = sqrt(-2.0_dp * log(r1)) * sin(2.0_dp * pi * r2)
       r1 = max(real(sprng(stream(id)), kind=dp), 1.0e-300_dp) ; r2 = real(sprng(stream(id)), kind=dp)
       g3 = sqrt(-2.0_dp * log(r1)) * cos(2.0_dp * pi * r2)
       s_val = min(sqrt(2.0_dp * tau * (g1 * g1 + g2 * g2 + g3 * g3)), 1.0_dp)
       return
    endif
    x = log(min(tau, tau_max_leak) / tau_min_leak) / log(tau_max_leak / tau_min_leak) * real(n_tau_leak - 1, dp)
    j = min(int(x), n_tau_leak - 2)
    a = x - real(j, dp)
    j = j + 1
    u = real(sprng(stream(id)), kind=dp) * real(n_q_leak - 1, dp)
    i = min(int(u), n_q_leak - 2)
    b = u - real(i, dp)
    i = i + 1
    s_val = (1.0_dp - a) * ((1.0_dp - b) * s_leak_table(i, j) + b * s_leak_table(i + 1, j)) &
         + a * ((1.0_dp - b) * s_leak_table(i, j + 1) + b * s_leak_table(i + 1, j + 1))
    s_val = min(max(s_val, 0.0_dp), 1.0_dp)

  end function sample_leak_radius

  !----------------------------------------------

  subroutine make_MRW_step_cutoff(id, pkt, d, chi_trans, sigma_leak, ct, lleak)
    ! Walk of the thick band (frequency cutoff, see lmrw_cutoff): escape time of the diffusion
    ! (as make_MRW_step, z_extrap_MRW) competing with the leak into the thin band, exponential with
    ! rate sigma_leak [AU^-1]. Escape: the packet is moved to the sphere surface, exit law.
    ! Leak (lleak): the packet is moved to its survival-conditioned position at the leak time,
    ! isotropic direction. ct: path in the walk [AU], added to the packet time
    use naleat, only : stream, random_isotropic_direction
#include "sprng_f.h"

    integer, intent(in) :: id
    type(photon_packet), intent(inout) :: pkt
    real(kind=dp), intent(out) :: ct
    real(kind=dp), intent(in) :: d, chi_trans, sigma_leak
    logical, intent(out) :: lleak

    real(dp) :: un, vn, wn, y_sample, t_leak, R_e, r, rand

    R_e = d + z_extrap_MRW / chi_trans
    y_sample = sample_zeta(id)
    ct = -log(y_sample) * cst_ct * chi_trans * R_e**2

    lleak = .false.
    if (sigma_leak > 0.0_dp) then
       rand = real(sprng(stream(id)), kind=dp)
       t_leak = -log(1.0_dp - rand) / sigma_leak
       lleak = (t_leak < ct)
    endif

    call random_isotropic_direction(id, un, vn, wn)
    if (lleak) then
       ct = t_leak
       ! tau = D t / R_e^2, D = 1 / (3 chi_trans)
       r = min(sample_leak_radius(id, ct / (3.0_dp * chi_trans * R_e**2)) * R_e, d)
       pkt%x = pkt%x + un * r
       pkt%y = pkt%y + vn * r
       pkt%z = pkt%z + wn * r
       call random_isotropic_direction(id, pkt%u, pkt%v, pkt%w)
    else
       pkt%x = pkt%x + un * d
       pkt%y = pkt%y + vn * d
       pkt%z = pkt%z + wn * d
       call sample_exit_direction(id, un, vn, wn, pkt%u, pkt%v, pkt%w, d * chi_trans)
    endif
    pkt%ct = pkt%ct + ct

  end subroutine make_MRW_step_cutoff

end module MRW
