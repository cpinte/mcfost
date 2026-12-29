module constants

  use parameters

  implicit none
  save

  real(kind=dp), parameter :: pi = 3.141592653589793238462643383279502884197_dp
  real(kind=dp), parameter :: two_pi = 2.0_dp * pi
  real(kind=dp), parameter :: inv_two_pi = 1.0_dp/two_pi
  real(kind=dp), parameter :: four_pi = 4.0_dp * pi
  real(kind=dp), parameter :: four_thirds_pi = 4.0_dp/3.0_dp * pi
  real(kind=dp), parameter :: half_pi = 0.5_dp * pi
  real(kind=dp), parameter :: one_third = 1.0_dp / 3.0_dp

  real(kind=dp), parameter :: sqrtpi=sqrt(pi)!1.77245385090551
  ! --- 1/(2sqrt(2)), needed for anisotropy of radiation ---
  real(kind=dp), parameter ::  twosqrttwo = 1.0_dp / (2.0_dp * sqrt(2.0_dp))

  ! SI constants
  ! Defining constants of the SI (2019 redefinition, exact): h, c, e, k, N_A
  ! Other constants: CODATA 2018 (Tiesinga et al. 2021, Rev. Mod. Phys. 93, 025010,
  ! https://physics.nist.gov/cuu/Constants/)
  real(kind=dp), parameter :: hp = 6.62607015e-34_dp   ! Planck (J.s), SI 2019 exact
  real(kind=dp), parameter :: kb = 1.380649e-23_dp     ! Boltzmann (J.K^-1), SI 2019 exact
  real(kind=dp), parameter :: c_light = 299792458._dp  ! speed of light (m.s^-1), SI exact
  real, parameter :: thermal_const=c_light*hp/kb  ! pour Calculation of (h c)/(lambda k T)
  real, parameter :: sigma = 2.0_dp*pi**5*kb**4/(15.0_dp*hp**3*c_light**2) ! Stefan-Boltzmann (W.m^-2.K^-4) = 5.670374419e-8, exact
  real(kind=dp), parameter :: Ggrav = 6.67430e-11_dp   ! (m^3.s^-2.kg^-1), CODATA 2018
  real(kind=dp), parameter :: electron_charge = 1.602176634e-19_dp  ! Coulombs, SI 2019 exact
  real(kind=dp), parameter :: mel = 9.1093837015e-31_dp ! Electron mass [kg], CODATA 2018
  real(kind=dp), parameter :: radconst = 4.*sigma/c_light       ! radiation constant

  real(kind=dp), parameter :: Na = 6.02214076e23_dp    ! Avogadro number, SI 2019 exact
  real(kind=dp), parameter :: amu = 1.66053906660e-24_dp ! atomic mass unit [g], CODATA 2018 (1/N_A g within 4e-10 since 2019)
  real(kind=dp), parameter :: mH = 1.007825032231_dp * amu   ! H atom mass [g], 1H atomic mass (AME 2020)
  real, parameter :: mu = 2.3                          ! [mH] 2.3 following Walker 2004
  real, parameter :: mu_mH = mu * mH                   ! mean molecular weight [g]
  ! gas_density counts particles of mean mass mu mH (H2 + He): n_He / n_H2 = (mu-2)/(4-mu)
  real(kind=dp), parameter :: x_He = (mu - 2.0_dp) / (4.0_dp - mu)
  real, parameter :: T_Cmb = 2.72548                   ! CMB temperature [K], Fixsen 2009, ApJ 707, 916

  real(kind=dp), parameter ::  e_ion_hmin = 0.754 * electron_charge !Ionization energy (affinity) Hmin in [J]
  real(kind=dp), parameter ::  epsilon_0=8.8541878128d-12  !Vacuum permittivity [F/m], CODATA 2018
  real(kind=dp), parameter ::  rBohr=5.29177210903d-11  ! Bohr radius [m], CODATA 2018
  real(kind=dp), parameter ::  E_Rydberg=2.1798723611035d-18 ! Rydberg energy R_inf h c [J], CODATA 2018
  real(kind=dp), parameter ::  theta0 = log10(exp(1.0_dp)) * electron_charge / kb ! log10(e) * eV/k [K^-1] = 5039.7752
  real(kind=dp), parameter ::  abarh = 7.42d-41 ! polarizabilty of Hydrogen in [Fm^2]
  real(kind=dp), parameter ::  pia0squarex2 = two_pi * rBohr**2 ! constant for collision Cross-sections

  !there is an error in LL04
  real(kind=dp), parameter ::  Larmor = (electron_charge / (four_pi*mel)) !s^-1 / T
  !LamB = nuL/nu0 * lambda0 = nuL/(c/lambda0) * lambda0 = nuL/c * lambda0**2
  !lamD = lambda0 * vbroad/c --> vB = lamB/lamD = nuL/c * lambda0**2 * c / lambda0 / vbroad
  !vB = nuL * lambda0 / vbroad in T^-1

  ! Changements d'units
  ! Angles
  real(kind=dp), parameter :: deg_to_rad = pi/180.0_dp
  real(kind=dp), parameter :: rad_to_deg = 1.0/deg_to_rad
  real(kind=dp), parameter :: arcsec_to_rad = deg_to_rad / 3600.
  real(kind=dp), parameter :: rad_to_arcsec = 1.0/arcsec_to_rad
  real(kind=dp), parameter :: arcsec_to_deg = 1. / 3600.
  real(kind=dp), parameter :: deg_to_arcsec = 3600.

  ! Longueurs
  real(kind=dp), parameter :: au_to_m = 149597870700._dp ! IAU 2012 definition
  real(kind=dp), parameter :: m_to_au = 1.0_dp/AU_to_m

  real(kind=dp), parameter :: au_to_cm = AU_to_m * 100._dp
  real(kind=dp), parameter :: cm_to_au = 1.0_dp/AU_to_cm

  real(kind=dp), parameter :: au3_to_m3 = AU_to_m**3
  real(kind=dp), parameter :: au3_to_cm3 = AU_to_cm**3

  real(kind=dp), parameter :: mum_to_m = 1.0e-6_dp
  real(kind=dp), parameter :: m_to_mum = 1.0e6_dp
  real(kind=dp), parameter :: mum_to_cm = 1.0e-4_dp
  real(kind=dp), parameter :: cm_to_mum = 1.0e4_dp

  real(kind=dp), parameter :: A_to_mum = 1.0e-4_dp

  real(kind=dp), parameter :: m_to_cm = 1.0e2_dp
  real(kind=dp), parameter :: m3_to_cm3 = m_to_cm**3
  real(kind=dp), parameter :: cm_to_m = 1.0e-2_dp
  real(kind=dp), parameter :: m_to_km = 1.0e-3_dp
  real(kind=dp), parameter :: km_to_m = 1.0e3_dp
  real(kind=dp), parameter ::  nm_to_m =1.0d-9
  real(kind=dp), parameter ::  m_to_nm =1.0d9

  real(kind=dp), parameter :: Rsun = 6.957e8_dp ! IAU 2015 B3 definition, https://arxiv.org/abs/1605.09788
  real, parameter :: Teff_Sun = 5772.0 ! IAU 2015 B3 nominal solar effective temperature
  real(kind=dp), parameter :: Rsun_to_au = Rsun/au_to_m
  real(kind=dp), parameter :: au_to_Rsun = 1.0_dp/Rsun_to_au

  real(kind=dp), parameter :: pc_to_au = 648000_dp/pi ! IAU 2015 B2
  real(kind=dp), parameter :: rad_to_sec = pc_to_AU
  real(kind=dp), parameter :: au_to_pc = 1.0/pc_to_AU
  real(kind=dp), parameter :: sec_to_rad = AU_to_pc

  ! Energies
  real(kind=dp), parameter :: eV_to_J = electron_charge
  real(kind=dp), parameter :: erg_to_J = 1.0e-7_dp
  real, parameter :: jansky = 1.0e-26 ! W.m^-2.Hz-1 (F_nu en jansky)
  real, parameter :: Lsun = 3.828e26 ! [W] IAU 2015
  ! FUV interstellar radiation fields integrated over 912-2050 Angstroms
  ! (van Dishoeck, Jonkheid & van Hemert, arXiv:0806.0088, p. 7)
  real(kind=dp), parameter :: Habing_field = 1.6e-6_dp  ! [W.m-2] Habing (1968), G0 = 1
  real(kind=dp), parameter :: Draine_field = 2.67e-6_dp ! [W.m-2] Draine (1978), chi = 1 (= 1.7 G0)
  real(kind=dp), parameter ::  j_to_ev=1/ev_to_j!6.241506363094028e+18
  real(kind=dp), parameter ::  j_to_cm1 = 1.0_dp / (hp * c_light * m_to_cm) ! 5.034116567e22 (was 5.0409631e22, 0.14 % off)

  ! Masses
  real(kind=dp), parameter :: g_to_kg = 1.0e-3_dp
  real(kind=dp), parameter :: kg_to_g = 1.0e3_dp

  real(kind=dp), parameter :: GxMsun   = 1.3271244e20_dp ! IAU 2015
  real(kind=dp), parameter :: logg_Sun = log10(GxMsun/Rsun**2 * 100) ! Needs to be in cgs to match stellar atmosphere models
  real(kind=dp), parameter :: GxMearth = 3.986004e14_dp  ! IAU 2015
  real(kind=dp), parameter :: GxMJup   = 1.2668653e17_dp ! IAU 2015

  real(kind=dp), parameter :: Msun_to_kg = GxMsun/Ggrav
  real(kind=dp), parameter :: kg_to_Msun = 1.0/Msun_to_kg

  real(kind=dp), parameter :: Msun_to_g = Msun_to_kg * kg_to_g
  real(kind=dp), parameter :: g_to_Msun = 1.0_dp/Msun_to_g

  ! Time
  real(kind=dp), parameter :: year_to_s = 31557600 ! 365.25 days

  ! Mixed constants
  real(kind=dp), parameter :: kb_on_mH = kb/(amu*g_to_kg)  ! convert amu to kg
  real(kind=dp), parameter :: sigma_e = 8.0*pi/3.0 * (electron_charge/(sqrt(four_pi*EPSILON_0) *&
       (sqrt(mel)*c_light)))**4.d0 !Thomson cross-section
  ! Photoionisation Xsection of Hydrogen, at nu0, alpha0 = sigma0_H * g_bg(0) * neff / Z/Z
  ! Note an error in Hubeny Mihalas eq. 7.92. unit should be cm2 not cm^-2 !
  real(kind=dp), parameter    :: sigma0_h = (32d0)/(3.0*pi*sqrt(3d0)) * epsilon_0 * &
       (hp**(3d0)) / (c_light * (mel*electron_charge)**(2d0)) ! 7.904e-22 m^2
  ! Here I have a problem if I try to compute sigma0_H_ff using 7.100 of Hubeny Mihalas with SI units value
  ! So I Take the cgs result and turn it to SI ...
  ! we multiply sigma0_H_ff by nion (m^-3) * ne(m^-3) to have chi in 1d-10 m^5 * m-3 * m^-3 in m^-1
  real(kind=dp), parameter    :: sigma0_H_ff = 3.6923284d8 * 1d-10 ! cm^5 K^1/2 Hz^-3 -> m^5 K^1/2 Hz^-3
  !K0 = (Q_ELECTRON**2)/(4.0*PI*EPSILON_0) / sqrt(M_ELECTRON)
  !K0 = (K0**3) * 4./3. * sqrt(2*pi/3./KBOLTZMANN) / HPLANCK / CLIGHT
  !sigma0_H_ff = K0
  real(kind=dp), parameter :: amu_kg = amu * g_to_kg      ! atomic mass unit [kg]
  real(kind=dp), parameter    :: hc = HP * c_light
  real(kind=dp), parameter    :: hc_fourPI = hc/four_pi
  real(kind=dp), parameter    :: fourPI_hc = four_pi/hc
  real(kind=dp), parameter    :: twohc = (2.*HP * C_LIGHT) / (NM_TO_M)**(3d0)
  real(kind=dp), parameter    :: hc_k = thermal_const / NM_TO_M
  real(kind=dp), parameter    :: fourPI_h = four_pi / HP
  real(kind=dp), parameter, private :: factor1D = 2.0, factor3D = 8.0/PI
  !previously: Vtherm = 2*KBOLTZMANN/AMU and v=sqrt(Vtherm * T / m + xit**2)
  real(kind=dp), parameter    :: Vtherm = kb/amu_kg * factor1D !m^2/s^2/K
  !1d3 because AMU is in g

  ! Limites de precision numerique
  real, parameter :: tiny_real = tiny(0.0)
  real, parameter :: huge_real = huge(1.0)
  real(kind=dp), parameter :: tiny_dp = tiny(0.0_dp)
  real(kind=dp), parameter :: huge_dp = huge(1.0_dp)

  real, parameter ::  tiny_real_x1e6 =  tiny_real * 1.0e6

  integer, parameter :: huge_integer = huge(1)
  real , parameter :: max_int = real(huge_integer) * (1.0-1.0e-5)

end module constants
