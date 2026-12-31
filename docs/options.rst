Command line options
====================

Most of this section remains to be written.

Basic options
-------------

``-h``, ``-help``: displays the help message, with a summary of the main
options. Running `mcfost` withour any argument displays the same message.

``-v`` : displays version number, and available updates

``-setup`` : performs mcfost initial setup (downloads the data and parameter files)

``-get_para``: downloads the current version of the parameter file

``-u``: updates MCFOST to most recent version

``-fu``: forces MCFOST to update to the most recent version, even if there is
no new release available

``-update_utils``: updates MCFOST_UTILS to most recent version

``-history``: displays full MCFOST history since v2.12.9

``-max_mem <value>`` [GB]: maximum memory that MCFOST can use (approx), default 8

Main options
------------

``-img <wavelength>`` [microns]: computes image at specified wavelength

``-mol``: calculates molecular maps



Coupling with other codes
-------------------------

``-prodimo``: creates required files for ProDiMo.

``-p2m``: reads the results from ProDiMo.

``-astrochem``: creates required files for Astrochem.

``-phantom <dump>`` : reads a phantom dump file.

``-phantom-multi <n> <dump_1> ... <dump_n>`` (or ``-phantom-add``): reads n phantom dumps
together, for instance the pieces of a dump split between several files. The particles of all
the files are kept.

``-phantom-avg <n> <dump_1> ... <dump_n>``: same as ``-phantom-multi``, but the mass of each
particle is divided by n (average of the dumps). The sink particles are those of the first file.

``-gadget`` : reads a gadget-2 dump file.

``-limits <limit-file>`` : x,y,z values used for the Voronoi tesselation.

``-keep_particles <fraction>`` (default: 0.99): fraction of SPH particles to
keep for the Voronoi tesselation.

``-not_random_Voronoi``: obsolete, kept for compatibility. The points are no longer shuffled
before the tesselation: Voronoi cell i always corresponds to input point i.

File organisation
-----------------
``-seed <seed>``: modifies seed for random number generator ; results stored in ``seed=XXX`` directory

``-root_dir <root_dir>``: results stored in ``root_dir`` directory

``-no_backup`` : stops if directory ``data_XX`` already exists without attempting to backup existing directory

``-prodimo_input_dir <dir>``: input directory for ProDiMo

``-timing``: prints the wall-clock time of each phase of the run (``TIMING <phase> <seconds> <calls>`` lines, phases can be nested), used by the benchmark scripts in ``performance_suite``

Options related to images
-------------------------

``-zoom <zoom>``: overrides value in parameter file

``-resol <nx> <ny>``: overrides value in parameter file

``-PA``: override value in parameter file

``-only_scatt`` : ignore dust thermal emission

``-casa`` : write an image ready for CASA

``-nphot_img`` : overwrite the value in the parameter file

``-rt``: use ray-tracing method to compute images or SEDs (on by default)

``-rt1`` or ``-rt2``: use ray-tracing method and force ray-tracing method

``-rt2_angles <n>`` (default : 15): number of directions sampling the scattered radiation field
in each cell in ray-tracing method 2 (``n`` x ``n`` directions, and ``n`` outgoing directions).
The memory needed scales as ``n``\ :sup:`2`. Increase it for grains with a strongly forward
scattering phase function (e.g. micron-sized grains in the optical and near-infrared), where the
default sampling underestimates the multiply scattered light: for the Pinte et al. 2009 benchmark
at 1 micron, the near side of the disc next to the star is 30-40 % too faint with 15 directions,
and within 10 % with 45.

``-rt2_star_angles <n>`` (default : 1000): number of directions for the first scattering of the
stellar light in ray-tracing method 2.

``-no-rt``: do not output the ray-tracing results

``-mc``:  keep Monte-Carlo output in ray-tracing mode

``-n_MC_bins <n_inclinations> <n_azimuth>`` (default : 10 1)

``-planet_az <angle>`` [deg]: adjust the model azimuth so that the planet is at
desired azimuth in the map. 0 means the planet will be along the model x axis. Positive values from x axis to y axis.

Options related to temperature equilibrium
``-no_T``: skip temperature calculations, force ltemp to F

``-diff_approx``: diffusion approximation in the dark zone of a 2D disc (default; kept for compatibility)

``-diff_approx_1D``: 1+1D (vertical) diffusion approximation instead of the 2D (r,z) one

``-no_diff_approx``: no dark zone, compute T structure with only MC method

``-only_diff_approx``: only compute the diffusion approx, from the temperature file (-Tfile)

``-tau_dark_zone_obs <tau_dark_zone>`` (default : 100)

``-tau_dark_zone_eq_th <tau_dark_zone>``: optical depth at 0.81 micron of the edge of the dark zone (default : 5000)

``-mrw [gamma]``: Modified Random Walk in optically thick cells during the temperature calculation (default, all
grid types): packets cross a sphere of gamma mean free
paths (default 5, gamma >= 2) in one step, with an exact exit law and a frequency cutoff (only the wavelengths
at which the sphere is optically thick walk). Only for grains in LTE (off with nRE or non-LTE grains)

``-no_mrw``: standard Monte Carlo everywhere

``-mrw_gamma_cut <gamma_cut>``: optical depth of the sphere above which a wavelength walks (default : 5)

``-mrw_no_cutoff``: all wavelengths walk (no frequency cutoff)

``-origin``: save origin of packets received the interest bin

``-constant_sublimation_temperature``: ignore the ``.sub`` files and use the
sublimation temperature of the optical indices files (see :ref:`sublimation-laws`)

``-reemission_stats``

``-weight_emission``: weight emission towards disk surface

``-force_PAH_equilibrium``: mainly for testing purposes

``-force_PAH_out_equilibrium``: mainly for testing purposes

``-Tmax_PAH <T>``: changes the maximum temperature allowed for PAH (default: 3000), also the maximum of the temperature grid of the non-equilibrium grains

``-nT <n>``: number of temperature bins (default: 100)

``-benchmark_SHG``: stochastic heating benchmark of Camps et al. 2015: the non-equilibrium grains are heated by an imposed radiation field instead of the Monte Carlo one (the star diluted at the distance of each cell), and are not re-emitted (driver in ``test_suite/benchmarks/Camps2015``)

``-Mathis_field <U>``: with ``-benchmark_SHG``, the imposed field is the Mathis et al. 1983 interstellar radiation field scaled by U

``-ISM_heating``: includes heating by ISM radiation

``-chi_ISM <chi>``: changes the chi of ISM radiation (default: 1)

``-no_internal_energy``: ignoring internal energy in Phantom dumps

Disk structure
--------------

``-disk_struct``: computes the density structure and stops:
gas_density.fits.gz and dust_density.fits.gz -> density map
grid.fits.gz -> radii and height in the grid
volume.fits.gz -> volume per cell at each radius

``-r_subdivide <radius>``: forces cell subdivision elsewhere
than at inner radius

``-3D``: 3D geometrical grid

``-warp`` <h_warp>: defined at reference radius

``-tilt``: <angle> [degrees]

``-cavity <h0> <r0> <flaring exponent>``: carves a cavity in the the disc. Defines a surface, and empties the density above this surface.

``-output_J``: outputs the radiation field in each cell

``-output_UV_field``: output the UV radiation field between 912 and 2050 Angströms in each cell. Units: Habing (G\ :sub:`0`)

``-puffed_up_rim  <h_rim / h0> <r_rim> <delta_r>``: add a puffed up inner rim to the disc, with an increased scale height by a factor  <h rim / h0> and up to a radius r. The width over the scale goes back to normal is delta_r

The updated scale height is

.. math::
   h(r) = h_0(r) \times \left(1.0 + \frac{\frac{h_{rim}}{h_0} - 1.0}{\exp(\frac{r- r_{rim}}{\Delta r}) + 1.0} \right)


``-density_file or -df <density_file>``: reads a fits file with the density (gas + dust + velocity, see section "Running a 3D model")

``-sigma_file or -sigma <surface_density_file>``: reads a fits file with the surface density

``-correct_density <factor> <Rmin> <Rmax>``: applies a correcting factir to the density between Rmin and Rmax.  Can be used to generate rings or gaps.

``-gap <depth> <R> <sigma>``: creates a Gaussian gap in the disc [depth is between 0 and 1, R and Sigma in au]

``-Seb_F <number>``: select the dust diffusion method frollowing Sebastian Fromang's prescriptions.  1 = gaussian, 2 = cst diffusion coeff

``-cutoff <number>``: upper limit of the grid [scale height] default = 7

``-n_rad``: overwrite value in parameter file

``-nz``: overwrite value in parameter file

``-z_scaling_env <scaling_factor>``: scale a spherical envelope along the z-axis

``-column_density or -cd``: outputs the column densities from any cell in 4 directions: to the star, to +z, to -z, and +x.


Stellar Properties
-------------------

``-spot <T_spot> <spot_surface_fraction> <i_spot> <phi_spot>``: adds a cold or
hot spot on the photosphare. The spot surface fraction is defined between 0 and 1. The spot
inclination is defined between 0 and 180 degrees: 0 degree for a spot on
the pole and 90 degrees for a spot on the equator. The option currently only
works if the photosphere has no extra UV and is only available in MC mode so far.
If i is defined between 0 and 90 degrees, the spot is facing the
observer when using the central azimuthal bin.

``-limb_darkening <ld_filename>`` adds limb darkening (including polarized limb
darkening) on the stellar photosphere. Exemples of limb darkening files can be found in
``$MCFOST_UTILS/Stellar_Polarization``.

``-age <age>`` (default: 3Myr). When using results from hydrodynamics
simulations (e.g., SPH), mcfost  will assume an age to determine the stellar
luminosity and temperature from the mass. The age can be selected using::
Isochrones are found in ``$MCFOST_UTILS/Stellar_Polarization/Siess``.

Dust properties
---------------

``-dust_prop``: computes opacity, albedo, asymmetry parameter,
polarizability and saves results in ``data_dust``

``-op <wavelength>`` [microns]: computes dust properties at
specified wavelength and stops

``-aggregate <GMM_input_file> <GMM_output_file>``

``-optical_depth_to_cell``, ``-tau_to_cell``: generates a map of integrated optical depths from the centre of each cell.
4 directions are considered. In order: towards the star, +z, -z and +x.
Results are stored in ``optical_depth_to_cell.fits.gz`` in the data directory

``-optical_depth_map``, ``-tau_map``: map of the optical depth along the line of sight for each pixel of the image,
stored in ``tau_map.fits.gz`` in the data directory

``-average_grain_size``: computes average grain size in each cell,
weighted by their geometrical cross-section;
Results are stored in ``average_grain_size.fits.gz`` in the data directory

``-HG``: uses an Heynyey-Greenstein function

``-force_HG <g>``: uses an Heynyey-Greenstein function and forces the g value

``-isotropic``: forces isotropic scattering

``-no_scattering``: forces albedo = 0

``-qsca=qabs``: forces albedo = 0.5

``-phase-function <s11.fits>``: uses a tabulated phase function (rt2 only)

``-tau=1_surface``: when computing an image, generates a fits file with the coordinates x,y,z of the tau=1 surface for each pixel. The dimension of the fits file is the same as the image fits file + an extra dimension with the 3 values x,y and z.

Options related to molecular emission
-------------------------------------

By default, the line maps include the continuum scattered by the dust at the wavelength of each
ray-traced transition (stellar and dust thermal photons): one monochromatic Monte Carlo run per
transition, with ``nbr_photons_image`` packets and the phase function of the dust model, as for a
continuum image. The continuum opacity in the line ray tracing is then the extinction and the dust
emissivity includes the scattered light, with ray-tracing method 2 in 2D with a single azimuth and
method 1 otherwise (or with ``-rt1``). The non-LTE level populations still use the absorption-only
continuum, and the line photons scattered by the dust are not included. The thermal emission and
absorption of the continuum include all the grain types (LTE, non-LTE and out of equilibrium), in
the line maps and in the non-LTE level populations.

``-no_mol_dust_scatt``: no dust scattered continuum in the line maps (absorption-only continuum)

``-freeze-out <T>``: freeze-out molecules (abundance = 0) in regions below this temperature

``-freeze-out_depletion <relative depletion>``: between 0 and 1, depletion factor in the freeze-out region (default: 0)

``-photo-dissociation``: photo-dissociate molecules at high-UV (see Pinte et al 2018)

``-photo-desorption``: photo-desorb molecules at high-UV (see Pinte et al 2018)

``-prodimo``: generates a a fits file forProDiMo.fits.gz with the required information to run a thermo-chemical model with ProDiMo

``-prodimo_fPAH``: force a fPAH value for ProDiMo

``-only_top``: molecular emssion from the top half of the disk

``-only_bottom``: molecular emssion from the bottom half of the disk

``-correct_Tgas <factor>``: applies a factor to the gas temperature

``-chi_infall <value>``: v_infall/v_kepler

``-cylindrical_rotation``: forces Keplerian velocity of independent of z

``-pressure_support``: adds the radial pressure gradient of the gas to the rotation curve, v_phi^2 = v_star^2 + (R/rho) dP/dR. In parametric discs, each zone is vertically isothermal with c_s = H Omega_K (H from the scale height and flaring of the zone), so the velocity field is consistent with the density. When the density is hydrostatic (or read from a file), P = rho k T_gas / (mu m_H). Envelopes have no pressure support. Debris zones also use c_s = H Omega_K, although their vertical profile is not Gaussian. A vertically stratified temperature (as in the exoALMA rotation-curve fits) is only accounted for with a hydrostatic density. Off by default.

``-self_gravity``: adds the self-gravity of the gas disc to the rotation curve, v_phi^2 += R dPhi_d/dR. The potential is that of the axisymmetric gas distribution of the grid (azimuthally averaged in 3D), summed over rings, without the thin-disc approximation. Mass beyond the grid is not included. Off by default.

``-self_gravity_thin``: same as ``-self_gravity``, with the mass of each column in the midplane (razor-thin disc, evaluated at the height of each cell), as in Veronesi et al. 2024 (A&A 688, A136) and Longarini et al. 2025 (ApJL 984, L17). Near the midplane, the vertically extended disc gives a self-gravity term lower by O(H/R). On spherical grids, the mass of each column is that at constant spherical radius r (rather than cylindrical radius), an O((H/R)^2) difference for thin discs.

With any of these options, the components of the rotation curve are written in ``data_<molecule>/rotation.fits.gz`` (first molecule only, the velocity field being common to all molecules), with shape (n_rad, nz, 4) (2*nz+1 in 3D, the middle row being empty): v_star^2, v_P^2, v_sg^2 [m^2/s^2] and v_phi [m/s]. v_phi is set to 0 (with a warning) where the pressure gradient exceeds gravity. These options apply to the velocity fields computed by MCFOST, not to velocities read from a file or from SPH particles.

``-pressure_broadening``: pressure (collisional) broadening of the molecular lines in the ray-traced maps, by collisions with H2 and He (e.g. Yoshida et al. 2022, ApJL 937, L14). The line profile becomes a Voigt profile, with a Lorentzian half width at half maximum Gamma_nu = c [gamma_H2 (296 K/T)^n_H2 p_H2 + gamma_He (296 K/T)^n_He p_He], with gamma in cm^-1 atm^-1, the partial pressures p_X = n_X k T in atm, c in cm/s, n_He/n_H2 = (mu-2)/(4-mu) = 0.18 for mu = 2.3, and T the gas kinetic temperature. The line-shape parameters (gamma in cm^-1 atm^-1 at 296 K, n) are read from ``pressure_broadening.dat`` (current directory or the Molecules directory of the MCFOST utils), one line per transition: frequency [GHz], gamma_H2, n_H2, gamma_He, n_He. The ray-traced transitions are matched by frequency (closest line within 1e-5). The file distributed with the MCFOST utils covers the CO isotopologues (rotational lines up to 200 cm^-1, v = 0 to 5); it is written by ``tools/hitran_pressure_broadening.py`` from the HITRAN database (HITRAN2024: Gordon et al. 2026, JQSRT 353, 109807; please also cite the original sources of the parameters, see hitran.org). The NLTE level populations keep the Gaussian profile. With a = Gamma_v / Delta_v (Delta_v the Doppler width), the profile is computed to first order in a (relative error ~a^2) in the cells where a < 0.02 for all the ray-traced transitions, and exactly (Humlicek 1982, JQSRT 27, 437) elsewhere. MCFOST prints the maximum value of a and the number of cells using the exact profile. The HITRAN temperature exponents are measured near room temperature and are extrapolated at the low temperatures of discs.

``-pressure_broadening_lamda``: same as ``-pressure_broadening``, with the Lorentzian half width computed from the inelastic collision rates of the molecular (LAMDA) file at the gas kinetic temperature: Gamma_nu = 1/(4 pi) sum_X n_X [sum_k k_X(u->k) + sum_k k_X(l->k)], summed over the collision partners with a density in MCFOST (H2, para-H2, ortho-H2, He, see the molecular data file in the parameter file description) and over all the levels k, the upward rates following from detailed balance. Elastic (dephasing) collisions are not included. For CO, the widths from the H2 rates of ``co@xpol.dat`` agree with the HITRAN H2 coefficients within 4 % at 296 K, and are 0.55 to 0.98 times the HITRAN values extrapolated to 20 to 100 K. When the molecular file has no He rates, the He term is taken from ``pressure_broadening.dat`` if the transition is listed there (HITRAN), and is otherwise omitted (about 13 % of the CO width at 296 K). The log lists the source of the He term for each transition, with the frequency of the line used in ``pressure_broadening.dat``: the file has no molecule identifier, and a line of another molecule within 1e-5 in frequency would be used. Can be used for the molecules that are not in ``pressure_broadening.dat``. The last of ``-pressure_broadening`` and ``-pressure_broadening_lamda`` given is used.
