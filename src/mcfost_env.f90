module mcfost_env

  use iso_fortran_env

  implicit none

  ! Release of the code: calendar version year.month.patch (e.g. 2027.3.0, then 2027.3.1) since 2026.12.0,
  ! which follows 4.1.17; independent of the parameter-file format. Must stay on one line, with the value last: the update
  ! check of every released binary reads it from this file on GitHub (grep + awk)
  character(len=*), parameter :: mcfost_release = "2026.12.0"
  ! Parameter-file format: first line of the .para files (read_param.f90) and reference files ref<format>.para
  real, parameter :: mcfost_version = 4.1
  character(len=*), parameter :: para_format = "4.1"   ! mcfost_version as written in the file names
  real, parameter :: required_utils_version = 4.1

  !character(len=128) :: web_server    = "https://ipag.osug.fr/public/pintec/"
  character(len=128) :: webpage       = "https://github.com/cpinte/mcfost/releases/latest/download/"
  ! Sources of the utils, tried in order: GitHub release "utils-<version>" (make release_utils),
  ! then the IPAG server (releases up to 4.1). The URL of a version is <source><version>/.
  ! MCFOST_UTILS_WEBPAGE replaces them by a single source (mirror, or local directory with file://)
  integer, parameter :: n_utils_sources_max = 2
  ! same length as the MCFOST_UTILS_WEBPAGE value read in init_mcfost (no truncation)
  character(len=512), dimension(n_utils_sources_max) :: utils_sources = [character(len=512) :: &
       "https://github.com/cpinte/mcfost/releases/download/utils-", &
       "https://ipag.osug.fr/public/pintec/mcfost_utils/"]
  integer :: n_utils_sources = n_utils_sources_max
  integer :: i_utils_source = 1 ! source in use (set by get_utils_sha1)
  ! sha1 of the installed utils release, written by get_utils in the utils directory
  character(len=*), parameter :: utils_sha1_file = ".sha1"
  character(len=128) :: doc_webpage   = "https://mcfost.readthedocs.io/"
  character(len=128) :: raw_webpage   = "https://raw.githubusercontent.com/cpinte/mcfost/main/src/"
  character(len=32)  :: version_file  = "mcfost_env.f90"

  ! System
  integer :: nb_proc
  integer, parameter :: cache_line_size = 64 ! 64 bytes = 16 floats = 8 double, from Core 2 Duo to i7 + Xeon Phi

  integer, parameter :: sp = selected_real_kind(p=6,r=37)
  integer, parameter :: dp = selected_real_kind(p=13,r=200)
  integer, parameter :: lp = logical_kinds(1) ! smallest logical available
  integer, parameter :: limite_stack = 5000000

  real :: max_mem = 4. ! GBytes maximum size for 1 array (mcfost can have 2 arrays of this size)
  logical :: low_mem_scattering, low_mem_th_emission, low_mem_th_emission_nLTE, l_p_lambda_is_lambda

  character(len=512) :: mcfost_utils, my_mcfost_utils, data_dir, root_dir, tmp_dir, basename_data_dir, seed_dir
  character(len=512) :: lambda_filename, band, model_pah, pah_grain, cmd_opt
  character(len=512), dimension(100) :: data_dir2, basename_data_dir2
  ! atomic line transfer: data_<atoms> directory, and the one of the previous run for restarts
  character(len=512) :: data_dir_atom = ".", basename_data_dir_atom = "", restart_dir_atom = "."
  character(len=512), dimension(:), allocatable :: search_dir, dust_dir, mol_dir, star_dir, lambda_dir, ML_dir

  ! 64-bit: with default integers, system_clock wraps after 24.9 days (gfortran, 1e3 ticks/s) or
  ! 59.65 h (ifort, 1e4 ticks/s), and the run time was reported modulo the wrap
  integer(kind=8) :: time_begin, time_end, time_tick, time_max

end module mcfost_env
