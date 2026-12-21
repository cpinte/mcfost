module photon_packets
  ! State of a Monte Carlo photon packet, passed as a single argument through the transport
  ! routines instead of separate position, direction, Stokes, cell and flag arguments.
  !
  ! Plain type on purpose: fixed-size components, no allocatable or pointer components, no
  ! type-bound procedures and no polymorphism, so that the compilers keep the same code as with
  ! separate arguments (one reference instead of many).
  !
  ! The packet time ct (path length since emission) is the hook for time-dependent transfer (X35).

  use mcfost_env, only : dp

  implicit none

  private
  public :: photon_packet

  type photon_packet
     ! real(dp) components first, then integers and logicals (alignment)
     real(kind=dp) :: x = 0.0_dp, y = 0.0_dp, z = 0.0_dp  ! position [au]
     real(kind=dp) :: u = 0.0_dp, v = 0.0_dp, w = 0.0_dp  ! direction of flight (unit vector)
     real(kind=dp), dimension(4) :: Stokes = 0.0_dp       ! Stokes vector (I, Q, U, V), I = packet energy
     real(kind=dp) :: ct = 0.0_dp                         ! time since emission, as a path length c*t [au]:
                                                          ! flight lengths (physical_length) and walk paths
                                                          ! (MRW steps); absorption and re-emission are instantaneous
     integer :: lambda = 0                                ! wavelength index
     integer :: p_lambda = 1                              ! wavelength index of the opacity tables (1 if they do not depend on lambda)
     integer :: icell = 0                                 ! current cell
     logical :: flag_star = .false.                       ! emitted by a star, not yet absorbed
     logical :: flag_direct_star = .false.                ! emitted by a star, not yet scattered or absorbed
     logical :: flag_ISM = .false.                        ! emitted by the interstellar radiation field, not yet absorbed
     logical :: flag_scatt = .false.                      ! last interaction was a scattering
     logical :: alive = .true.                            ! false if the packet was killed (dark zone, negligible energy)
  end type photon_packet

end module photon_packets
