module rotation_curve
  ! Rotation curve of the gas for the analytic velocity fields:
  !   v_phi^2 = v_star^2 + (R/rho) dP/dR + R dPhi_d/dR
  ! (e.g. Veronesi et al. 2024, A&A 688, A136, Eq. 1; Longarini et al. 2025, ApJL 984, L17)
  !
  ! - Pressure support (-pressure_support): P = sum over zones of rho_k c_s,k^2 with
  !   c_s,k = H_k Omega_K (vertically isothermal, consistent with the parametric density),
  !   or P = rho k T_gas / (mu m_H) when the density is hydrostatic or read from a file.
  ! - Self-gravity (-self_gravity): potential of the axisymmetric gas distribution, summed
  !   over rings (one per cell, no thin-disc approximation), or with the mass of each
  !   column in the midplane (-self_gravity_thin, as in the references above).
  ! Radial derivatives are taken at constant z, on the (i,j) grid.
  !
  ! C. Pinte, 12/2026

  use parameters
  use constants
  use grid
  use density, only : gas_density, gas_mass, gas_pressure_zone
  use molecular_emission, only : Tcin
  use messages
  use fits_utils, only : cfitsWrite
  !$ use omp_lib

  implicit none
  private

  public :: add_rotation_terms, elliptic_K

  ! Ring grid: (i,j) with j = 1..nz in 2D (mirror below the midplane), -nz..nz without 0 in 3D
  integer :: jmin

  ! Minimum radial baseline of the derivatives (in ln R): the inner edge refinement has
  ! cells ~1e-6 au wide, where Monte Carlo noise in T (hydrostatic density, T_gas) would
  ! otherwise give arbitrarily large gradients
  real(kind=dp), parameter :: dlnR_min = 0.01_dp
  real(kind=dp), dimension(:,:), allocatable :: R2d, z2d

contains

  subroutine add_rotation_terms(filename)
    ! Adds the pressure and self-gravity terms to vfield (which holds the stellar term)
    ! and writes the components to filename

    character(len=*), intent(in) :: filename

    real(kind=dp), dimension(:,:), allocatable :: vP2, vsg2, n2d, P2d, Phi
    real(kind=dp), dimension(:,:,:), allocatable :: Pz
    real, dimension(:,:,:), allocatable :: out
    integer :: i, j, k, icell, iz, nzones_P, n_neg, alloc_status
    real(kind=dp) :: v2, g
    logical :: lstructure

    if (lVoronoi .or. lvelocity_file) then
       call warning("-pressure_support and -self_gravity only apply to analytic velocity fields: ignored")
       return
    endif

    if (l3D) then
       jmin = -nz
    else
       jmin = 1
    endif
    allocate(R2d(n_rad,jmin:nz), z2d(n_rad,jmin:nz), n2d(n_rad,jmin:nz), &
         vP2(n_rad,jmin:nz), vsg2(n_rad,jmin:nz), stat=alloc_status)
    if (alloc_status > 0) call error("Allocation error rotation")
    R2d = 0.0_dp ; z2d = 0.0_dp ; n2d = 0.0_dp ; vP2 = 0.0_dp ; vsg2 = 0.0_dp

    ! Axisymmetric (azimuthally averaged) quantities
    do i=1, n_rad
       do j=jmin, nz
          if (j==0) cycle
          icell = cell_map(i,j,1)
          R2d(i,j) = r_grid(icell)
          z2d(i,j) = z_grid(icell)
          do k=1, n_az
             n2d(i,j) = n2d(i,j) + gas_density(cell_map(i,j,k))
          enddo
          n2d(i,j) = n2d(i,j) / n_az
       enddo
    enddo

    !--- Pressure support
    if (lpressure_support) then
       lstructure = allocated(gas_pressure_zone) .and. (.not.lhydrostatic)
       if (lstructure) then
          write(*,*) "Rotation: pressure support, c_s from the scale height of each zone"
          nzones_P = n_zones
       else
          write(*,*) "Rotation: pressure support, c_s from the gas temperature"
          nzones_P = 1
       endif
       allocate(Pz(n_rad,jmin:nz,nzones_P), P2d(n_rad,jmin:nz))
       Pz = 0.0_dp
       do i=1, n_rad
          do j=jmin, nz
             if (j==0) cycle
             do k=1, n_az
                icell = cell_map(i,j,k)
                if (lstructure) then
                   Pz(i,j,:) = Pz(i,j,:) + gas_pressure_zone(icell,:)
                else
                   Pz(i,j,1) = Pz(i,j,1) + gas_density(icell) * kb * Tcin(icell) / (mu_mH * g_to_kg)
                endif
             enddo
          enddo
       enddo
       Pz = Pz / n_az

       ! (R/n) dP/dR = (R/n) sum_k P_k dln(P_k)/dR, zone by zone (one-sided at the zone edges)
       do iz=1, nzones_P
          P2d(:,:) = Pz(:,:,iz)
          do i=1, n_rad
             do j=jmin, nz
                if (j==0) cycle
                if ((P2d(i,j) > 0.0_dp) .and. (n2d(i,j) > 0.0_dp)) then
                   g = grad_R(P2d, i, j, .true.)
                   vP2(i,j) = vP2(i,j) + R2d(i,j) * P2d(i,j) * g / n2d(i,j)
                endif
             enddo
          enddo
       enddo
       deallocate(Pz, P2d)
    endif

    !--- Self-gravity
    if (lself_gravity) then
       allocate(Phi(n_rad,jmin:nz))
       call disc_potential(Phi)
       do i=1, n_rad
          do j=jmin, nz
             if (j==0) cycle
             vsg2(i,j) = R2d(i,j) * grad_R(Phi, i, j, .false.)
          enddo
       enddo
       deallocate(Phi)
    endif

    !--- Total
    allocate(out(n_rad,jmin:nz,4))
    out = 0.0
    n_neg = 0
    do i=1, n_rad
       do j=jmin, nz
          if (j==0) cycle
          do k=1, n_az
             icell = cell_map(i,j,k)
             v2 = real(vfield(icell),kind=dp)**2 + vP2(i,j) + vsg2(i,j)
             if (k==1) then
                out(i,j,1) = real(vfield(icell))**2
                out(i,j,2) = real(vP2(i,j))
                out(i,j,3) = real(vsg2(i,j))
             endif
             if (v2 < 0.0_dp) then
                if (n2d(i,j) > 0.0_dp) n_neg = n_neg + 1
                v2 = 0.0_dp
             endif
             vfield(icell) = real(sqrt(v2))
             if (k==1) out(i,j,4) = vfield(icell)
          enddo
       enddo
    enddo
    if (n_neg > 0) then
       write(*,*) n_neg, "cells with v_phi^2 < 0 (pressure gradient larger than gravity): v_phi set to 0"
       call warning("no rotational equilibrium in some cells")
    endif

    ! v_star^2, v_P^2, v_sg^2 [m^2/s^2] and v_phi [m/s]
    if (l3D) then
       call cfitsWrite(trim(filename), out(:,jmin:nz,:), [n_rad,nz-jmin+1,4])
    else
       call cfitsWrite(trim(filename), out, [n_rad,nz,4])
    endif

    deallocate(R2d, z2d, n2d, vP2, vsg2, out)

    return

  end subroutine add_rotation_terms

  !***********************************************************

  real(kind=dp) function grad_R(f, i, j, llog)
    ! Radial derivative of f (or ln f) at constant z, at the centre of ring (i,j).
    ! Centred differences along i and along j (one-sided where a neighbour is missing
    ! or, for ln f, empty), combined to remove the variation of z along i (and of R
    ! along j on spherical grids). In 2D, the neighbour below j=1 is its mirror image.

    real(kind=dp), dimension(n_rad,jmin:nz), intent(in) :: f
    integer, intent(in) :: i, j
    logical, intent(in) :: llog

    real(kind=dp) :: dRa, dza, dfa, dRb, dzb, dfb, det
    real(kind=dp) :: R1, z1, f1, R2, z2, f2
    logical :: la, lb, ok1, ok2
    integer :: jp, jm, ip, im

    grad_R = 0.0_dp

    ! Along i: nearest valid neighbours at least dlnR_min away (or the last valid ones)
    ip = i
    do while (ip < n_rad)
       if (.not.valid(f(ip+1,j))) exit
       ip = ip + 1
       if (log(R2d(ip,j)/R2d(i,j)) >= dlnR_min) exit
    enddo
    im = i
    do while (im > 1)
       if (.not.valid(f(im-1,j))) exit
       im = im - 1
       if (log(R2d(i,j)/R2d(im,j)) >= dlnR_min) exit
    enddo
    ok2 = (ip > i) ; ok1 = (im < i)
    la = .true.
    if (ok1 .and. ok2) then
       R1 = R2d(im,j) ; z1 = z2d(im,j) ; f1 = val(f(im,j))
       R2 = R2d(ip,j) ; z2 = z2d(ip,j) ; f2 = val(f(ip,j))
    else if (ok2) then
       R1 = R2d(i,j) ; z1 = z2d(i,j) ; f1 = val(f(i,j))
       R2 = R2d(ip,j) ; z2 = z2d(ip,j) ; f2 = val(f(ip,j))
    else if (ok1) then
       R1 = R2d(im,j) ; z1 = z2d(im,j) ; f1 = val(f(im,j))
       R2 = R2d(i,j) ; z2 = z2d(i,j) ; f2 = val(f(i,j))
    else
       la = .false.
    endif
    if (.not.la) return
    dRa = R2 - R1 ; dza = z2 - z1 ; dfa = f2 - f1

    ! Along j (skipping j=0)
    jp = j+1 ; if (jp == 0) jp = 1
    jm = j-1 ; if (jm == 0) jm = -1
    ok2 = .false. ; ok1 = .false.
    if (jp <= nz) ok2 = valid(f(i,jp))
    if (jm >= jmin) then
       ok1 = valid(f(i,jm))
    else if (j == 1) then ! 2D: mirror image of the cell
       ok1 = .true.
    endif
    lb = .true.
    if (ok1) then
       if (jm >= jmin) then
          R1 = R2d(i,jm) ; z1 = z2d(i,jm) ; f1 = val(f(i,jm))
       else
          R1 = R2d(i,j) ; z1 = -z2d(i,j) ; f1 = val(f(i,j))
       endif
    endif
    if (ok1 .and. ok2) then
       R2 = R2d(i,jp) ; z2 = z2d(i,jp) ; f2 = val(f(i,jp))
    else if (ok2) then
       R1 = R2d(i,j) ; z1 = z2d(i,j) ; f1 = val(f(i,j))
       R2 = R2d(i,jp) ; z2 = z2d(i,jp) ; f2 = val(f(i,jp))
    else if (ok1) then
       R2 = R2d(i,j) ; z2 = z2d(i,j) ; f2 = val(f(i,j))
    else
       lb = .false.
    endif

    if (lb) then
       dRb = R2 - R1 ; dzb = z2 - z1 ; dfb = f2 - f1
       det = dRa * dzb - dza * dRb
       if (abs(det) > 1e-12_dp * abs(dRa * dzb)) then
          grad_R = (dfa * dzb - dza * dfb) / det
          return
       endif
    endif
    grad_R = dfa / dRa ! no vertical information

    return

  contains

    logical function valid(x)
      real(kind=dp), intent(in) :: x
      if (llog) then
         valid = (x > 0.0_dp)
      else
         valid = .true.
      endif
    end function valid

    real(kind=dp) function val(x)
      real(kind=dp), intent(in) :: x
      if (llog) then
         val = log(x)
      else
         val = x
      endif
    end function val

  end function grad_R

  !***********************************************************

  subroutine disc_potential(Phi)
    ! Gravitational potential of the gas [J/kg] at the ring centres, as the sum of the
    ! potentials of rings:
    !   Phi = -(2 G m / pi) K(k) / sqrt((R+R')^2 + (z-z')^2), k^2 = 4 R R' / ((R+R')^2 + (z-z')^2)
    ! Nearby source cells are split into sub-rings (the kernel is log-singular).
    ! lself_gravity_thin: the mass of each column is put in the midplane.

    real(kind=dp), dimension(n_rad,jmin:nz), intent(out) :: Phi

    integer, parameter :: n_sub_max = 32
    real(kind=dp), dimension(:), allocatable :: m_s, R_s, z_s, a1, a2, b1, b2, ext_R, ext_z
    integer :: n_src, i, j, k, is, i2, j2, n1, n2, s1, s2, alloc_status
    real(kind=dp) :: R, z, d, phi_loc, x1, x2, w, w_sum, Rs, zs, sum_m
    logical :: lsph_cell

    ! Sources: mass [kg] and ring position [AU] of each cell (2D: half mass on each side)
    if (lself_gravity_thin) then
       n_src = n_rad
    else if (l3D) then
       n_src = n_rad * 2 * nz
    else
       n_src = n_rad * 2 * nz
    endif
    allocate(m_s(n_src), R_s(n_src), z_s(n_src), a1(n_src), a2(n_src), b1(n_src), b2(n_src), &
         ext_R(n_src), ext_z(n_src), stat=alloc_status)
    if (alloc_status > 0) call error("Allocation error disc_potential")
    m_s = 0.0_dp

    is = 0
    do i=1, n_rad
       if (lself_gravity_thin) then
          is = is + 1
          sum_m = 0.0_dp
          do j=jmin, nz
             if (j==0) cycle
             do k=1, n_az
                sum_m = sum_m + gas_mass(cell_map(i,j,k))
             enddo
          enddo
          m_s(is) = sum_m * g_to_kg
          R_s(is) = R2d(i,1) ; z_s(is) = 0.0_dp
          if (lspherical) R_s(is) = sqrt(r_lim(i) * r_lim(i-1))
          a1(is) = r_lim(i-1) ; a2(is) = r_lim(i) ; b1(is) = 0.0_dp ; b2(is) = 0.0_dp
          ext_R(is) = a2(is) - a1(is) ; ext_z(is) = 0.0_dp
       else
          do j=-nz, nz
             if (j==0) cycle
             is = is + 1
             j2 = abs(j)
             sum_m = 0.0_dp
             if (l3D) then
                do k=1, n_az
                   sum_m = sum_m + gas_mass(cell_map(i,j,k))
                enddo
             else
                sum_m = 0.5_dp * gas_mass(cell_map(i,j2,1))
             endif
             m_s(is) = sum_m * g_to_kg
             R_s(is) = R2d(i,j2) ; z_s(is) = sign(1.0_dp,real(j,kind=dp)) * abs(z2d(i,j2))
             ! Cell limits: (R,z) on cylindrical grids, (r, z/r) on spherical grids
             a1(is) = r_lim(i-1) ; a2(is) = r_lim(i)
             if (lspherical) then
                b1(is) = w_lim(j2-1) ; b2(is) = w_lim(j2)
                ext_R(is) = a2(is) - a1(is)
                ext_z(is) = a2(is) * (b2(is) - b1(is))
             else
                b1(is) = z_lim(i,j2) ; b2(is) = z_lim(i,j2+1)
                ext_R(is) = a2(is) - a1(is)
                ext_z(is) = b2(is) - b1(is)
             endif
             if (j < 0) then ! lower half: mirror limits
                x1 = b1(is) ; b1(is) = -b2(is) ; b2(is) = -x1
             endif
          enddo
       endif
    enddo
    lsph_cell = lspherical .and. (.not.lself_gravity_thin)

    Phi = 0.0_dp
    !$omp parallel do default(none) schedule(dynamic) collapse(2) &
    !$omp private(i,j,R,z,phi_loc,is,d,n1,n2,s1,s2,w,w_sum,x1,x2,Rs,zs) &
    !$omp shared(n_rad,jmin,nz,R2d,z2d,n_src,m_s,R_s,z_s,a1,a2,b1,b2,ext_R,ext_z,Phi,lsph_cell,lself_gravity_thin)
    do i=1, n_rad
       do j=jmin, nz
          if (j==0) cycle
          R = R2d(i,j) ; z = z2d(i,j)
          phi_loc = 0.0_dp
          do is=1, n_src
             if (m_s(is) <= 0.0_dp) cycle
             d = sqrt((R-R_s(is))**2 + (z-z_s(is))**2)
             n1 = n_sub(ext_R(is), d)
             n2 = n_sub(ext_z(is), d)
             if (lself_gravity_thin) n2 = 1
             if ((n1 == 1) .and. (n2 == 1)) then
                phi_loc = phi_loc + m_s(is) * ring_kernel(R, z, R_s(is), z_s(is))
             else
                ! Sub-rings, weighted by their volume (uniform density in the cell)
                w_sum = 0.0_dp ; x2 = 0.0_dp
                do s1=1, n1
                   x1 = a1(is) + (a2(is) - a1(is)) * (s1 - 0.5_dp) / n1
                   do s2=1, n2
                      if (lself_gravity_thin) then
                         Rs = x1 ; zs = 0.0_dp ; w = x1
                      else if (lsph_cell) then
                         zs = b1(is) + (b2(is) - b1(is)) * (s2 - 0.5_dp) / n2 ! z/r
                         Rs = x1 * sqrt(1.0_dp - zs**2) ; zs = x1 * zs ; w = x1**2
                      else
                         Rs = x1 ; zs = b1(is) + (b2(is) - b1(is)) * (s2 - 0.5_dp) / n2 ; w = x1
                      endif
                      w_sum = w_sum + w
                      x2 = x2 + w * ring_kernel(R, z, Rs, zs)
                   enddo
                enddo
                phi_loc = phi_loc + m_s(is) * x2 / w_sum
             endif
          enddo
          Phi(i,j) = phi_loc
       enddo
    enddo
    !$omp end parallel do

    deallocate(m_s, R_s, z_s, a1, a2, b1, b2, ext_R, ext_z)

    return

  contains

    integer function n_sub(ext, dist)
      ! Number of sub-rings along one direction: the cell size relative to the distance.
      ! Even when the target is within about a cell, so that it is never on a sub-ring.
      real(kind=dp), intent(in) :: ext, dist
      real(kind=dp) :: x
      if (ext <= 0.0_dp) then
         n_sub = 1
         return
      endif
      x = 4.0_dp * ext / max(dist, 1e-3_dp * ext)
      if (x <= 1.0_dp) then
         n_sub = 1
      else
         n_sub = min(n_sub_max, ceiling(x))
         if (dist < ext) n_sub = n_sub + mod(n_sub, 2)
      endif
    end function n_sub

  end subroutine disc_potential

  !***********************************************************

  real(kind=dp) function ring_kernel(R, z, Rs, zs)
    ! Potential per unit mass [J/kg/kg] at (R,z) of a ring at (Rs,zs) [AU]
    real(kind=dp), intent(in) :: R, z, Rs, zs
    real(kind=dp) :: S, y

    S = (R+Rs)**2 + (z-zs)**2
    y = ((R-Rs)**2 + (z-zs)**2) / S ! 1 - k^2
    if (y < 1e-30_dp) then
       ring_kernel = 0.0_dp ! on the ring itself (measure zero)
    else
       ring_kernel = -2.0_dp * Ggrav / pi * elliptic_K(y) / (sqrt(S) * AU_to_m)
    endif

  end function ring_kernel

  !***********************************************************

  real(kind=dp) elemental function elliptic_K(y)
    ! Complete elliptic integral of the first kind K(k) = int_0^pi/2 dt / sqrt(1 - k^2 sin^2 t),
    ! as a function of the complementary parameter y = 1 - k^2, with the arithmetic-geometric
    ! mean: K = pi / (2 AGM(1, sqrt(y)))
    real(kind=dp), intent(in) :: y
    real(kind=dp) :: a, b, a1
    integer :: n

    a = 1.0_dp ; b = sqrt(y)
    do n=1, 60
       if (abs(a-b) <= 1e-15_dp * a) exit
       a1 = 0.5_dp * (a + b)
       b = sqrt(a * b)
       a = a1
    enddo
    elliptic_K = 0.5_dp * pi / a

  end function elliptic_K

end module rotation_curve
