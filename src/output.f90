module output

  use parameters
  use grains
  use temperature
  use radiation_field, only : J0, xJ_abs
  use thermal_emission, only : E_totale, nbre_reemission
  use constants
  use dust_prop
  use molecular_emission
  use dust_ray_tracing, only : n_phot_envoyes, Stokes_ray_tracing, tau_surface_map, stars_map, tau_map
  use utils
  use Voronoi_grid
  use grid
  use fits_utils, only : cfitsWrite, print_error, fits_overwrite
  use wavelengths
  use wavelengths_gas, only : tab_lambda_nm
  use stars, only : E_stars
  use thermal_emission, only : L_packet_th
  use density
  use atom_type, only : n_atoms, atoms, atomtype
  use photon_packets, only : photon_packet

  implicit none
  save

  real(kind=dp), dimension(:,:,:,:,:,:), allocatable :: STOKEI, STOKEQ, STOKEU, STOKEV !id,lambda,x,y,n_thet,n_phi
  real(kind=dp), dimension(:,:,:,:,:,:), allocatable :: STOKEI_star, STOKEI_star_scat, STOKEI_disk, STOKEI_disk_scat
  real, dimension(:,:,:,:,:), allocatable :: stoke_io ! x,y, theta, phi, type

  real(kind=dp), dimension(:,:,:,:), allocatable :: sed, n_phot_sed, sed_u, sed_q, sed_v
  real(kind=dp), dimension(:,:,:,:), allocatable, target :: sed_star, sed_star_scat, sed_disk, sed_disk_scat!id,lambda,n_thet,n_phi,x,y
  real, dimension(:,:,:), allocatable :: sed1_io
  real, dimension(:,:,:,:), allocatable :: sed2_io
  real, dimension(:,:), allocatable :: wave2_io

  real(kind=dp), dimension(:,:,:), allocatable :: disk_origin
  real(kind=dp), dimension(:,:), allocatable :: star_origin

  ! Line transfer
  real, dimension(:,:,:,:,:,:), allocatable :: spectrum ! speed,trans,thetai,phi,x,y
  real, dimension(:,:,:,:,:), allocatable :: continu ! trans,thetai,phi,x,y
  real(kind=dp), allocatable, dimension(:,:,:,:) :: Flux_total !total flux  when line transfer ("high resolution SED")


  real(kind=dp) :: sin_disk, cos_disk


  contains

!**********************************************************************

function cube_ext()
  ! Extension of the images and line cubes: .fits (default), or .fits.gz with -gzip (lgzip_cubes)
  character(len=8) :: cube_ext

  if (lgzip_cubes) then
     cube_ext = ".fits.gz"
  else
     cube_ext = ".fits"
  endif

end function cube_ext

subroutine allocate_mc_images()

  integer :: alloc_status

  allocate(STOKE_io(npix_x,npix_y,capt_debut:capt_fin,N_phi,N_type_flux), stat=alloc_status)
  if (alloc_status > 0) call error( 'Allocation error STOKE_io')
  STOKE_io = 0.0

  allocate(STOKEI(n_lambda,npix_x,npix_y,capt_debut:capt_fin,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error STOKEI')
  STOKEI = 0.0

  if (lsepar_pola) then
     allocate(STOKEQ(n_lambda,npix_x,npix_y,capt_debut:capt_fin,N_phi,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error STOKEQ')
     STOKEQ = 0.0

     allocate(STOKEU(n_lambda,npix_x,npix_y,capt_debut:capt_fin,N_phi,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error STOKEU')
     STOKEU=0.0

     allocate(STOKEV(n_lambda,npix_x,npix_y,capt_debut:capt_fin,N_phi,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error STOKEV')
     STOKEV = 0.0
  endif

  if (lsepar_contrib) then
     allocate(STOKEI_star(n_lambda,npix_x,npix_y,capt_debut:capt_fin,N_phi,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error STOKEI_star')
     STOKEI_star = 0.0

     allocate(STOKEI_star_scat(n_lambda,npix_x,npix_y,capt_debut:capt_fin,N_phi,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error STOKEI_star_scat')
     STOKEI_star_scat = 0.0

     allocate(STOKEI_disk(n_lambda,npix_x,npix_y,capt_debut:capt_fin,N_phi,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error STOKEI_disk')
     STOKEI_disk = 0.0

     allocate(STOKEI_disk_scat(n_lambda,npix_x,npix_y,capt_debut:capt_fin,N_phi,nb_proc), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error STOKEI_disk_scat')
     STOKEI_disk_scat = 0.0
  endif !lsepar

  cos_disk = cos(ang_disque * deg_to_rad)
  sin_disk = sin(ang_disque * deg_to_rad)

  return

end subroutine allocate_mc_images

!**********************************************************************

subroutine allocate_sed()

  integer :: alloc_status

  allocate(sed(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed')
  sed = 0.0

  allocate(sed_q(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed_q')
  sed_q = 0.0

  allocate(sed_u(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed_u')
  sed_u = 0.0

  allocate(sed_v(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed_v')
  sed_v = 0.0

  allocate(sed_star(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed_star')
  sed_star = 0.0

  allocate(sed_star_scat(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed_star_scat')
  sed_star_scat = 0.0

  allocate(sed_disk(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed_disk')
  sed_disk = 0.0

  allocate(sed_disk_scat(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed_disk_scat')
  sed_disk_scat = 0.0

  allocate(n_phot_sed(n_lambda,N_thet,N_phi,nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error n_phot_sed')
  n_phot_sed = 0.0

  allocate(sed1_io(n_lambda,N_thet,N_phi),sed2_io(n_lambda,N_thet,N_phi,9),wave2_io(n_lambda,2), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error sed_io')
  sed1_io=0.0
  sed2_io=0.0
  wave2_io=0.0

  return

end subroutine allocate_sed

!**********************************************************************

subroutine deallocate_sed()

  deallocate(sed,sed_q,sed_u,sed_v)
  deallocate(sed_star,sed_star_scat,sed_disk,sed_disk_scat,n_phot_sed)
  deallocate(sed1_io,sed2_io,wave2_io)

  return

end subroutine deallocate_sed

!**********************************************************************

subroutine reset_sed()
  ! SED arrays accumulate additively in capteur, so they must be zeroed
  ! before each step-1 calculation and once step 1 has been written,
  ! otherwise step 2 (lsed_complete) inherits the step-1 photons.

  sed=0.0; sed_q=0.0 ; sed_u=0.0 ; sed_v=0.0
  n_phot_sed=0.0; n_phot_envoyes=0.0
  sed_star=0.0 ; sed_star_scat=0.0 ; sed_disk=0.0 ; sed_disk_scat=0.0

  return

end subroutine reset_sed

!**********************************************************************

subroutine allocate_mol_maps(imol)

  integer, intent(in) :: imol

  integer :: alloc_status, n_speed_rt, nTrans_raytracing

  n_speed_rt = mol(imol)%n_speed_rt
  nTrans_raytracing = mol(imol)%nTrans_raytracing

 if (npix_x_save > 1) then
     RT_line_method = 2 ! creation of a map with square pixels
     npix_x = npix_x_save ; npix_y = npix_y_save ! we update the value after the SED calculation

     write(*,*) "WARNING : memory size if lots of pixels"
     allocate(spectrum(npix_x,npix_y,n_speed_rt,nTrans_raytracing,RT_n_incl,RT_n_az), &
          continu(npix_x,npix_y,nTrans_raytracing,RT_n_incl,RT_n_az), stars_map(npix_x,npix_y,1), stat=alloc_status)
  else
     RT_line_method = 1 ! use of circular pixels
     allocate(spectrum(1,1,n_speed_rt,nTrans_raytracing,RT_n_incl,RT_n_az), &
          continu(1,1,nTrans_raytracing,RT_n_incl,RT_n_az), stars_map(1,1,1), stat=alloc_status)
  endif
  if (alloc_status > 0) call error('Allocation error spectrum')
  spectrum=0.0
  continu=0.0
  stars_map=0.0

  return

end subroutine allocate_mol_maps

!**********************************************************************

subroutine allocate_atom_maps()
  !There is a single file for each transition
  !because this file can be pretty large.
  !The total flux is allocated also if the sed mode is on.

  integer :: alloc_status, max_lambda, max_trans
  integer :: n, k, ilevel, jlevel, kr

  max_lambda = n_lambda!max lambda_per_line
  max_trans = 1!maxval( atoms(:)%p%nTrans_raytracing )

 if (RT_line_method > 1) then
     if (RT_line_method==2) then
      npix_x = npix_x_save ; npix_y = npix_y_save
     else
      !for testing
      npix_x = 12*4**(healpix_lorder) ; npix_y = 1
     endif
     do n=1, n_atoms
     	if (atoms(n)%p%lline) then
     		do k=1, atoms(n)%p%nTrans_raytracing
     			ilevel = atoms(n)%p%i_Trans_rayTracing(k)
         	jlevel = atoms(n)%p%j_Trans_rayTracing(k)
            kr = atoms(n)%p%ij_to_trans(ilevel,jlevel)
     			max_lambda = atoms(n)%p%lines(kr)%Nlambda
     			allocate(atoms(n)%p%lines(kr)%map(npix_x,npix_y,max_lambda,RT_n_incl,RT_n_az),stat=alloc_status)
     			atoms(n)%p%lines(kr)%map = 0.0_dp
     		enddo
     	endif
     enddo
  elseif (RT_line_method==1) then
     allocate(flux_total(n_lambda, RT_n_incl, RT_n_az, nb_proc),stat=alloc_status)
     flux_total = 0.0_dp
  else
   call error("(allocate_atom_maps) RT_line_method undefined!")
  endif
  if (alloc_status > 0) call error('Allocation error atom_maps')

  return

end subroutine allocate_atom_maps

subroutine deallocate_atom_maps()
	integer :: n,kr

	if (allocated(flux_total)) deallocate(flux_total)

	do n=1,n_atoms
		if (atoms(n)%p%lline) then
			do kr=1, atoms(n)%p%Nline
				if (allocated(atoms(n)%p%lines(kr)%map)) deallocate(atoms(n)%p%lines(kr)%map)
			enddo
		endif
	enddo

	return

end subroutine deallocate_atom_maps

!**********************************************************************

subroutine deallocate_mol_maps()

  deallocate(spectrum,continu)
  return

end subroutine deallocate_mol_maps

!**********************************************************************

subroutine allocate_origin()

  integer :: alloc_status

  if (allocated(disk_origin)) deallocate(disk_origin, star_origin)
  allocate(disk_origin(n_lambda2, n_cells, nb_proc), star_origin(n_lambda2, nb_proc), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error disk_origin')
  disk_origin = 0.0
  star_origin = 0.0

  return

end subroutine allocate_origin

!**********************************************************************

subroutine deallocate_origin()

  deallocate(disk_origin, star_origin)
  return

end subroutine deallocate_origin

!**********************************************************************

subroutine capteur(id, pkt, capt)
  ! Bins an escaping packet in the SED or image (direction, position, wavelength, origin)

  implicit none

  integer, intent(in) :: id
  type(photon_packet), intent(in) :: pkt
  integer, intent(out) :: capt

  real(kind=dp), dimension(4)  :: stok
  real(kind=dp) ::  x1,y1,z1,u1,v1,w1, xprim, yprim, zprim, ytmp, ztmp, size_pix
  integer :: c_phi, imap1, jmap1, imap2, jmap2, deltapix_x, deltapix_y, maxigrid


  associate(lambda => pkt%lambda, icell => pkt%icell, xin => pkt%x, yin => pkt%y, zin => pkt%z, &
       uin => pkt%u, vin => pkt%v, win => pkt%w, stokin => pkt%Stokes, &
       flag_star => pkt%flag_star, flag_scatt => pkt%flag_scatt)

  maxigrid = max(npix_x, npix_y)
  if (npix_x == npix_y) then
     deltapix_x = 1
     deltapix_y = 1
  else if (npix_x > npix_y) then
     deltapix_x = 1
     deltapix_y = 1 - (npix_x/2) + (npix_y/2)
  else
     deltapix_x = 1 - (npix_y/2) + (npix_x/2)
     deltapix_y = 1
  endif
  size_pix=maxigrid/map_size


  x1=xin ; y1=yin ; z1=zin
  u1=uin ; v1=vin ; w1=win
  stok=stokin

  ! Use of central symmetry
  if (w1 < 0.0) then
     if (l_sym_centrale) then
        x1 = -x1
        y1 = -y1
        z1 = -z1
        u1 = -u1
        v1 = -v1
        w1 = -w1
        ! a reflection reverses the handedness: U and V change sign
        stok(3) = -stok(3)
        stok(4) = -stok(4)
     else
        return
     endif
  endif

  !* Selection angle theta
  CAPT=int(( -1.0*W1 + 1.0 ) * N_thet) + 1
  if (CAPT == (N_thet+1)) then
     CAPT = N_thet
  endif

  ! Packet origin
  if (lorigine) then
     if (capt == capt_interet) then
        if (flag_star) then
           star_origin(lambda,id) = star_origin(lambda,id) + stok(1)
        else
           disk_origin(lambda, icell,id) = disk_origin(lambda, icell, id) + stok(1)
        endif
     endif
  endif

  ! If we do not keep the MC map, we do not care about the pixels, etc
  if (lmono0 .and. .not.loutput_mc) return

  if (lonly_capt_interet) then
     if ((capt > capt_sup).or.(capt < capt_inf)) return
  endif

  if (l_sym_axiale) then ! axial symmetry of the system
     ! Use of East-West symmetry
     ! (the wall centre is in direction u)
     if (v1 < 0.0) then
        v1 = - v1
        y1 = - y1
        ! mirror: U and V change sign
        stok(3) = -stok(3)
        stok(4) = -stok(4)
     endif
     ! Selection of angle phi
     ! (atan2 returns [-Pi,Pi] but here [0,Pi] since v1 > 0)
     if (w1==1.0) then
        c_phi=1
     else
        c_phi = int(atan2(v1,u1)/pi*N_phi) + 1
     endif
  else !l_sym_axiale
     ! No symmetry: look between 0 and 2Pi
     if (w1==1.0) then
        c_phi=1
     else
        c_phi = int(modulo(atan2(U1,V1)+pi/2,2*real(pi,kind=dp))/(2*pi)*N_phi) + 1
     endif
  endif !l_sym_axiale

  if (c_phi == (N_phi + 1)) then
     c_phi = N_phi
  elseif (c_phi==0) then
     c_phi=1
  endif

  if (lmono0) then ! Map creation
     !*****************************************************
     !*----DETERMINATION DE LA POSITION SUR LA CARTE
     !*----IL FAUT FAIRE UNE ROTATION DU POINT
     !* (X1,Y1,Z1) to bring the coordinates back to
     !*    LE SYSTEME OU (U1,V1,W1)=(1,0,0)
     !*
     !*    utilisation de la symetrie gauche-droite pour
     !*    produire une demi-carte seulement, dans les
     !*    "yprim positifs"
     !*****************************************************

     call ROTATION(X1,Y1,Z1,u1,v1,w1,XPRIM,YPRIM,ZPRIM)

     !*     LA CARTE NPIX_X * NPIX_Y EST PRODUITE DANS LE PLAN Y'Z'
     !*
     !*     utilisation de la symetrie gauche-droite, selon l'axe Y'
     !*     changement de yprim -> -yprim si yprim<0
     !*
     !        if (YPRIM < 0.0) then
     !           YPRIM = -YPRIM
     !           STOK(3,1) = -STOK(3,1)
     !        endif

     !        IMAP = int(((YPRIM / size_neb) * NPIX_Y / 2.) + 0.5) + 1
     !        if (IMAP <= 0 ) IMAP = 1
     !        if (IMAP >= (NPIX_X + 1)) IMAP = NPIX_X

     ! Possible rotation of the disk
     ytmp = yprim
     ztmp = zprim
     yprim = ytmp * cos_disk + ztmp * sin_disk
     zprim = ztmp * cos_disk - ytmp * sin_disk

     IMAP1 = int((YPRIM*zoom + 0.5*map_size)*size_pix) + deltapix_x
     if (IMAP1 <= 0 ) return !cycle photon
     if (IMAP1 > NPIX_X)  return !cycle photon

     JMAP1 = int((ZPRIM*zoom + 0.5*map_size)*size_pix)  + deltapix_y
     if (JMAP1 <= 0) return !cycle photon
     if (JMAP1 > NPIX_Y) return !cycle photon

     if (l_sym_ima) then
        ! 1/2 photon
        STOKEI(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEI(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)

        if (lsepar_pola) then
           STOKEQ(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEQ(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(2)
           STOKEU(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEU(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(3)
           STOKEV(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEV(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(4)
        endif

        if (lsepar_contrib) then
           if (flag_star) then ! stellar photon
              if (flag_scatt) then
                 STOKEI_star_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                      STOKEI_star_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)
              else
                 STOKEI_star(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                      STOKEI_star(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)
              endif
           else ! thermal photon
              if (flag_scatt) then
                 STOKEI_disk_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                      STOKEI_disk_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)
              else
                 STOKEI_disk(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                      STOKEI_disk(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)
              endif
           endif ! photon type
        endif !lsepar

        ! 1/2 symmetrical photon
        ytmp = - ytmp
        yprim = ytmp * cos_disk - ztmp * sin_disk
        zprim = ztmp * cos_disk + ytmp * sin_disk

        IMAP2 = int((YPRIM*zoom + 0.5*map_size)*size_pix)  + deltapix_x
        if (IMAP2 <= 0 ) return !cycle photon
        if (IMAP2 > NPIX_X)  return !cycle photon


        JMAP2 = int((ZPRIM*zoom + 0.5*map_size)*size_pix)  + deltapix_y
        if (JMAP2 <= 0) return !cycle photon
        if (JMAP2 > NPIX_Y) return !cycle photon


        if ((IMAP1==IMAP2).and.(JMAP1==JMAP2)) then ! No symmetry: we are in the same pixel
           ! add the 2nd half of the photon
           STOKEI(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEI(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)

           if (lsepar_pola) then
              STOKEQ(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEQ(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(2)
              STOKEU(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEU(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(3)
              STOKEV(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEV(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(4)
           endif

           if (lsepar_contrib) then
              if (flag_star) then ! stellar photon
                 if (flag_scatt) then
                    STOKEI_star_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                         STOKEI_star_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)
                 else
                    STOKEI_star(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                         STOKEI_star(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)
                 endif
              else ! thermal photon
                 if (flag_scatt) then
                    STOKEI_disk_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                         STOKEI_disk_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)
                 else
                    STOKEI_disk(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                         STOKEI_disk(lambda,IMAP1,JMAP1,capt,c_phi,id) + 0.5 * STOK(1)
                 endif
              endif ! photon type
           endif ! lsepar
        else ! symetrie
           ! add the 2nd half of the photon to the opposite pixel using Stokes vector symmetry
           STOKEI(lambda,IMAP2,JMAP2,capt,c_phi,id) = STOKEI(lambda,IMAP2,JMAP2,capt,c_phi,id) + 0.5 * STOK(1)

           if (lsepar_pola) then
              STOKEQ(lambda,IMAP2,JMAP2,capt,c_phi,id) = STOKEQ(lambda,IMAP2,JMAP2,capt,c_phi,id) + 0.5 * STOK(2)
              STOKEU(lambda,IMAP2,JMAP2,capt,c_phi,id) = STOKEU(lambda,IMAP2,JMAP2,capt,c_phi,id) - 0.5 * STOK(3)
              STOKEV(lambda,IMAP2,JMAP2,capt,c_phi,id) = STOKEV(lambda,IMAP2,JMAP2,capt,c_phi,id) - 0.5 * STOK(4) ! mirror: -V
           endif

           if (lsepar_contrib) then
              if (flag_star) then ! stellar photon
                 if (flag_scatt) then
                    STOKEI_star_scat(lambda,IMAP2,JMAP2,capt,c_phi,id) = &
                         STOKEI_star_scat(lambda,IMAP2,JMAP2,capt,c_phi,id) + 0.5 * STOK(1)
                 else
                    STOKEI_star(lambda,IMAP2,JMAP2,capt,c_phi,id) = &
                         STOKEI_star(lambda,IMAP2,JMAP2,capt,c_phi,id) + 0.5 * STOK(1)
                 endif
              else ! thermal photon
                 if (flag_scatt) then
                    STOKEI_disk_scat(lambda,IMAP2,JMAP2,capt,c_phi,id) = &
                         STOKEI_disk_scat(lambda,IMAP2,JMAP2,capt,c_phi,id) + 0.5 * STOK(1)
                 else
                    STOKEI_disk(lambda,IMAP2,JMAP2,capt,c_phi,id) = &
                         STOKEI_disk(lambda,IMAP2,JMAP2,capt,c_phi,id) + 0.5 * STOK(1)
                 endif
              endif ! photon type
           endif !lsepar
        endif
     else
        ! No symmetry
        STOKEI(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEI(lambda,IMAP1,JMAP1,capt,c_phi,id) + STOK(1)

        if (lsepar_pola) then
           STOKEQ(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEQ(lambda,IMAP1,JMAP1,capt,c_phi,id) + STOK(2)
           STOKEU(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEU(lambda,IMAP1,JMAP1,capt,c_phi,id) + STOK(3)
           STOKEV(lambda,IMAP1,JMAP1,capt,c_phi,id) = STOKEV(lambda,IMAP1,JMAP1,capt,c_phi,id) + STOK(4)
        endif
        if (lsepar_contrib) then
           if (flag_star) then ! stellar photon
              if (flag_scatt) then
                 STOKEI_star_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                      STOKEI_star_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) + STOK(1)
              else
                 STOKEI_star(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                      STOKEI_star(lambda,IMAP1,JMAP1,capt,c_phi,id) + STOK(1)
              endif
           else ! thermal photon
              if (flag_scatt) then
                 STOKEI_disk_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                      STOKEI_disk_scat(lambda,IMAP1,JMAP1,capt,c_phi,id) + STOK(1)
              else
                 STOKEI_disk(lambda,IMAP1,JMAP1,capt,c_phi,id) = &
                      STOKEI_disk(lambda,IMAP1,JMAP1,capt,c_phi,id) + STOK(1)
              endif
           endif ! photon type
        endif !lsepar
     endif

  else ! SED calculation
     sed(lambda,capt,c_phi,id) = sed(lambda,capt,c_phi,id) + stok(1)
     sed_q(lambda,capt,c_phi,id) = sed_q(lambda,capt,c_phi,id) + stok(2)
     sed_u(lambda,capt,c_phi,id) = sed_u(lambda,capt,c_phi,id) + stok(3)
     sed_v(lambda,capt,c_phi,id) = sed_v(lambda,capt,c_phi,id) + stok(4)
     n_phot_sed(lambda,capt,c_phi,id) = n_phot_sed(lambda,capt,c_phi,id) + 1.0_dp
     if (flag_star) then ! stellar photon
        if (flag_scatt) then
           sed_star_scat(lambda,capt,c_phi,id) = sed_star_scat(lambda,capt,c_phi,id) + stok(1)
        else
           sed_star(lambda,capt,c_phi,id) = sed_star(lambda,capt,c_phi,id) + stok(1)
        endif
     else ! thermal photon
        if (flag_scatt) then
           sed_disk_scat(lambda,capt,c_phi,id) = sed_disk_scat(lambda,capt,c_phi,id) + stok(1)
        else
           sed_disk(lambda,capt,c_phi,id) = sed_disk(lambda,capt,c_phi,id) + stok(1)
        endif
     endif ! photon type
  endif

  end associate
  return

end subroutine capteur

!**********************************************************************

subroutine write_stokes_fits()

  implicit none

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: group,fpixel,nelements, id

  integer :: lambda=1

  character(len = 512) :: filename
  logical :: simple, extend

  real, dimension(n_lambda) :: n_sent_photons
  real :: factor, pixel_scale_x, pixel_scale_y

  real :: o_star, frac_star, somme_disk
  real, dimension(n_cells) :: o_disk

  real(kind=dp) :: cos_disk_x2, sin_disk_x2

  cos_disk_x2 = cos(2.* ang_disque * deg_to_rad)
  sin_disk_x2 = sin(2.* ang_disque * deg_to_rad)

  if (lorigine) then

     o_star = sum(star_origin(1,:))
     o_disk(:) = sum(disk_origin(1,:,:), dim=2)
     somme_disk = sum(o_disk)
     frac_star = o_star / (o_star+somme_disk)
     if (somme_disk > tiny_real) o_disk=o_disk/somme_disk


     filename = trim(data_dir)//"/origin.fits.gz"
      !  Get an unused Logical Unit Number to use to open the FITS file.
     status=0
     call ftgiou (unit,status)

      !  Create the new empty FITS file.
     blocksize=1
     call ftinit(unit,fits_overwrite(filename),blocksize,status)

      !  Initialize parameters about the FITS image
     simple=.true.
      ! the - sign means we write reals in the fits
     bitpix=-32
     extend=.true.

     naxis=1
     naxes(1)=n_cells

     ! Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

      !  Write the array to the FITS file.
     group=1
     fpixel=1
     nelements=naxes(1)

      ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,o_disk,status)

      !  Close the file and free the unit number.
     call ftclos(unit, status)
     call ftfiou(unit, status)

      !  Check for any error, and if so print out error messages
     if (status > 0) call print_error(status)
  endif



  filename = trim(data_dir)//"/MC"//trim(cube_ext())

  stoke_io(:,:,:,:,:)=0.0
  do id=1, nb_proc
     stoke_io(:,:,:,:,1)=stoke_io(:,:,:,:,1)+stokei(lambda,:,:,:,:,id)
  enddo
  deallocate(stokei)

  if (lsepar_pola) then
     do id=1, nb_proc
        if (abs(ang_disque) > 0.) then ! Rotation Q and U
           stoke_io(:,:,:,:,2)=stoke_io(:,:,:,:,2) + stokeq(lambda,:,:,:,:,id) * cos_disk_x2 + &
                stokeu(lambda,:,:,:,:,id) * sin_disk_x2
           stoke_io(:,:,:,:,3)=stoke_io(:,:,:,:,3) - stokeq(lambda,:,:,:,:,id) * sin_disk_x2 + &
                stokeu(lambda,:,:,:,:,id) * cos_disk_x2
        else ! No need for rotation
           stoke_io(:,:,:,:,2)=stoke_io(:,:,:,:,2)+stokeq(lambda,:,:,:,:,id)
           stoke_io(:,:,:,:,3)=stoke_io(:,:,:,:,3)+stokeu(lambda,:,:,:,:,id)
        endif
        stoke_io(:,:,:,:,4)=stoke_io(:,:,:,:,4)+stokev(lambda,:,:,:,:,id)
     enddo
     deallocate(stokeq,stokeu,stokev)
  endif

  if (lsepar_contrib) then
     do id=1, nb_proc
        stoke_io(:,:,:,:,n_Stokes+1)=stoke_io(:,:,:,:,n_Stokes+1)+stokei_star(lambda,:,:,:,:,id)
        stoke_io(:,:,:,:,n_Stokes+2)=stoke_io(:,:,:,:,n_Stokes+2)+stokei_star_scat(lambda,:,:,:,:,id)
        stoke_io(:,:,:,:,n_Stokes+3)=stoke_io(:,:,:,:,n_Stokes+3)+stokei_disk(lambda,:,:,:,:,id)
        stoke_io(:,:,:,:,n_Stokes+4)=stoke_io(:,:,:,:,n_Stokes+4)+stokei_disk_scat(lambda,:,:,:,:,id)
     enddo
     deallocate(stokei_star,stokei_star_scat,stokei_disk,stokei_disk_scat)
  endif

  status=0


  lambda=1
  n_sent_photons(lambda) = real(sum(n_phot_envoyes(lambda,:)))
  E_totale(lambda) = E_totale(lambda)/n_sent_photons(lambda)
  factor = E_totale(lambda) * tab_lambda(lambda) * 1.0e-6
  stoke_io = stoke_io * factor

  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou ( unit, status )

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  naxis=5
  naxes(1)=npix_x
  naxes(2)=npix_y
  naxes(3)=N_incl
  naxes(4)=N_phi
  naxes(5)=N_type_flux

  extend=.true.

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)


  ! Write  optional keywords to the header
  !  wavelength
  call ftpkyd(unit,'WAVE',tab_lambda(lambda),-7,'wavelength [microns]',status)

  ! RA, DEC, reference pixel & pixel scale in degrees
  call ftpkys(unit,'CTYPE1',"RA---TAN",' ',status)
  call ftpkye(unit,'CRVAL1',0.,-7,'RAD',status)
  call ftpkyj(unit,'CRPIX1',npix_x/2+1,'',status)
  pixel_scale_x = -map_size / (npix_x * distance * zoom) * arcsec_to_deg ! astronomy oriented (negative)
  call ftpkye(unit,'CDELT1',pixel_scale_x,-7,'pixel scale x [deg]',status)

  call ftpkys(unit,'CTYPE2',"DEC--TAN",' ',status)
  call ftpkye(unit,'CRVAL2',0.,-7,'DEC',status)
  call ftpkyj(unit,'CRPIX2',npix_y/2+1,'',status)
  pixel_scale_y = map_size / (npix_y * distance * zoom) * arcsec_to_deg
  call ftpkye(unit,'CDELT2',pixel_scale_y,-7,'pixel scale y [deg]',status)
  call ftpkys(unit,'BUNIT',"W.m-2.pixel-1",'lambda.F_lambda',status)

  call ftpkys(unit,'FLUX_1',"I = total flux",' ',status)
  if (lsepar_pola) then
     call ftpkys(unit,'FLUX_2',"Q",' ',status)
     call ftpkys(unit,'FLUX_3',"U",' ',status)
     call ftpkys(unit,'FLUX_4',"V",' ',status)
  endif
  if (lsepar_contrib) then
     if (lsepar_pola) then
        call ftpkys(unit,'FLUX_5',"direct star light",' ',status)
        call ftpkys(unit,'FLUX_6',"scattered star light",' ',status)
        call ftpkys(unit,'FLUX_7',"direct thermal emission",' ',status)
        call ftpkys(unit,'FLUX_8',"scattered thermal emssion",' ',status)
     else
        call ftpkys(unit,'FLUX_2',"direct star light",' ',status)
        call ftpkys(unit,'FLUX_3',"scattered star light",' ',status)
        call ftpkys(unit,'FLUX_4',"direct thermal emission",' ',status)
        call ftpkys(unit,'FLUX_5',"scattered thermal emssion",' ',status)
     endif
  endif

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)*naxes(5)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,stoke_io,status)

  ! Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  ! Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine write_stokes_fits

!***********************************************************

subroutine ecriture_map_ray_tracing()

  implicit none

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: i,j,group,fpixel,nelements, alloc_status, xcenter, lambda, itype, ntypes, ibin, iaz

  character(len = 512) :: filename
  logical :: simple, extend
  real :: pixel_scale_x, pixel_scale_y, W2m2_to_Jy, Q, U, factor
  real(kind=dp) :: sin_disk, cos_disk, cos_disk_x2, sin_disk_x2



  ! Dynamic allocation to use stack
  real, dimension(:,:,:,:,:), allocatable :: image
  real, dimension(:,:,:,:), allocatable :: image_casa

  if (lcasa) then
     if (lsepar_pola) then
        allocate(image_casa(npix_x, npix_y, 4, 1), stat=alloc_status) ! 3rd axis: pola, 4th axis: frequency
     else
        allocate(image_casa(npix_x, npix_y, 1, 1), stat=alloc_status) ! 3rd axis: pola, 4th axis: frequency
     endif
     if (alloc_status > 0) call error('Allocation error RT image_casa')
     image_casa = 0.0 ;
  else
     allocate(image(npix_x, npix_y, RT_n_incl, RT_n_az, N_type_flux), stat=alloc_status)
     if (alloc_status > 0) call error('Allocation error RT image')
     image = 0.0 ;
  endif

  cos_disk = cos(ang_disque * deg_to_rad)
  sin_disk = sin(ang_disque * deg_to_rad)
  cos_disk_x2 = cos(2.* ang_disque * deg_to_rad)
  sin_disk_x2 = sin(2.* ang_disque * deg_to_rad)

  lambda=1
  filename = trim(data_dir)//"/RT"//trim(cube_ext())

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit, status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  group=1
  fpixel=1
  extend=.true.
  bitpix=-32

  if (lcasa) then
     naxis=4
     naxes(1)=npix_x
     naxes(2)=npix_y
     naxes(3)= 1 ! pola
     naxes(4)=1 ! freq
     nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)
  else
     naxis=5
     naxes(1)=npix_x
     naxes(2)=npix_y
     naxes(3)= RT_n_incl
     naxes(4)= RT_n_az
     naxes(5)=N_type_flux
     nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)*naxes(5)
  endif

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  !  wavelength
  call ftpkyd(unit,'WAVE',tab_lambda(lambda),-7,'wavelength [microns]',status)

  ! RA, DEC, reference pixel & pixel scale in degrees
  call ftpkys(unit,'CTYPE1',"RA---TAN",' ',status)
  call ftpkye(unit,'CRVAL1',0.,-7,'RAD',status)
  call ftpkyj(unit,'CRPIX1',npix_x/2+1,'',status)
  pixel_scale_x = -map_size / (npix_x * distance * zoom) * arcsec_to_deg ! astronomy oriented (negative)
  call ftpkye(unit,'CDELT1',pixel_scale_x,-7,'pixel scale x [deg]',status)
  call ftpkys(unit,'CUNIT1',"deg",'',status)

  call ftpkys(unit,'CTYPE2',"DEC--TAN",' ',status)
  call ftpkye(unit,'CRVAL2',0.,-7,'DEC',status)
  call ftpkyj(unit,'CRPIX2',npix_y/2+1,'',status)
  pixel_scale_y = map_size / (npix_y * distance * zoom) * arcsec_to_deg
  call ftpkye(unit,'CDELT2',pixel_scale_y,-7,'pixel scale y [deg]',status)
  call ftpkys(unit,'CUNIT2',"deg",'',status)

  if (lcasa) then
     call ftpkys(unit,'BUNIT',"JY/PIXEL",'',status)
     call ftpkyd(unit,'RESTFREQ',c_light/(tab_lambda(lambda)*1e-6),-14,'Hz',status)
     call ftpkys(unit,'BTYPE',"Intensity",' ',status)

     ! 3rd axis
     call ftpkys(unit,'CTYPE3',"STOKES",' ',status)
     call ftpkye(unit,'CRVAL3',1.0,-7,'',status)
     call ftpkye(unit,'CDELT3',1.0,-7,'',status)
     call ftpkyj(unit,'CRPIX3',1,'',status)
     call ftpkys(unit,'CUNIT3',"",'',status)

     ! 4th axis
     call ftpkys(unit,'CTYPE4',"FREQ",' ',status)
     call ftpkyd(unit,'CRVAL4',c_light/(tab_lambda(lambda)*1e-6),-14,'Hz',status)
     call ftpkye(unit,'CDELT4',2e9,-7,'Hz',status) ! 2GHz by default
     call ftpkyj(unit,'CRPIX4',0,'',status)
     call ftpkys(unit,'CUNIT4',"Hz",'',status)
  else
     if (lJy) then
        call ftpkys(unit,'BUNIT',"Jy.pixel-1",'F_nu',status)
     else
        call ftpkys(unit,'BUNIT',"W.m-2.pixel-1",'lambda.F_lambda',status)
     endif
  endif

  call ftpkys(unit,'FLUX_1',"I = total flux",' ',status)
  if (lsepar_pola) then
     call ftpkys(unit,'FLUX_2',"Q",' ',status)
     call ftpkys(unit,'FLUX_3',"U",' ',status)
     call ftpkys(unit,'FLUX_4',"V",' ',status)
  endif
  if (lsepar_contrib) then
     if (lsepar_pola) then
        call ftpkys(unit,'FLUX_5',"direct star light",' ',status)
        call ftpkys(unit,'FLUX_6',"scattered star light",' ',status)
        call ftpkys(unit,'FLUX_7',"direct thermal emission",' ',status)
        call ftpkys(unit,'FLUX_8',"scattered thermal emssion",' ',status)
     else
        call ftpkys(unit,'FLUX_2',"direct star light",' ',status)
        call ftpkys(unit,'FLUX_3',"scattered star light",' ',status)
        call ftpkys(unit,'FLUX_4',"direct thermal emission",' ',status)
        call ftpkys(unit,'FLUX_5',"scattered thermal emssion",' ',status)
     endif
  endif

  !----- Images
  ! Loops because sum directly does not work (ifort sur mac)
  if (lcasa) then
     if (lsepar_pola) then
        ntypes=4 ;
     else
        ntypes=1
     endif
        ibin=1 ; iaz = 1

     W2m2_to_Jy = 1e26 * (tab_lambda(lambda)*1e-6)/c_light;

     do itype=1,ntypes
        do j=1,npix_y
           do i=1,npix_x
              image_casa(i,j,itype,1) = sum(Stokes_ray_tracing(lambda,i,j,ibin,iaz,itype,:)) * W2m2_to_Jy
           enddo !i
        enddo !j
     enddo ! itype

     if (l_sym_ima) then
        xcenter = npix_x/2 + modulo(npix_x,2)
        do i=xcenter+1,npix_x
           image_casa(i,:,1,1) = image_casa(npix_x-i+1,:,1,1)

           if (lsepar_pola) then
              image_casa(i,:,2,1) = image_casa(npix_x-i+1,:,2,1)
              image_casa(i,:,3,1) = - image_casa(npix_x-i+1,:,3,1)
              image_casa(i,:,4,1) = - image_casa(npix_x-i+1,:,4,1) ! mirror: U and V change sign
           endif
        enddo
     endif

     ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,image_casa,status)
  else ! non-casa mode
     if (lJy) then
        factor = 1e26 * (tab_lambda(lambda)*1e-6)/c_light;
     else
        factor = 1.0
     endif

     type_loop : do itype=1,N_type_flux
        do ibin=1,RT_n_incl
           do iaz=1,RT_n_az
              do j=1,npix_y
                 do i=1,npix_x
                    if (lsepar_pola) then
                       if (itype==2) then
                          Q = sum(Stokes_ray_tracing(lambda,i,j,ibin,iaz,2,:)) * factor
                          U = sum(Stokes_ray_tracing(lambda,i,j,ibin,iaz,3,:)) * factor
                          image(i,j,ibin,iaz,2) = Q * cos_disk_x2 + U * sin_disk_x2
                          image(i,j,ibin,iaz,3) = - Q * sin_disk_x2 + U * cos_disk_x2
                       else if (itype==3) then ! itype 3 already done together with itype 2
                          cycle type_loop
                       else ! Other images do not need rotation
                          image(i,j,ibin,iaz,itype) = sum(Stokes_ray_tracing(lambda,i,j,ibin,iaz,itype,:)) * factor
                       endif
                    else ! No need for rotation when there is no pola
                       image(i,j,ibin,iaz,itype) = sum(Stokes_ray_tracing(lambda,i,j,ibin,iaz,itype,:)) * factor
                    endif
                 enddo !i
              enddo !j
           enddo ! iaz
        enddo !ibin
     enddo type_loop ! itype

     if (l_sym_ima) then
        xcenter = npix_x/2 + modulo(npix_x,2)
        do i=xcenter+1,npix_x
           image(i,:,:,:,1) = image(npix_x-i+1,:,:,:,1)

           if (lsepar_pola) then
              image(i,:,:,:,2) = image(npix_x-i+1,:,:,:,2)
              image(i,:,:,:,3) = - image(npix_x-i+1,:,:,:,3)
              image(i,:,:,:,4) = - image(npix_x-i+1,:,:,:,4) ! mirror: U and V change sign
           endif

           if (lsepar_contrib) then
              image(i,:,:,:,n_Stokes+1) = image(npix_x-i+1,:,:,:,n_Stokes+1)
              image(i,:,:,:,n_Stokes+2) = image(npix_x-i+1,:,:,:,n_Stokes+2)
              image(i,:,:,:,n_Stokes+3) = image(npix_x-i+1,:,:,:,n_Stokes+3)
              image(i,:,:,:,n_Stokes+4) = image(npix_x-i+1,:,:,:,n_Stokes+4)
           endif
        enddo
     endif ! l_sym_image

     ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,image,status)
  endif

  ! extra hdu with star positions
  call write_star_properties(unit,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)
  if (lcasa) then
     deallocate(image_casa)
  else
     deallocate(image)
  endif

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine ecriture_map_ray_tracing

!**********************************************************************

subroutine write_tau_surface(imol)

  implicit none

  integer, intent(in) :: imol

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: i,j,group,fpixel,nelements, alloc_status, lambda, ibin, iaz

  character(len = 512) :: filename
  logical :: simple, extend
  real :: pixel_scale_x, pixel_scale_y

  ! Dynamic allocation to use stack
  real, dimension(:,:,:,:,:), allocatable :: image

  allocate(image(npix_x, npix_y, RT_n_incl, RT_n_az, 3), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error tau_surface image')
  image = 0.0 ;

  lambda=1

  if (lflux_fraction_surface) then
     filename = "f"//trim(sflux_fraction)//"_surface.fits.gz"
  else
     filename = "tau="//trim(stau_surface)//"_surface.fits.gz"
  endif

  if (imol==0) then ! continuum
     filename = trim(data_dir)//"/"//trim(filename)
  else
     filename = trim(data_dir2(imol))//"/"//trim(filename)
  endif
  write(*,*) "Writing "//trim(filename)

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit, status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  group=1
  fpixel=1
  extend=.true.
  bitpix=-32

  naxis=5
  naxes(1)=npix_x
  naxes(2)=npix_y
  naxes(3)= RT_n_incl
  naxes(4)= RT_n_az
  naxes(5)= 3 !xyz
  nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)*naxes(5)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  !  wavelength
  call ftpkyd(unit,'WAVE',tab_lambda(lambda),-7,'wavelength [microns]',status)

  ! RA, DEC, reference pixel & pixel scale in degrees
  call ftpkys(unit,'CTYPE1',"RA---TAN",' ',status)
  call ftpkye(unit,'CRVAL1',0.,-7,'RAD',status)
  call ftpkyj(unit,'CRPIX1',npix_x/2+1,'',status)
  pixel_scale_x = -map_size / (npix_x * distance * zoom) * arcsec_to_deg ! astronomy oriented (negative)
  call ftpkye(unit,'CDELT1',pixel_scale_x,-7,'pixel scale x [deg]',status)

  call ftpkys(unit,'CTYPE2',"DEC--TAN",' ',status)
  call ftpkye(unit,'CRVAL2',0.,-7,'DEC',status)
  call ftpkyj(unit,'CRPIX2',npix_y/2+1,'',status)
  pixel_scale_y = map_size / (npix_y * distance * zoom) * arcsec_to_deg
  call ftpkye(unit,'CDELT2',pixel_scale_y,-7,'pixel scale y [deg]',status)

  call ftpkys(unit,'BUNIT',"AU",'',status)

  call ftpkys(unit,'COORD_1',"x",' ',status)
  call ftpkys(unit,'COORD_2',"y",' ',status)
  call ftpkys(unit,'COORD_3',"z",' ',status)

  !----- Images
  ! Loops because sum directly does not work (ifort sur mac)
  do ibin=1,RT_n_incl
     do iaz=1,RT_n_az
        do j=1,npix_y
           do i=1,npix_x
              image(i,j,ibin,iaz,:) = sum(tau_surface_map(i,j,ibin,iaz,:,:), dim=2)
           enddo !i
        enddo !j
     enddo ! iaz
  enddo !ibin

  call ftppre(unit,group,fpixel,nelements,image,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)
  deallocate(image)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine write_tau_surface

!**********************************************************************

subroutine write_tau_map(imol)

  implicit none

  integer, intent(in) :: imol

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: i,j,group,fpixel,nelements, alloc_status, lambda, ibin, iaz

  character(len = 512) :: filename
  logical :: simple, extend
  real :: pixel_scale_x, pixel_scale_y

  ! Dynamic allocation to use stack
  real, dimension(:,:,:,:), allocatable :: image

  allocate(image(npix_x, npix_y, RT_n_incl, RT_n_az), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error tau_map image')
  image = 0.0 ;

  lambda=1

  filename = "tau_map.fits.gz"

  if (imol==0) then ! continuum
     filename = trim(data_dir)//"/"//trim(filename)
  else
     filename = trim(data_dir2(imol))//"/"//trim(filename)
  endif
  write(*,*) "Writing "//trim(filename)

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit, status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  group=1
  fpixel=1
  extend=.true.
  bitpix=-32

  naxis=4
  naxes(1)=npix_x
  naxes(2)=npix_y
  naxes(3)= RT_n_incl
  naxes(4)= RT_n_az
  nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  !  wavelength
  call ftpkyd(unit,'WAVE',tab_lambda(lambda),-7,'wavelength [microns]',status)

  ! RA, DEC, reference pixel & pixel scale in degrees
  call ftpkys(unit,'CTYPE1',"RA---TAN",' ',status)
  call ftpkye(unit,'CRVAL1',0.,-7,'RAD',status)
  call ftpkyj(unit,'CRPIX1',npix_x/2+1,'',status)
  pixel_scale_x = -map_size / (npix_x * distance * zoom) * arcsec_to_deg ! astronomy oriented (negative)
  call ftpkye(unit,'CDELT1',pixel_scale_x,-7,'pixel scale x [deg]',status)

  call ftpkys(unit,'CTYPE2',"DEC--TAN",' ',status)
  call ftpkye(unit,'CRVAL2',0.,-7,'DEC',status)
  call ftpkyj(unit,'CRPIX2',npix_y/2+1,'',status)
  pixel_scale_y = map_size / (npix_y * distance * zoom) * arcsec_to_deg
  call ftpkye(unit,'CDELT2',pixel_scale_y,-7,'pixel scale y [deg]',status)

  call ftpkys(unit,'BUNIT',"",'',status)

  !----- Images
  ! Loops because sum directly does not work (ifort sur mac)
  do ibin=1,RT_n_incl
     do iaz=1,RT_n_az
        do j=1,npix_y
           do i=1,npix_x
              image(i,j,ibin,iaz) = sum(tau_map(i,j,ibin,iaz,:))
           enddo !i
        enddo !j
     enddo ! iaz
  enddo !ibin

  call ftppre(unit,group,fpixel,nelements,image,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)
  deallocate(image)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine write_tau_map

!**********************************************************************

subroutine ecriture_sed_ray_tracing()

  implicit none

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: i,j,group,fpixel,nelements, lambda

  character(len = 512) :: filename
  logical :: simple, extend

  real, dimension(n_lambda2, RT_n_incl, RT_n_az, N_type_flux) :: sed_rt

  lambda=1

  filename = trim(data_dir)//"/sed_rt.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit, status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  naxis=4
  naxes(1)=n_lambda2
  naxes(2)= RT_n_incl
  naxes(3)= RT_n_az
  naxes(4)=N_type_flux

  extend=.true.

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  sed_rt = 0.0_dp

  if (RT_sed_method == 1) then
     sed_rt(:,:,:,:) = sum(Stokes_ray_tracing(:,1,1,:,:,:,:),dim=5)
  else
     do j=1,npix_y
        do i=1,npix_x
           sed_rt(:,:,:,:) = sed_rt(:,:,:,:) + sum(Stokes_ray_tracing(:,i,j,:,:,:,:),dim=5)
        enddo
     enddo
  endif

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,sed_rt,status)

  call ftpkys(unit,'BUNIT',"W.m-2",'lambda.F_lambda',status)

  ! Second HDU with wavelength
  call FTCRHD(unit, status)
  bitpix=-32
  naxis=1
  naxes(1)=n_lambda
  nelements=naxes(1)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,real(tab_lambda,kind=sp),status)

  call ftpkys(unit,'BUNIT',"micron",' ',status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine ecriture_sed_ray_tracing

!**********************************************************************

subroutine write_origin()

  implicit none

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: group,fpixel,nelements

  character(len = 512) :: filename
  logical :: simple, extend

  real :: o_star
  real, dimension(n_cells) :: o_disk

  filename = trim(data_dir)//"/origine.fits.gz"

  ! Normalization
  o_star = sum(star_origin(1,:))
  o_disk(:) = o_disk(:) / (sum(o_disk) + o_star)

  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou ( unit, status )

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  naxis=1
  naxes(1)=n_cells

  extend=.true.

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,o_disk,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  return

end subroutine write_origin

!**********************************************************************

subroutine write_optical_depth_to_cell(lambda)

  integer, intent(in) :: lambda

  character(len=512) :: filename

  write(*,*) "Writing disc optical_depth_map.fits.gz for wl=", real(tab_lambda(lambda),kind=sp), "microns"
  filename = trim(data_dir)//"/optical_depth_to_cell.fits.gz"
  call write_column(2, filename, lambda)
  write(*,*) "Done"
  call exit(0)

end subroutine write_optical_depth_to_cell

!***********************************************************

subroutine write_column_density()

  character(len=512) :: filename

  write(*,*) "Writing column density"
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/column_density.fits.gz"
  call write_column(1, filename)

  return

end subroutine write_column_density

!***********************************************************

subroutine write_mol_column_density(imol)

  integer, intent(in) :: imol
  character(len=512) :: filename

  write(*,*) "Writing molecular column density"
  filename = trim(data_dir2(imol))//"/column_density.fits.gz"
  call write_column(3, filename)

  return

end subroutine write_mol_column_density

!***********************************************************

subroutine write_column(type, filename, lambda)
  ! WARNING: Only works if the star in in 0, 0, 0 at the moment
  ! type : 1 == column density, 2 == optical depth
  ! indices :
  ! 0 = towards the star, 1 = towards +z, 2 = towards -z and 3 = towards + r

  use optical_depth, only : compute_column

  integer, intent(in) :: type
  character(len=512), intent(in) :: filename
  integer, intent(in), optional :: lambda

  integer, parameter :: n_directions = 4
  real, dimension(n_cells,n_directions) :: column

  integer :: status,unit,blocksize,bitpix,naxis,group,fpixel,nelements
  integer, dimension(4) :: naxes
  logical :: simple, extend

  call compute_column(type, column, lambda)

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  if (lVoronoi) then
     naxis=2
     naxes(1)=n_cells
     naxes(2)=n_directions
     nelements=naxes(1)*naxes(2)
  else
     if (l3D) then
        naxis=4
        naxes(1)=n_rad
        naxes(2)=2*nz
        naxes(3)=n_az
        naxes(4)=n_directions
        nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)
     else
        naxis=3
        naxes(1)=n_rad
        naxes(2)=nz
        naxes(3)=n_directions
        nelements=naxes(1)*naxes(2)*naxes(3)
     endif
  endif

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  if (type==1) call ftpkys(unit,'BUNIT',"g.cm-2",' ',status)
  if (type==3) call ftpkys(unit,'BUNIT',"particle.cm-2",' ',status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,column,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine write_column

!***********************************************************


subroutine reemission_stats()

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: group,fpixel,nelements

  character(len = 512) :: filename
  logical :: simple, extend

  real, dimension(n_cells) :: N_reemission

  N_reemission = sum(nbre_reemission(:,:),dim=2)

  filename = trim(data_dir)//"/reemission_stats.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou ( unit, status )

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  naxis=1
  naxes(1)=n_cells

  extend=.true.

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,N_reemission,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  return

end subroutine reemission_stats

!********************************************************************************

subroutine write_disk_struct(lparticle_density,lcolumn_density,lvelocity)
! Writes the gas density table in g/cm^3
! and dust in g/cm^3 and particles
! + r and z coordinates in AU
! + grain sizes and masses
! C. Pinte
! 3/06/06

  implicit none

  logical, intent(in) :: lparticle_density, lcolumn_density, lvelocity

  integer :: i, j, k, icell, jj

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(4) :: naxes
  integer :: group,fpixel,nelements, alloc_status

  logical :: simple, extend
  character(len=512) :: filename

  real, dimension(:), allocatable :: dens, vol
  real(kind=dp), dimension(:,:), allocatable :: dust_dens
  real(kind=dp), dimension(:,:,:,:), allocatable :: grid

  write(*,*) "Writing disk structure files in data_disk ..."
  allocate(dens(n_cells), vol(n_cells), dust_dens(n_cells,n_grains_tot), stat = alloc_status)
  if (alloc_status > 0) call error('Allocation error density tables for fits file')

  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/gas_density.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  if (lVoronoi) then
     naxis=1
     naxes(1) = n_cells
     nelements=naxes(1)
  else
     if (l3D) then
        naxis=3
        naxes(1)=n_rad
        naxes(2)=2*nz
        naxes(3)=n_az
        nelements=naxes(1)*naxes(2)*naxes(3)
     else
        naxis=2
        naxes(1)=n_rad
        naxes(2)=nz
        nelements=naxes(1)*naxes(2)
     endif
  endif

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  call ftpkys(unit,'UNIT',"g.cm^-3",' ',status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1

  dens = 0.0

  dens(:) = gas_density(1:n_cells) * mu_mH / m3_to_cm3 ! nH2/m**3 --> g/cm**3

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,dens,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  ! ********************************************************************************
  if (lparticle_density) then
     filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/dust_particle_density.fits.gz"

     !  Get an unused Logical Unit Number to use to open the FITS file.
     status=0
     call ftgiou (unit,status)

     !  Create the new empty FITS file.
     blocksize=1
     call ftinit(unit,fits_overwrite(filename),blocksize,status)

     !  Initialize parameters about the FITS image
     simple=.true.
     ! the - sign means we write reals in the fits
     bitpix=-64
     extend=.true.
     group=1
     fpixel=1

     if (lVoronoi) then
        naxis=2
        naxes(1) = n_cells
        naxes(2) = n_grains_tot
        nelements=naxes(1)*naxes(2)
     else
        if (l3D) then
           naxis=4
           naxes(1)=n_rad
           naxes(2)=2*nz
           naxes(3)=n_az
           naxes(4) = n_grains_tot
           nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        else
           naxis=3
           naxes(1)=n_rad
           naxes(2)=nz
           naxes(3) = n_grains_tot
           nelements=naxes(1)*naxes(2)*naxes(3)
        endif
     endif

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
     !call ftphps(unit,simple,bitpix,naxis,naxes,status)

     ! Write  optional keywords to the header
     call ftpkys(unit,'UNIT',"part.m^-3 [per grain size bin N(a).da]",' ',status)

     !  Write the array to the FITS file.
     dust_dens(:,:) = 0.0
     do icell=1,n_cells
        dust_dens(icell,:) = merge(dust_density_o_n_grains(:,icell), &
             dust_density_o_n_grains(grain(:)%zone,icell), lvariable_dust) * &
             n_grains(:) * m3_to_cm3
     enddo !icell

     call ftpprd(unit,group,fpixel,nelements,dust_dens,status)

     !  Close the file and free the unit number.
     call ftclos(unit, status)
     call ftfiou(unit, status)

     !  Check for any error, and if so print out error messages
     if (status > 0)  call print_error(status)
  endif ! lparticle_density

  ! ********************************************************************************
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/dust_mass_density.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.
  group=1
  fpixel=1

  if (lVoronoi) then
     naxis=1
     naxes(1) = n_cells
     nelements=naxes(1)
  else
     if (l3D) then
        naxis=3
        naxes(1)=n_rad
        naxes(2)=2*nz
        naxes(3)=n_az
        nelements=naxes(1)*naxes(2)*naxes(3)
     else
        naxis=2
        naxes(1)=n_rad
        naxes(2)=nz
        nelements=naxes(1)*naxes(2)
     endif
  endif

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  call ftpkys(unit,'UNIT',"g.cm^-3",' ',status)

  !  Write the array to the FITS file.
  dens(:) = 0.0
  do icell=1,n_cells
     dens(icell) = sum(merge(dust_density_o_n_grains(:,icell), dust_density_o_n_grains(grain(:)%zone,icell), lvariable_dust) * &
          n_grains(:) * M_grain(:))
  enddo
  call ftppre(unit,group,fpixel,nelements,dens,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  ! ********************************************************************************
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/grain_sizes.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  naxis=1
  naxes(1:1) = shape(r_grain)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  call ftpkys(unit,'UNIT',"microns",' ',status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,r_grain,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  ! ********************************************************************************
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/grain_sizes_min.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  naxis=1
  naxes(1:1) = shape(r_grain)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  call ftpkys(unit,'UNIT',"microns",' ',status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,r_grain_min,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  ! ********************************************************************************
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/grain_sizes_max.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  naxis=1
  naxes(1:1) = shape(r_grain)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  call ftpkys(unit,'UNIT',"microns",' ',status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,r_grain_max,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  ! ********************************************************************************
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/grain_masses.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  naxis=1
  naxes(1:1) = shape(r_grain)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  call ftpkys(unit,'UNIT',"g",' ',status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,M_grain,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  ! ********************************************************************************
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/volume.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-64
  extend=.true.
  group=1
  fpixel=1

  if (lVoronoi) then
     naxis=1
     naxes(1) = n_cells
     nelements=naxes(1)
  else
     if (l3D) then
        naxis=3
        naxes(1)=n_rad
        naxes(2)=2*nz
        naxes(3)=n_az
        nelements=naxes(1)*naxes(2)*naxes(3)
     else
        naxis=2
        naxes(1)=n_rad
        naxes(2)=nz
        nelements=naxes(1)*naxes(2)
     endif
  endif

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  ! Write  optional keywords to the header
  call ftpkys(unit,'UNIT',"AU^3",' ',status)

  !  Write the array to the FITS file.
  vol(:) = volume(:) ! conversion to single precision
  call ftppre(unit,group,fpixel,nelements,vol,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  ! ********************************************************************************
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/grid.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-64
  extend=.true.
  group=1
  fpixel=1


  if (lVoronoi) then
     naxis=2
     naxes(1)=n_cells
     naxes(2)=3 !xyz
     nelements=naxes(1)*naxes(2)

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     ! Write  optional keywords to the header
     call ftpkys(unit,'UNIT',"AU",' ',status)
     call ftpkys(unit,'DIM_1',"x",' ',status)
     call ftpkys(unit,'DIM_2',"y",' ',status)
     call ftpkys(unit,'DIM_3',"z",' ',status)

     allocate(grid(n_cells,3,1,1))
     do icell=1, n_cells
        grid(icell,:,1,1) = Voronoi(icell)%xyz(:)
     enddo

     ! le d signifie real*8
     call ftpprd(unit,group,fpixel,nelements,grid,status)
  else
     naxis=4
     naxes(1)=n_rad
     if (l3D) then
        naxes(2)=2*nz
        naxes(3)=n_az
        naxes(4)=3
        allocate(grid(n_rad,2*nz,n_az,3))
     else
        naxes(2)=nz
        naxes(3)=1
        naxes(4)=2
        allocate(grid(n_rad,nz,1,2))
     endif
     grid = 0.0
     nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)

     do i=1, n_rad
        jj=0
        do j=j_start,nz
           if (j==0) cycle
           jj=jj+1
           do k=1, n_az
              icell = cell_map(i,j,k)
              grid(i,jj,k,1) = r_grid(icell)
              grid(i,jj,k,2) = z_grid(icell)
              if (l3D) grid(i,jj,k,3) = phi_grid(icell)
           enddo
        enddo
     enddo

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     ! Write  optional keywords to the header
     call ftpkys(unit,'UNIT',"AU",' ',status)
     call ftpkys(unit,'DIM_1',"cylindrical radius",' ',status)
     call ftpkys(unit,'DIM_2',"elevation above midplane",' ',status)
     if (l3D) call ftpkys(unit,'DIM_3',"azimuth [rad]",' ',status)

     ! le d signifie real*8
     call ftpprd(unit,group,fpixel,nelements,grid,status)
  endif ! lVoronoi

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  ! ********************************************************************************
  if (lvelocity) then
     filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/velocity.fits.gz"

     !  Get an unused Logical Unit Number to use to open the FITS file.
     status=0
     call ftgiou (unit,status)

     !  Create the new empty FITS file.
     blocksize=1
     call ftinit(unit,fits_overwrite(filename),blocksize,status)

     !  Initialize parameters about the FITS image
     simple=.true.
     ! the - sign means we write reals in the fits
     bitpix=-64
     extend=.true.
     group=1
     fpixel=1

     if (lVoronoi) then
        naxis=2
        naxes(1)=n_cells
        naxes(2)=3 !xyz
        nelements=naxes(1)*naxes(2)

        !  Write the required header keywords.
        call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

        ! Write  optional keywords to the header
        call ftpkys(unit,'UNIT',"m/s",' ',status)
        call ftpkys(unit,'DIM_1',"x",' ',status)
        call ftpkys(unit,'DIM_2',"y",' ',status)
        call ftpkys(unit,'DIM_3',"z",' ',status)

        do icell=1, n_cells
           grid(icell,:,1,1) = vfield3d(icell,:)
        enddo

        ! le d signifie real*8
        call ftpprd(unit,group,fpixel,nelements,grid,status)
     else
        naxis=4
        naxes(1)=n_rad
        if (l3D) then
           naxes(2)=2*nz
           naxes(3)=n_az
           naxes(4)=3
        else
           naxes(2)=nz
           naxes(3)=1
           naxes(4)=2
        endif
        grid = 0.0
        nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)

        do i=1, n_rad
           jj=0
           do j=j_start,nz
              if (j==0) cycle
              jj=jj+1
              do k=1, n_az
                 icell = cell_map(i,j,k)
                 grid(i,jj,k,:) = vfield3d(icell,:)
              enddo
           enddo
        enddo

        !  Write the required header keywords.
        call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

        ! Write  optional keywords to the header
        call ftpkys(unit,'UNIT',"m/s",' ',status)
        if (vfield_coord == 3) then! spherical
           call ftpkys(unit,'DIM_1',"radial velocity",' ',status)
           call ftpkys(unit,'DIM_2',"azimuthal velocity",' ',status)
           if (l3D) call ftpkys(unit,'DIM_3',"meridional velocity",' ',status)
        endif
        ! le d signifie real*8
        call ftpprd(unit,group,fpixel,nelements,grid,status)
     endif ! lVoronoi

     !  Close the file and free the unit number.
     call ftclos(unit, status)
     call ftfiou(unit, status)

     !  Check for any error, and if so print out error messages
     if (status > 0) call print_error(status)
  endif

  ! Wrting the column density
  if (lcolumn_density) call write_column_density()

  if (lstop_after_init) then
     write(*,*) "Exiting"
     call exit(0)
  endif
  write(*,*) "Done"

  return

end subroutine write_disk_struct

!********************************************************************

subroutine ecriture_J(step)
! Writes the radiation field table
! C. Pinte
! 26/09/07

  implicit none

  integer, intent(in) :: step

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(4) :: naxes
  integer :: group,fpixel,nelements, lambda, icell

  logical :: simple, extend
  character(len=512) :: filename

  real, dimension(n_cells,n_lambda) :: Jio
  real(kind=dp) :: n_sent_photons, photon_energy


  ! Step1
  ! xJ_abs is per lambda bin, so Delta_lambda.F_lambda
  ! Jio en W.m-2 (lambda.F_lambda)
  ! 1/4pi is included in n_phot_L_tot
  ! tested OK compared to Yorick.s bb function
  if (step==1) then
     filename = trim(data_dir)//"/J_step1.fits.gz"
     do lambda=1, n_lambda
        do icell=1, n_cells
           Jio(icell,lambda) = (sum(xJ_abs(icell,lambda,:)) + J0(icell,lambda)) * L_packet_th / volume(icell) &
                * tab_lambda(lambda) / tab_delta_lambda(lambda)
        enddo
     enddo
  else
     ! Step 2
     filename = trim(data_dir)//"/J.fits.gz"
     do lambda=1, n_lambda2
        n_sent_photons = sum(n_phot_envoyes(lambda,:))
        photon_energy = hp * c_light**2 / 2. * (E_stars(lambda) + E_disk(lambda)) / n_sent_photons * tab_lambda(lambda) * 1.0e-6  !lambda.F_lambda
        do icell=1, n_cells
           Jio(icell,lambda) = (sum(xJ_abs(icell,lambda,:)) + J0(icell,lambda)) * photon_energy/volume(icell)
        enddo
     enddo
  endif

  write(*,*) "Writing "//trim(filename)

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  if (lVoronoi) then
     naxis=2
     naxes(1)=n_cells
     naxes(2)=n_lambda
     nelements=naxes(1)*naxes(2)
  else
     if (l3D) then
        naxis=4
        naxes(1)=n_rad
        naxes(2)=2*nz
        naxes(3)=n_az
        naxes(4)=n_lambda
        nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)
     else
        naxis=3
        naxes(1)=n_rad
        naxes(2)=nz
        naxes(3)=n_lambda
        nelements=naxes(1)*naxes(2)*naxes(3)
     endif
  endif

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,Jio,status)

  call ftpkys(unit,'BUNIT',"W.m-2",'lambda.F_lambda',status)

  ! Second HDU with wavelength
  call FTCRHD(unit, status)
  bitpix=-32
  naxis=1
  naxes(1)=n_lambda
  nelements=naxes(1)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,real(tab_lambda,kind=sp),status)

  call ftpkys(unit,'BUNIT',"micron",' ',status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine ecriture_J

!********************************************************************

subroutine write_radiation_pressure()
  ! Radiation pressure on the grains of each bin (grain size, or phantom dust type), from the radiation flux vector
  ! estimated in the temperature step: F = 1/c sum_lambda C_pr(lambda) F_lambda Delta_lambda
  ! HDU 1: acceleration [m.s-2], components (R, phi, z) on the cylindrical and spherical grids,
  !        (x, y, z) on Voronoi meshes; dimensions: cells (grid shape), bins, 3
  ! HDU 2: beta = outward component of the radiation acceleration / stellar gravity (all stars)
  ! HDU 3: 1 where the estimator has no packets: cells in the diffusion approximation
  ! HDU 4: bolometric radiation flux vector [W.m-2], same components
  ! HDU 5: size of the grains of each bin [mum]
  ! The (R, phi, z) basis is the local one at the cell centre, phi counted from x towards y

  use radiation_field, only : Flambda_acc, n_Frad_bins, a_Frad_bins, radiation_acceleration
  use grains, only : r_grain

  integer :: status, unit, blocksize, bitpix, naxis, group, fpixel, nelements, icell, b, istar, n_grid
  integer, dimension(5) :: naxes
  logical :: simple, extend
  character(len=512) :: filename

  real, dimension(:,:,:), allocatable :: acc
  real, dimension(:,:), allocatable :: Fbol
  real, dimension(:,:), allocatable :: beta
  integer, dimension(:), allocatable :: mask
  real(kind=dp) :: g(3), gc(3), p(3), d(3), dist, cos_phi, sin_phi, g2
  real(kind=dp), dimension(:,:), allocatable :: a_cell
  real, dimension(:), allocatable :: a_bins

  ! FITS element counts are default integers
  if (int(n_cells,kind=int64) * n_Frad_bins * 3 > huge(nelements)) &
       call error("radiation pressure: too many cells x bins for the FITS file", &
       msg2="use fewer grain sizes, or dust types")
  allocate(acc(n_cells,n_Frad_bins,3), beta(n_cells,n_Frad_bins), mask(n_cells), Fbol(n_cells,3), &
       a_cell(3,n_Frad_bins), a_bins(n_Frad_bins), stat=status)
  if (status > 0) call error("Allocation error in write_radiation_pressure")
  acc = 0.0 ; beta = 0.0 ; mask = 0 ; Fbol = 0.0

  !$omp parallel do schedule(static) default(shared) &
  !$omp private(icell, p, cos_phi, sin_phi, gc, istar, d, dist, g, g2, a_cell, b)
  do icell=1, n_cells
     ! Cell centre [au] and local basis
     if (lVoronoi) then
        p(:) = Voronoi(icell)%xyz(:)
        cos_phi = 1.0_dp ; sin_phi = 0.0_dp
     else
        cos_phi = cos(phi_grid(icell)) ; sin_phi = sin(phi_grid(icell))
        p(1) = r_grid(icell) * cos_phi ; p(2) = r_grid(icell) * sin_phi ; p(3) = z_grid(icell)
     endif

     ! Stellar gravity [m.s-2] in the same basis
     gc(:) = 0.0_dp
     do istar=1, n_stars
        d(1) = star(istar)%x - p(1) ; d(2) = star(istar)%y - p(2) ; d(3) = star(istar)%z - p(3)
        dist = sqrt(sum(d*d))
        if (dist > tiny_dp) gc(:) = gc(:) + Ggrav * star(istar)%M * Msun_to_kg / (dist * AU_to_m)**2 * d(:) / dist
     enddo
     if (lVoronoi) then
        g(:) = gc(:)
     else
        g(1) = gc(1) * cos_phi + gc(2) * sin_phi
        g(2) = -gc(1) * sin_phi + gc(2) * cos_phi
        g(3) = gc(3)
     endif
     g2 = sum(g*g)

     if (.not.lVoronoi) then
        if (l_dark_zone(icell)) mask(icell) = 1
     endif

     Fbol(icell,:) = real(sum(Flambda_acc(:,:,icell), dim=2) * L_packet_th / volume(icell))
     call radiation_acceleration(icell, L_packet_th / (volume(icell) * c_light), a_cell)
     do b=1, n_Frad_bins
        acc(icell,b,:) = real(a_cell(:,b))
        if (g2 > tiny_dp) beta(icell,b) = real(-sum(a_cell(:,b) * g(:)) / g2)
     enddo
  enddo
  !$omp end parallel do

  filename = trim(data_dir)//"/radiation_pressure.fits" ! uncompressed: gzip of float data is slow and saves little
  write(*,*) "Writing "//trim(filename)

  status = 0
  call ftgiou(unit,status)
  blocksize = 1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)
  simple = .true. ; bitpix = -32 ; extend = .true. ; group = 1 ; fpixel = 1

  if (lVoronoi) then
     n_grid = 1 ; naxes(1) = n_cells
  else if (l3D) then
     n_grid = 3 ; naxes(1) = n_rad ; naxes(2) = 2*nz ; naxes(3) = n_az
  else
     n_grid = 2 ; naxes(1) = n_rad ; naxes(2) = nz
  endif

  ! HDU 1: acceleration
  naxis = n_grid + 2
  naxes(n_grid+1) = n_Frad_bins ; naxes(n_grid+2) = 3
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  call ftpkys(unit,'UNIT',"m.s^-2",' ',status)
  if (lVoronoi) then
     call ftpkys(unit,'AXES',"cells, bins (HDU 5), (x, y, z)",' ',status)
  else
     call ftpkys(unit,'AXES',"grid, bins (HDU 5), (R, phi, z)",' ',status)
  endif
  nelements = n_cells * n_Frad_bins * 3
  call ftppre(unit,group,fpixel,nelements,acc,status)

  ! HDU 2: beta
  call ftcrhd(unit,status)
  naxis = n_grid + 1
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  call ftpkys(unit,'UNIT',"radiation / stellar gravity (outward)",' ',status)
  nelements = n_cells * n_Frad_bins
  call ftppre(unit,group,fpixel,nelements,beta,status)

  ! HDU 3: cells without estimate
  call ftcrhd(unit,status)
  bitpix = 32 ; naxis = n_grid
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  call ftpkys(unit,'UNIT',"1: no estimate (diffusion approximation)",' ',status)
  nelements = n_cells
  call ftpprj(unit,group,fpixel,nelements,mask,status)

  ! HDU 4: bolometric flux
  call ftcrhd(unit,status)
  bitpix = -32 ; naxis = n_grid + 1
  naxes(n_grid+1) = 3
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  call ftpkys(unit,'UNIT',"W.m^-2 (bolometric radiation flux)",' ',status)
  nelements = n_cells * 3
  call ftppre(unit,group,fpixel,nelements,Fbol,status)

  ! HDU 5: sizes of the bins
  if (allocated(a_Frad_bins)) then
     a_bins(:) = real(a_Frad_bins(:))
  else
     a_bins(:) = real(r_grain(1:n_Frad_bins))
  endif
  call ftcrhd(unit,status)
  naxis = 1 ; naxes(1) = n_Frad_bins
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  call ftpkys(unit,'UNIT',"mum (grain size of each bin)",' ',status)
  call ftppre(unit,group,fpixel,n_Frad_bins,a_bins,status)

  call ftclos(unit, status)
  call ftfiou(unit, status)
  if (status > 0) call print_error(status)

  deallocate(acc, beta, mask, Fbol, a_cell, a_bins)

  return

end subroutine write_radiation_pressure

!********************************************************************

subroutine ecriture_UV_field()
! Writes the radiation field table
! C. Pinte
! 26/09/07

  implicit none

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(3) :: naxes
  integer :: group,fpixel,nelements

  logical :: simple, extend
  character(len=512) :: filename

  real, dimension(n_cells) :: G

  ! FUV field in Habing units (G0): integrated between 912 and 2050 Angstroms and divided by
  ! the integrated Habing field, 1.6e-3 erg cm-2 s-1 = 1.6e-6 W/m2 (the Draine field is 1.7 G0)
  ! van Dishoeck, Jonkheid & van Hemert, arXiv:0806.0088, p. 7

  filename = trim(data_dir)//"/UV_field.fits.gz"

  write(*,*) "Writing "//trim(filename)

  G(:) = compute_UV_field()

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  if (lVoronoi) then
     naxis=1
     naxes(1)=n_cells
     nelements=naxes(1)
  else
     if (l3D) then
        naxis=3
        naxes(1)=n_rad
        naxes(2)=2*nz
        naxes(3)=n_az
        nelements=naxes(1)*naxes(2)*naxes(3)
     else
        naxis=2
        naxes(1)=n_rad
        naxes(2)=nz
        nelements=naxes(1)*naxes(2)
     endif
  endif

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,G,status)

  call ftpkys(unit,'BUNIT',"Habing",'G0, 912-2050 AA, arXiv:0806.0088',status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine ecriture_UV_field


!********************************************************************

function compute_UV_field() result(G)

  real, dimension(:), allocatable :: G

  integer :: lambda, l, icell
  integer, parameter :: n=200

  real(kind=dp) :: n_sent_photons, photon_energy
  real(kind=dp), dimension(:,:), allocatable :: J ! n_lambda,n_cells
  real(kind=dp), dimension(n) :: wl, J_interp
  real(kind=dp), dimension(n_lambda) :: lamb
  real(kind=dp) :: delta_wl
  integer :: alloc_status

  allocate(J(n_lambda,n_cells), G(n_cells), stat=alloc_status)
  if (alloc_status /= 0) call error("allocation error in compute_UV_field")

  do lambda=1, n_lambda
     n_sent_photons = sum(n_phot_envoyes(lambda,:))
     photon_energy = hp * c_light**2 / 2. * (E_stars(lambda) + E_disk(lambda)) / n_sent_photons ! F_lambda here
     do icell=1, n_cells
        J(lambda,icell) = (sum(xJ_abs(icell,lambda,:)) + J0(icell,lambda)) * photon_energy/volume(icell)
     enddo
  enddo
  lamb(:) = tab_lambda(:) * 1e-6 ! en m

  ! van Dishoeck et al. (arXiv:0806.0088): 912 - 2050 Angstroms
  wl(:) = span(0.0912,0.2050,n) * 1e-6 ! en m
  delta_wl = (wl(n) - wl(1))/(n-1.) ! en m
  do icell=1,n_cells
     do l=1,n
        J_interp(l) = interp( J(:,icell),lamb(:),wl(l))
     enddo

     ! integration trapeze
     G(icell) = (sum(J_interp(:)) - 0.5 * (J_interp(1) + J_interp(n)) ) * delta_wl / Habing_field ! G0
  enddo ! icell

!---  ! Le petit et al
!---  wl(:) = span(0.0912,0.24,n) * 1e-6 ! en m
!---  delta_wl = (wl(n) - wl(1))/(n-1.) * 1e-6  ! must be in AA ??
!---
!---  do ri=1,n_rad
!---     do zj=j_start,nz
!---        do phik=1, n_az
!---           do l=1,n
!---              J_interp(l) = interp( J(:,ri,zj,phik),lamb(:),wl(l))
!---           enddo
!---
!---           ! Le Petit et al 2006 page 19-20
!---           ! integration trapeze
!---           G(ri,zj,phik) = (sum(J_interp(:)) - 0.5 * (J_interp(1) + J_interp(n)) ) * delta_wl  &
!---                * 4*pi/c_light / (5.6e-14 * erg_to_J * m_to_cm**3)
!---
!---           Gio(ri,zj,phik) = G(ri,zj,phik) ! Teste OK par comparaison avec yorick
!---        enddo
!---     enddo
!---  enddo

  return

end function compute_UV_field

!********************************************************************


subroutine ecriture_temperature(iTemperature)

  implicit none


  integer, intent(in) :: iTemperature

  integer :: l, icell
  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: group,fpixel,nelements, alloc_status

  logical :: simple, extend
  character(len=512) :: filename

  integer, dimension(:,:), allocatable :: tmp


  if (lRE_LTE) then
     ! "!" to overwrite: written again after the diffusion approximation, or by -only_diff_approx
     filename = "!"//trim(data_dir)//"/Temperature.fits.gz"
     !  Get an unused Logical Unit Number to use to open the FITS file.
     status=0
     call ftgiou (unit,status)

     !  Create the new empty FITS file.
     blocksize=1
     call ftinit(unit,fits_overwrite(filename),blocksize,status)

     !  Initialize parameters about the FITS image
     simple=.true.
     ! the - sign means we write reals in the fits
     bitpix=-32
     extend=.true.

     if (lVoronoi) then
        naxis=1
        naxes(1)=n_cells
        nelements=naxes(1)
     else
        if (l3D) then
           naxis=3
           naxes(1)=n_rad
           naxes(2)=2*nz
           naxes(3)=n_az
           nelements=naxes(1)*naxes(2)*naxes(3)
        else
           naxis=2
           naxes(1)=n_rad
           naxes(2)=nz
           nelements=naxes(1)*naxes(2)
        endif
     endif

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
     !call ftphps(unit,simple,bitpix,naxis,naxes,status)
     call ftpkyl(unit,'DIFF_APPROX',iTemperature == 2,'dark zone from the diffusion approx.',status)

     !  Write the array to the FITS file.
     group=1
     fpixel=1

     ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,Tdust(1:n_cells),status)

     !  Close the file and free the unit number.
     call ftclos(unit, status)
     call ftfiou(unit, status)

     !  Check for any error, and if so print out error messages
     if (status > 0) call print_error(status)
  endif

  if (lRE_nLTE) then
     filename = "!"//trim(data_dir)//"/Temperature_nLTE.fits.gz"

     !  Get an unused Logical Unit Number to use to open the FITS file.
     status=0
     call ftgiou (unit,status)

     !  Create the new empty FITS file.
     blocksize=1
     call ftinit(unit,fits_overwrite(filename),blocksize,status)

     !  Initialize parameters about the FITS image
     simple=.true.
     ! the - sign means we write reals in the fits
     bitpix=-32
     extend=.true.

     if (lVoronoi) then
        naxis=2
        naxes(1)=n_grains_RE_nLTE
        naxes(2)=n_cells
        nelements=naxes(1)*naxes(2)
     else
        if (l3D) then
           naxis=4
           naxes(1)=n_grains_RE_nLTE
           naxes(2)=n_rad
           naxes(3)=2*nz
           naxes(4)=n_az
           nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        else
           naxis=3
           naxes(1)=n_grains_RE_nLTE
           naxes(2)=n_rad
           naxes(3)=nz
           nelements=naxes(1)*naxes(2)*naxes(3)
        endif
     endif

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
     !call ftphps(unit,simple,bitpix,naxis,naxes,status)

     !  Write the array to the FITS file.
     group=1
     fpixel=1

     ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,Tdust_1grain,status)

     !  Close the file and free the unit number.
     call ftclos(unit, status)
     call ftfiou(unit, status)

     !  Check for any error, and if so print out error messages
     if (status > 0) call print_error(status)
  endif

  if (lnRE) then
     filename = "!"//trim(data_dir)//"/Temperature_nRE.fits.gz"

     !  Get an unused Logical Unit Number to use to open the FITS file.
     status=0
     call ftgiou (unit,status)

     !  Create the new empty FITS file.
     blocksize=1
     call ftinit(unit,fits_overwrite(filename),blocksize,status)

     !  Initialize parameters about the FITS image
     simple=.true.
     extend=.true.
     group=1
     fpixel=1

     !------------------------------------------------------------------------------
     ! 1st HDU: Equilibrium temperature
     !------------------------------------------------------------------------------
     bitpix=-32

     if (lVoronoi) then
        naxis=2
        naxes(1)=n_grains_nRE
        naxes(2)=n_cells
        nelements=naxes(1)*naxes(2)
     else
        if (l3D) then
           naxis=4
           naxes(1)=n_grains_nRE
           naxes(2)=n_rad
           naxes(3)=2*nz
           naxes(4)=n_az
           nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        else
           naxis=3
           naxes(1)=n_grains_nRE
           naxes(2)=n_rad
           naxes(3)=nz
           nelements=naxes(1)*naxes(2)*naxes(3)
        endif
     endif

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,Tdust_1grain_nRE,status)

     !------------------------------------------------------------------------------
     ! 2nd HDU : is the grain at equilibrium ?
     !------------------------------------------------------------------------------
     bitpix=32
     if (lVoronoi) then
        naxis=2
        naxes(1)=n_grains_nRE
        naxes(2)=n_cells
        nelements=naxes(1)*naxes(2)
     else
        if (l3D) then
           naxis=4
           naxes(1)=n_grains_nRE
           naxes(2)=n_rad
           naxes(3)=2*nz
           naxes(4)=n_az
           nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        else
           naxis=3
           naxes(1)=n_grains_nRE
           naxes(2)=n_rad
           naxes(3)=nz
           nelements=naxes(1)*naxes(2)*naxes(3)
        endif
     endif
     allocate(tmp(grain_nRE_start:grain_nRE_end,n_cells), stat=alloc_status)

     if (alloc_status /= 0) call error("Allocation error in ecriture_temperature")

      ! create new hdu
     call ftcrhd(unit, status)

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     ! le j signifie integer
     do icell=1, n_cells
        do l=grain_nRE_start, grain_nRE_end
           if (l_RE(l,icell)) then
              tmp(l,icell) = 1
           else
              tmp(l,icell) = 0
           endif
        enddo
     enddo
     call ftpprj(unit,group,fpixel,nelements,tmp,status)

     !------------------------------------------------------------------------------
     ! 3rd HDU temperature table
     !------------------------------------------------------------------------------
     bitpix=-32
     naxis=1
     naxes(1)=n_T
     nelements=naxes(1)

     ! create new hdu
     call ftcrhd(unit, status)

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,tab_Temp,status)

     !------------------------------------------------------------------------------
     ! 4th HDU : Proba Temperature
     !------------------------------------------------------------------------------
     bitpix=-32
     if (lVoronoi) then
        naxis=3
        naxes(1)=n_T
        naxes(2)=n_grains_nRE
        naxes(3)=n_cells
        nelements=naxes(1)*naxes(2)*naxes(3)
     else
        if (l3D) then
           naxis=5
           naxes(1)=n_T
           naxes(2)=n_grains_nRE
           naxes(3)=n_rad
           naxes(4)=2*nz
           naxes(5)=n_az
           nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)*naxes(5)
        else
           naxis=4
           naxes(1)=n_T
           naxes(2)=n_grains_nRE
           naxes(3)=n_rad
           naxes(4)=nz
           nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        endif
     endif

     ! create new hdu
     call ftcrhd(unit, status)

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,Proba_Tdust,status)

     !  Close the file and free the unit number.
     call ftclos(unit, status)
     call ftfiou(unit, status)

     !  Check for any error, and if so print out error messages
     if (status > 0) call print_error(status)
  endif

  return

end subroutine ecriture_temperature

!********************************************************************

subroutine ecriture_temperature_hydro_iter(iter)
  ! Writes a per-iteration copy of the LTE dust temperature:
  !   data_th/Temperature_iterNNN.fits.gz
  ! Called after each hydrostatic iteration so that the convergence
  ! history is available for inspection and restart.

  implicit none

  integer, intent(in) :: iter

  integer :: status, unit, blocksize, bitpix, naxis
  integer, dimension(3) :: naxes
  integer :: group, fpixel, nelements
  logical :: simple, extend
  character(len=512) :: filename
  character(len=4) :: iter_str

  if (.not. lRE_LTE) return

  write(iter_str, '(i4.4)') iter

  filename = "!"//trim(data_dir)//"/Temperature_iter"//trim(iter_str)//".fits.gz"

  status = 0
  call ftgiou(unit, status)

  blocksize = 1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  simple = .true.
  bitpix = -32
  extend = .true.

  if (lVoronoi) then
     naxis = 1
     naxes(1) = n_cells
     nelements = naxes(1)
  else
     if (l3D) then
        naxis = 3
        naxes(1) = n_rad
        naxes(2) = 2*nz
        naxes(3) = n_az
        nelements = naxes(1)*naxes(2)*naxes(3)
     else
        naxis = 2
        naxes(1) = n_rad
        naxes(2) = nz
        nelements = naxes(1)*naxes(2)
     endif
  endif

  call ftphpr(unit, simple, bitpix, naxis, naxes, 0, 1, extend, status)
  call ftpkys(unit, 'UNIT', "K", ' ', status)
  call ftpkyj(unit, 'ITER', iter, 'Hydrostatic iteration', status)

  group = 1
  fpixel = 1
  call ftppre(unit, group, fpixel, nelements, Tdust(1:n_cells), status)

  call ftclos(unit, status)
  call ftfiou(unit, status)

  if (status > 0) call print_error(status)

end subroutine ecriture_temperature_hydro_iter

!********************************************************************

subroutine ecriture_gas_density_hydro_iter(iter)
  ! Writes the gas density array to:
  !   data_disk/gas_density_iterNNN.fits.gz
  ! and also updates the canonical:
  !   data_disk/gas_density.fits.gz
  ! in g/cm^3, identical to the format used by write_disk_struct.
  ! Called after each hydrostatic iteration.

  implicit none

  integer, intent(in) :: iter

  integer :: status, unit, blocksize, bitpix, naxis, syst_status
  integer, dimension(3) :: naxes
  integer :: group, fpixel, nelements
  logical :: simple, extend
  character(len=512) :: filename, cmd
  character(len=4) :: iter_str
  real, dimension(:), allocatable :: dens

  write(iter_str, '(i4.4)') iter

  ! Ensure data_disk directory exists
  if (.not. is_dir(trim(root_dir)//"/"//trim(seed_dir)//"/data_disk")) then
     cmd = "mkdir -p "//shell_quote(trim(root_dir)//"/"//trim(seed_dir)//"/data_disk")
     call system_call(cmd, syst_status)
  endif

  allocate(dens(n_cells))
  dens(:) = gas_density(1:n_cells) * mu_mH / m3_to_cm3  ! nH2/m^3 --> g/cm^3

  simple = .true.
  bitpix = -32
  extend = .true.
  blocksize = 1

  if (lVoronoi) then
     naxis = 1
     naxes(1) = n_cells
     nelements = naxes(1)
  else
     if (l3D) then
        naxis = 3
        naxes(1) = n_rad
        naxes(2) = 2*nz
        naxes(3) = n_az
        nelements = naxes(1)*naxes(2)*naxes(3)
     else
        naxis = 2
        naxes(1) = n_rad
        naxes(2) = nz
        nelements = naxes(1)*naxes(2)
     endif
  endif

  ! 1. Write per-iteration snapshot: gas_density_iterNNNN.fits.gz
  filename = "!"//trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/gas_density_iter"//trim(iter_str)//".fits.gz"
  status = 0
  call ftgiou(unit, status)
  call ftinit(unit,fits_overwrite(filename),blocksize,status)
  call ftphpr(unit, simple, bitpix, naxis, naxes, 0, 1, extend, status)
  call ftpkys(unit, 'UNIT', "g.cm^-3", ' ', status)
  call ftpkyj(unit, 'ITER', iter, 'Hydrostatic iteration', status)
  group = 1
  fpixel = 1
  call ftppre(unit, group, fpixel, nelements, dens, status)
  call ftclos(unit, status)
  call ftfiou(unit, status)
  if (status > 0) call print_error(status)

  ! 2. Update canonical file: gas_density.fits.gz
  filename = "!"//trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/gas_density.fits.gz"
  status = 0
  call ftgiou(unit, status)
  call ftinit(unit,fits_overwrite(filename),blocksize,status)
  call ftphpr(unit, simple, bitpix, naxis, naxes, 0, 1, extend, status)
  call ftpkys(unit, 'UNIT', "g.cm^-3", ' ', status)
  call ftpkyj(unit, 'ITER', iter, 'Hydrostatic iteration', status)
  group = 1
  fpixel = 1
  call ftppre(unit, group, fpixel, nelements, dens, status)
  call ftclos(unit, status)
  call ftfiou(unit, status)
  if (status > 0) call print_error(status)

  deallocate(dens)

  write(*,*) "  Saved hydrostatic state: iteration ", iter

end subroutine ecriture_gas_density_hydro_iter

!********************************************************************

subroutine ecriture_Tex(imol,ext)

  implicit none

  integer, intent(in) :: imol
  character(len=32), intent(in), optional :: ext

  integer :: iTrans, iUp, iLow, k, icell
  real(kind=dp) :: nUp, nLow, cst

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(4) :: naxes
  integer :: group,fpixel,nelements, alloc_status

  logical :: simple, extend
  character(len=512) :: filename

  real, dimension(:,:), allocatable :: Tex

  allocate(Tex(n_cells,nTrans_tot), stat = alloc_status)
  if (alloc_status > 0) call error('Allocation error Tex in ecriture_Tex')
  Tex = 0.0

  k=1 ! This version is not in 3D

  do iTrans=1,nTrans_tot
     iUp = iTransUpper(iTrans)
     iLow = iTransLower(iTrans)
     cst = - hp * Transfreq(iTrans) / kb

     do icell=1, n_cells
        nUp = tab_nLevel(icell,iUp)
        nLow =  tab_nLevel(icell,iLow)
        if ((nUp > tiny_real) .and. (nLow > tiny_real) ) then
           Tex(icell,iTrans) = cst / log(  (nUp * stat_weight_g(iLow))  / (nLow * stat_weight_g(iUp) ))
        endif
     enddo ! icell
  enddo !iTrans

  if (present(ext)) then
     filename = trim(data_dir2(imol))//'/Tex'//trim(ext)//'.fits.gz'
  else
     filename = trim(data_dir2(imol))//'/Tex.fits.gz'
  endif

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  naxis=2
  naxes(1)=n_cells
  naxes(2)=nTrans_tot

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)*naxes(2)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,Tex,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  deallocate(Tex)

  return

end subroutine ecriture_Tex

!********************************************************************

subroutine taille_moyenne_grains()

  implicit none

  real(kind=dp) :: total_sum
  integer :: l, icell, p_l
  real, dimension(:), allocatable :: a_moyen

  integer :: nc,status,unit,blocksize,bitpix,naxis
  integer, dimension(4) :: naxes
  integer :: group,fpixel,nelements

  logical :: simple, extend
  character(len=512) :: filename

  write(*,*) "Writing average_grain_size.fits.gz"

  if (lvariable_dust) then
     nc = n_cells
  else ! we only need to do the calculation in 1 cell
     nc = 1
  endif
  allocate(a_moyen(nc))
  a_moyen(:) = 0.

  do icell=1, nc
     total_sum=0.0
     do l=1, n_grains_tot
        p_l = merge(l, grain(l)%zone, lvariable_dust)
        a_moyen(icell) = a_moyen(icell) + dust_density_o_n_grains(p_l,icell) * n_grains(l) * r_grain(l)**2
        total_sum = total_sum + dust_density_o_n_grains(p_l,icell)  * n_grains(l)
     enddo
     a_moyen(icell) = sqrt(a_moyen(icell) / total_sum)
  enddo

  filename = trim(data_dir)//"/average_grain_size.fits.gz"

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou(unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  naxis=1
  naxes(1)=nc

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
  !call ftphps(unit,simple,bitpix,naxis,naxes,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,a_moyen,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine taille_moyenne_grains

!******************************************************************************

subroutine ecriture_sed(ised)

  implicit none

  integer, intent(in) :: ised

  integer :: lambda
  real :: factor
  real, dimension(n_lambda2) :: n_sent_photons

  character(len=512) :: filename

  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(5) :: naxes
  integer :: group,fpixel,nelements

  logical :: simple, extend

  real, save :: L_bol1
  real :: L_bol2, E_photon1

  !! SED writing
  if (ised ==1) then
     filename = "!"//trim(data_dir)//"/.sed_th.fits.gz"
  else
     filename = "!"//trim(data_dir)//"/sed_mc.fits.gz"
     if (lProDiMo) write(*,*) "WARNING: sed_mc.fits.gz will be noisy due to the use of ProDiMo mode"
  endif

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  !  Initialize parameters about the FITS image
  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.
  group=1
  fpixel=1

  ! Photon energy / Time
  ! It gives lambda Flambda at a distance = R_star
  ! E_photon = sigma*T_star**4  / (real(n_photons_loop)*real(n_photons_eq_th)) * real(N_thet)*real(N_phi)
  ! It gives lambda Flambda on the detector
  if (l_sym_centrale) then
     !E_photon = L_tot  / (real(n_photons_loop)*real(n_photons_eq_th)*(distance*pc_to_AU)**2) * real(N_thet)*real(N_phi)
     E_photon1 = L_packet_th * (real(N_thet)*real(N_phi)/four_pi) / (distance*pc_to_AU)**2
  else
     E_photon1 = L_packet_th * (real(2*N_thet)*real(N_phi)/four_pi) / (distance*pc_to_AU)**2
  endif

  if (ised == 1) then
     ! It gives lambda Flambda on the detector

     naxis=3
     naxes(1)=n_lambda
     naxes(2)=N_thet
     naxes(3)=N_phi

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     !  Write the array to the FITS file.
     nelements=naxes(1)*naxes(2)*naxes(3)

     do lambda=1,n_lambda
        factor =  E_photon1 * tab_lambda(lambda)/tab_delta_lambda(lambda)
        sed1_io(lambda,:,:) = sum(sed(lambda,:,:,:),dim=3) * factor
     enddo

     ! the e means real*4
     call ftppre(unit,group,fpixel,nelements,sed1_io,status)

     L_bol1 = sum(sed) * E_photon1
  else
     ! Total energy emitted at a distance equal to the stellar radius
     ! we choose this distance to calibrate the flux / pi*B(lambda)
     do lambda=1, n_lambda2
        n_sent_photons(lambda) = real(sum(n_phot_envoyes(lambda,:)))
        E_totale(lambda) = E_totale(lambda)/n_sent_photons(lambda)
     enddo

     naxis=4
     naxes(1)=n_lambda2
     naxes(2)=N_thet
     naxes(3)=N_phi
     naxes(4)=9

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     !  Write the array to the FITS file.
     nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)

     do lambda=1,n_lambda2
        factor = E_totale(lambda) * tab_lambda(lambda) * 1.0e-6
        sed2_io(lambda,:,:,1) = sum(sed(lambda,:,:,:),dim=3) * factor
        sed2_io(lambda,:,:,2) = sum(sed_q(lambda,:,:,:),dim=3) * factor
        sed2_io(lambda,:,:,3) = sum(sed_u(lambda,:,:,:),dim=3) * factor
        sed2_io(lambda,:,:,4) = sum(sed_v(lambda,:,:,:),dim=3) * factor
        sed2_io(lambda,:,:,5) = sum(sed_star(lambda,:,:,:),dim=3) * factor
        sed2_io(lambda,:,:,6) = sum(sed_star_scat(lambda,:,:,:),dim=3) * factor
        sed2_io(lambda,:,:,7) = sum(sed_disk(lambda,:,:,:),dim=3) * factor
        sed2_io(lambda,:,:,8) = sum(sed_disk_scat(lambda,:,:,:),dim=3) * factor
        sed2_io(lambda,:,:,9) = sum(n_phot_sed(lambda,:,:,:),dim=3)
     enddo

     call ftppre(unit,group,fpixel,nelements,sed2_io,status)

     call ftpkys(unit,'FLUX_1',"I = total flux",' ',status)
     call ftpkys(unit,'FLUX_2',"Q",' ',status)
     call ftpkys(unit,'FLUX_3',"U",' ',status)
     call ftpkys(unit,'FLUX_4',"V",' ',status)
     call ftpkys(unit,'FLUX_5',"direct star light",' ',status)
     call ftpkys(unit,'FLUX_6',"scattered star light",' ',status)
     call ftpkys(unit,'FLUX_7',"direct thermal emission",' ',status)
     call ftpkys(unit,'FLUX_8',"scattered thermal emssion",' ',status)
     call ftpkys(unit,'FLUX_9',"number of packets",' ',status)

     L_bol2 = 0.0
     do lambda=1,n_lambda
        L_bol2 = L_bol2 + sum(sed(lambda,:,:,:))*tab_delta_lambda(lambda)*1.0e-6*E_totale(lambda)
     enddo

     if ((lsed_complete).and.(ltemp)) then
        if (L_bol1 > 0.) then
           write(*,*) "Flux conservation to within ",  (L_bol2-L_bol1)/L_bol1 * 100, "%  between the two methods"
        else
           write(*,*) "Lbol1=", L_bol1
           write(*,*) "Lbol2=", L_bol2
        endif
     endif

  endif ! ised

  call ftpkys(unit,'BUNIT',"W.m-2",'lambda.F_lambda',status)

  ! Second HDU with wavelength
  call FTCRHD(unit, status)
  bitpix=-32
  naxis=1
  naxes(1)=n_lambda
  nelements=naxes(1)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1

  ! the e means real*4
  call ftppre(unit,group,fpixel,nelements,real(tab_lambda,kind=sp),status)

  call ftpkys(unit,'BUNIT',"micron",' ',status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

!  write(*,*) "Nbre paquets recus", real(n_photons_loop)*real(n_photons_eq_th), sum(sed), sum(sed)/(real(n_photons_loop)*real(n_photons_eq_th))

  return

end subroutine ecriture_sed

!**********************************************************************

subroutine ecriture_pops(imol,ext)

  implicit none

  integer, intent(in) :: imol
  character(len=32), intent(in), optional :: ext

  character(len=512) :: filename
  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(3) :: naxes
  integer :: group,fpixel,nelements
  logical :: simple, extend

  if (present(ext)) then
     filename = trim(data_dir2(imol))//'/populations'//trim(ext)//'.fits.gz'
  else
     filename = trim(data_dir2(imol))//'/populations.fits.gz'
  endif

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  simple=.true.
  ! the - sign means we write reals in the fits
  bitpix=-32
  extend=.true.

  naxis=2
  naxes(1)=n_cells
  naxes(2)=nLevels

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  !  Write the array to the FITS file.
  group=1
  fpixel=1
  nelements=naxes(1)*naxes(2)

  call ftppre(unit,group,fpixel,nelements,tab_nLevel,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  return

end subroutine ecriture_pops

!**********************************************************************

subroutine ecriture_spectre(imol)

  implicit none

  integer, intent(in) :: imol

  character(len=512) :: filename
  integer :: status,unit,blocksize,bitpix,naxis
  integer, dimension(6) :: naxes
  integer :: group,fpixel,nelements, iv, xcenter,i
  logical :: simple, extend

  real, dimension(:,:,:), allocatable ::  O ! nv, nTrans, n_cells
  real, dimension(mol(imol)%nTrans_rayTracing) :: freq
  integer, dimension(mol(imol)%nTrans_rayTracing) :: index_trans

  real, dimension(:,:,:), allocatable :: spectrum_casa, spectrum_v

  real :: pixel_scale_x, pixel_scale_y, W2m2_to_Jy, factor

  filename = trim(data_dir2(imol))//'/lines'//trim(cube_ext())

  !  Get an unused Logical Unit Number to use to open the FITS file.
  status=0
  call ftgiou (unit,status)

  !  Create the new empty FITS file.
  blocksize=1
  call ftinit(unit,fits_overwrite(filename),blocksize,status)

  simple=.true.
  extend=.true.
  group=1
  fpixel=1

  !------------------------------------------------------------------------------
  ! Line map
  !------------------------------------------------------------------------------
  bitpix=-32

  if (lcasa) then
     naxis=3
     naxes(1)=npix_x
     naxes(2)=npix_y
     naxes(3)=mol(imol)%n_speed_rt ! velocity
     nelements=naxes(1)*naxes(2)*naxes(3)
     allocate(spectrum_casa(naxes(1),naxes(2),naxes(3)))
  else
     naxis=6
     if (RT_line_method==1) then
        naxes(1)=1
        naxes(2)=1
     else
        naxes(1)=npix_x
        naxes(2)=npix_y
     endif
     naxes(3)=mol(imol)%n_speed_rt
     naxes(4)=mol(imol)%nTrans_rayTracing
     naxes(5)=RT_n_incl
     naxes(6)=RT_n_az
     nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)*naxes(5)*naxes(6)
  endif

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  ! RA, DEC, reference pixel & pixel scale in degrees
  call ftpkys(unit,'CTYPE1',"RA---TAN",' ',status)
  call ftpkye(unit,'CRVAL1',0.,-7,'RAD',status)
  call ftpkyj(unit,'CRPIX1',npix_x/2+1,'',status)
  pixel_scale_x = -map_size / (npix_x * distance * zoom) * arcsec_to_deg ! astronomy oriented (negative)
  call ftpkye(unit,'CDELT1',pixel_scale_x,-7,'pixel scale x [deg]',status)
  call ftpkys(unit,'CUNIT1',"deg",'',status)

  call ftpkys(unit,'CTYPE2',"DEC--TAN",' ',status)
  call ftpkye(unit,'CRVAL2',0.,-7,'DEC',status)
  call ftpkyj(unit,'CRPIX2',npix_y/2+1,'',status)
  pixel_scale_y = map_size / (npix_y * distance * zoom) * arcsec_to_deg
  call ftpkye(unit,'CDELT2',pixel_scale_y,-7,'pixel scale y [deg]',status)
  call ftpkys(unit,'CUNIT2',"deg",'',status)

  call ftpkys(unit,'CTYPE3',"VELO-LSR",'[km/s]',status)
  call ftpkye(unit,'CRVAL3',real(mol(imol)%vmin_center_rt * m_to_km + v_syst),-7,'',status)
  call ftpkyj(unit,'CRPIX3',1,'',status)
  call ftpkye(unit,'CDELT3',real((mol(imol)%vmax_center_rt-mol(imol)%vmin_center_rt) &
       /(mol(imol)%n_speed_rt-1) * m_to_km),-7,'delta_V [km/s]',status)
  call ftpkys(unit,'CUNIT3',"km/s",'',status)

  if (lcasa) then
     call ftpkys(unit,'BUNIT',"JY/PIXEL",'',status)
     call ftpkyd(unit,'RESTFREQ',Transfreq(mol(imol)%index_trans_ray_tracing(1)),-7,'',status)
     call ftpkys(unit,'BTYPE',"Intensity",' ',status)
  else
     if (lJy) then
        call ftpkys(unit,'BUNIT',"JY/PIXEL",'',status)
     else
        call ftpkys(unit,'BUNIT',"W.m-2.pixel-1",'nu.F_nu',status)
     endif

  endif
  !  call ftpkye(unit,'vmax_center',mol(imol)%vmax_center_output,-8,'m/s',status)

  if (mol(imol)%l_sym_ima) then ! BUG : it also reverses the Cmb slope but it is not very serious
     if (RT_line_method==1) then
        ! Only half of the disk is sampled (phi in [0, pi], pixels covering 2 pi/n_phi_RT,
        ! i.e. twice the flux of that half): the other half gives the same spectrum mirrored
        ! in velocity. The velocity grid is symmetric (checked when setting l_sym_ima), so
        ! velocity -v is channel n_speed_rt-iv+1: F(v) = (S(v) + S(-v)) / 2
        allocate(spectrum_v(size(spectrum,4),size(spectrum,5),size(spectrum,6)))
        do iv = 1, mol(imol)%n_speed_rt/2
           spectrum_v(:,:,:) = 0.5 * (spectrum(1,1,iv,:,:,:) + spectrum(1,1,mol(imol)%n_speed_rt-iv+1,:,:,:))
           spectrum(1,1,iv,:,:,:) = spectrum_v(:,:,:)
           spectrum(1,1,mol(imol)%n_speed_rt-iv+1,:,:,:) = spectrum_v(:,:,:)
        enddo
        deallocate(spectrum_v)
     else
        xcenter = npix_x/2 + modulo(npix_x,2)
        if (lkeplerian) then ! line profile inverted on both sides
           !iv_center = mol(imol)%n_speed_rt/2
           do i=xcenter+1,npix_x
              do iv=1, mol(imol)%n_speed_rt
                 spectrum(i,:,iv,:,:,:) = spectrum(npix_x-i+1,:,mol(imol)%n_speed_rt-iv+1,:,:,:)
              enddo
           enddo
        else ! infall : same line profile on both sides
           do i=xcenter+1,npix_x
              spectrum(i,:,:,:,:,:) = spectrum(npix_x-i+1,:,:,:,:,:)
           enddo
        endif
     endif ! lkeplerian
  endif ! l_sym_image

  factor = 1.0
  if (lcasa) then
     W2m2_to_Jy = 1e26 / Transfreq(mol(imol)%index_trans_ray_tracing(1))

     spectrum_casa(:,:,:) = spectrum(:,:,:,1,1,1) * W2m2_to_Jy

     ! Write the array to the FITS file.
     call ftppre(unit,group,fpixel,nelements,spectrum_casa,status)
     deallocate(spectrum_casa)
  else
     if (lJy) then
        factor = 1e26 / Transfreq(mol(imol)%index_trans_ray_tracing(1))
        spectrum = spectrum * factor
     endif

     ! Write the array to the FITS file.
     call ftppre(unit,group,fpixel,nelements,spectrum,status)
  endif

  if (.not.lcasa) then

     !------------------------------------------------------------------------------
     ! HDU 2 : Continuum map
     !------------------------------------------------------------------------------
     bitpix=-32
     naxis=5
     if (RT_line_method==1) then
        naxes(1)=1
        naxes(2)=1
     else
        naxes(1)=npix_x
        naxes(2)=npix_y
     endif
     naxes(3)=mol(imol)%nTrans_rayTracing
     naxes(4)=RT_n_incl
     naxes(5)=RT_n_az
     nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)*naxes(5)

     ! create new hdu
     call ftcrhd(unit, status)

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     if (l_sym_ima.and.(RT_line_method==2)) then
        xcenter = npix_x/2 + modulo(npix_x,2)
        do i=xcenter+1,npix_x
           continu(i,:,:,:,:) = continu(npix_x-i+1,:,:,:,:)
        enddo
     endif ! l_sym_image

     !  Write the array to the FITS file.
     call ftppre(unit,group,fpixel,nelements,continu * factor,status)

     !------------------------------------------------------------------------------
     ! HDU 3 : Transition numbers
     !------------------------------------------------------------------------------
     bitpix=32
     naxis = 1
     naxes(1) = mol(imol)%nTrans_rayTracing
     nelements = naxes(1)

     ! create new hdu
     call ftcrhd(unit, status)

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     do i=1, mol(imol)%nTrans_rayTracing
        index_trans(i) = mol(imol)%index_trans_ray_tracing(i)
     enddo

     !  Write the array to the FITS file.
     call ftpprj(unit,group,fpixel,nelements,index_trans,status)

     !------------------------------------------------------------------------------
     ! HDU 4 : Transition frequencies
     !------------------------------------------------------------------------------
     bitpix=-32
     naxis = 1
     naxes(1) = mol(imol)%nTrans_rayTracing
     nelements = naxes(1)

     ! create new hdu
     call ftcrhd(unit, status)

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     do i=1,mol(imol)%nTrans_rayTracing
        freq(i) = Transfreq(mol(imol)%index_trans_ray_tracing(i))
     enddo

     !  Write the array to the FITS file.
     call ftppre(unit,group,fpixel,nelements,freq,status)

     !------------------------------------------------------------------------------
     ! HDU 5 : Velocities
     !------------------------------------------------------------------------------
     bitpix=-32
     naxis = 1
     naxes(1) = mol(imol)%n_speed_rt
     nelements = naxes(1)

     ! create new hdu
     call ftcrhd(unit, status)

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     !  Write the array to the FITS file.
     call ftppre(unit,group,fpixel,nelements,real(tab_speed_rt + v_syst * km_to_m),status)
  endif ! lcasa

  ! extra hdu with star positions
  call write_star_properties(unit,status)

  !  Close the file and free the unit number.
  call ftclos(unit, status)
  call ftfiou(unit, status)

  !  Check for any error, and if so print out error messages
  if (status > 0) call print_error(status)

  !------------------------------------------------------------------------------
  ! Origin
  !------------------------------------------------------------------------------
  if (lorigine) then
     allocate(O(mol(imol)%n_speed_rt,mol(imol)%nTrans_rayTracing,n_cells))
     O = 0.0;
     do i=1, nb_proc
        O(:,:,:) =  O(:,:,:) +  origine_mol(:,:,:,i)
     enddo

     filename = trim(data_dir2(imol))//'/origine.fits.gz'

     !  Get an unused Logical Unit Number to use to open the FITS file.
     status=0
     call ftgiou (unit,status)

     !  Create the new empty FITS file.
     blocksize=1
     call ftinit(unit,fits_overwrite(filename),blocksize,status)

     simple=.true.
     ! the - sign means we write reals in the fits
     bitpix=-32
     extend=.true.

     naxis=4
     naxes(1)=mol(imol)%n_speed_rt
     naxes(2)=mol(imol)%nTrans_rayTracing
     naxes(3)=n_cells

     !  Write the required header keywords.
     call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

     !  Write the array to the FITS file.
     group=1
     fpixel=1
     nelements=naxes(1)*naxes(2)*naxes(3)

     call ftppre(unit,group,fpixel,nelements,O,status)

     !  Close the file and free the unit number.
     call ftclos(unit, status)
     call ftfiou(unit, status)

     !  Check for any error, and if so print out error messages
     if (status > 0) call print_error(status)
  endif ! lorigine

  return

end subroutine ecriture_spectre

!**********************************************************************
subroutine write_atomic_maps(atom)
   use dust_ray_tracing, only  : tab_RT_az,tab_RT_incl
   !wavelength are written in air.
   ! no symmetry at the moment.
   !there is a test before on atom%lline.
   type (AtomType), intent(in) :: atom

   integer :: status,unit,blocksize,bitpix,naxis
   integer, dimension(6) :: naxes
   integer :: group,fpixel,nelements
   integer :: n, kr, i, j
   logical :: simple, extend
   character(len=10) :: transition
   real :: pixel_scale_x, pixel_scale_y, lam0
   real(kind=dp) :: lam0_air(1), lam0_vac(1)
   real(kind=dp), allocatable :: lambda_loc(:)
   integer :: iaz, ii
   character(len=20) :: im_ori

   write(*,*) "Writing "//trim(atom%id)//" lines Flux maps..."

   blocksize=1
   simple=.true.
   extend=.true.
   group=1
   fpixel=1
   bitpix=-64

   naxis=5
   naxes(1) = npix_x
   naxes(2) = npix_y
   !naxes(3) = Nlam
   naxes(4)=RT_n_incl
   naxes(5)=RT_n_az
   nelements=naxes(1)*naxes(2)*naxes(4)*naxes(5)

   if (lmagnetized) then
      naxes(6) = 3
      !naxis = 6
   endif

   !write maps only for those transitions in i_trans_raytracing and j_trans_raytracing

   if (lsepar_ori) then
      naxes(4)=1
      naxes(5)=1
      nelements=naxes(1)*naxes(2)*naxes(4)*naxes(5)
      do n=1, atom%nTrans_raytracing
         i = atom%i_Trans_rayTracing(n)
         j = atom%j_Trans_rayTracing(n)
         kr = atom%ij_to_trans(i,j)

         lam0 = real(atom%lines(kr)%lambda0)
         write(transition, '(1F6.4)') lam0*m_to_km !line j that we follow among all lines.

         !In image mode, Nblue and Nred (so Nlambda) takes into account possible velocity shifts
         ! naxes(3) = atom%lines(kr)%Nred+dk_max - atom%lines(kr)%Nblue-dk_min +1
         naxes(3) = atom%lines(kr)%Nlambda
         allocate(lambda_loc(naxes(3)))
         lambda_loc(:) = vacuum2air(naxes(3),tab_lambda_nm(atom%lines(kr)%Nb:atom%lines(kr)%Nr))
         lam0_vac(1) = atom%lines(kr)%lambda0
         lam0_air(:) = vacuum2air(1,lam0_vac)

         ! a lots of informations is duplicated for each transition.
         do ii=1, RT_n_incl
            do iaz=1, RT_n_az

               write(im_ori, '("_i=",(1F5.1),"a=",(1F5.1))') tab_rt_incl(ii), tab_rt_az(iaz)

               status=0
               call ftgiou (unit,status)


               call ftinit(unit,fits_overwrite(trim(data_dir_atom)//"/"//trim(atom%ID)//"_line_"//trim(adjustl(transition))//&
                                    trim(adjustl(im_ori))//trim(cube_ext())),blocksize,status)

               call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
               if (status > 0) call print_error(status)
               call ftpkys(unit,'CTYPE1',"RA---TAN",' ',status)
               call ftpkye(unit,'CRVAL1',0.,-7,'RAD',status)
               call ftpkyj(unit,'CRPIX1',npix_x/2+1,'',status)
               pixel_scale_x = -map_size / (npix_x * distance * zoom) * arcsec_to_deg ! astronomy oriented (negative)
               call ftpkye(unit,'CDELT1',pixel_scale_x,-7,'pixel scale x [deg]',status)
               call ftpkys(unit,'CUNIT1',"deg",'',status)

               call ftpkys(unit,'CTYPE2',"DEC--TAN",' ',status)
               call ftpkye(unit,'CRVAL2',0.,-7,'DEC',status)
               call ftpkyj(unit,'CRPIX2',npix_y/2+1,'',status)
               pixel_scale_y = map_size / (npix_y * distance * zoom) * arcsec_to_deg
               call ftpkye(unit,'CDELT2',pixel_scale_y,-7,'pixel scale y [deg]',status)
               call ftpkys(unit,'CUNIT2',"deg",'',status)

               call ftpkys(unit,'BUNIT',"W.m-2.Hz-1.pixel-1",'F_nu',status)

               call ftpkye(unit,'imin',tab_RT_incl(ii),-7,'degress',status)
               call ftpkye(unit,'imax',tab_RT_incl(ii),-7,'degress',status)

               call ftpkye(unit,'azmin',tab_RT_az(iaz),-7,'degress',status)
               call ftpkye(unit,'azmax',tab_RT_az(iaz),-7,'degress',status)

               call ftpkyj(unit,'i',atom%lines(kr)%i,'',status)
               call ftpkyj(unit,'j',atom%lines(kr)%j,'',status)
               call ftpkyd(unit,'gi',atom%g(atom%lines(kr)%i),-7,'',status)
               call ftpkyd(unit,'gj',atom%g(atom%lines(kr)%j),-7,'',status)
               call ftpkyd(unit,'lambda0',lam0_air(1),-7,'nm (air)',status)
               call ftpkyd(unit,'nu0',1d-6*c_light / atom%lines(kr)%lambda0,-7,'10^15 Hz',status)

               call ftpkys(unit,'CTYPE3',"LAMBDA",'[nm]',status)
               call ftpkyd(unit,'CRVAL3',lambda_loc(naxes(3))*1d-3,-7,'',status)
               call ftpkyj(unit,'CRPIX3',naxes(3),'',status)
               call ftpkyd(unit,'CDELT3',1d-3*sum(lambda_loc(2:naxes(3))-lambda_loc(1:naxes(3)-1))/&
                                       real(naxes(3)-1),-7,'delta_lambda [micron]',status)
               call ftpkys(unit,'CUNIT3',"micron",'',status)


               call ftpprd(unit,group,fpixel,naxes(3)*nelements,atom%lines(kr)%map(:,:,:,ii,iaz),status)
               if (status > 0) call print_error(status)

               !new hdu for zeeman pol
               !if (lmagnetized and atom%lines(kr)%polarizable) then ...

               !create new hdu for lambda grid
               call ftcrhd(unit, status)
               if (status > 0) call print_error(status)
               call ftphpr(unit,simple,bitpix,1,naxes(3),0,1,extend,status)
               if (status > 0) call print_error(status)
               call ftpkys(unit, "UNIT", "nm (air)", "", status)
               call ftpprd(unit,group,fpixel,naxes(3),lambda_loc,status)

               call ftclos(unit, status)
               if (status > 0) then
                  call print_error(status)
               endif
               call ftfiou(unit, status)
               if (status > 0) then
                  call print_error(status)
               endif

            enddo !N_az
         enddo !N_incl
         deallocate(lambda_loc)
      enddo !over all ray-traced transitions for that atom.
   else
   !write all orientation to a single fits file
      do n=1, atom%nTrans_raytracing
         i = atom%i_Trans_rayTracing(n)
         j = atom%j_Trans_rayTracing(n)
         kr = atom%ij_to_trans(i,j)

         status=0
         call ftgiou (unit,status)

         ! write(transition, '(1I10)') kr !line kr that we follow among all lines.
         lam0 = real(atom%lines(kr)%lambda0)
         write(transition, '(1F6.4)') lam0*m_to_km !line j that we follow among all lines.
         ! write(transition, '(1I6)') nint(lam0*10)
         call ftinit(unit,fits_overwrite(trim(data_dir_atom)//"/"//trim(atom%ID)//"_line_"// &
              trim(adjustl(transition))//trim(cube_ext())),blocksize,status)

         !In image mode, Nblue and Nred (so Nlambda) takes into account possible velocity shifts
         ! naxes(3) = atom%lines(kr)%Nred+dk_max - atom%lines(kr)%Nblue-dk_min +1
         naxes(3) = atom%lines(kr)%Nlambda
         allocate(lambda_loc(naxes(3)))
         lambda_loc(:) = vacuum2air(naxes(3),tab_lambda_nm(atom%lines(kr)%Nb:atom%lines(kr)%Nr))
         lam0_vac(1) = atom%lines(kr)%lambda0
         lam0_air(:) = vacuum2air(1,lam0_vac)

         call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
         if (status > 0) call print_error(status)
         call ftpkys(unit,'CTYPE1',"RA---TAN",' ',status)
         call ftpkye(unit,'CRVAL1',0.,-7,'RAD',status)
         call ftpkyj(unit,'CRPIX1',npix_x/2+1,'',status)
         pixel_scale_x = -map_size / (npix_x * distance * zoom) * arcsec_to_deg ! astronomy oriented (negative)
         call ftpkye(unit,'CDELT1',pixel_scale_x,-7,'pixel scale x [deg]',status)
         call ftpkys(unit,'CUNIT1',"deg",'',status)

         call ftpkys(unit,'CTYPE2',"DEC--TAN",' ',status)
         call ftpkye(unit,'CRVAL2',0.,-7,'DEC',status)
         call ftpkyj(unit,'CRPIX2',npix_y/2+1,'',status)
         pixel_scale_y = map_size / (npix_y * distance * zoom) * arcsec_to_deg
         call ftpkye(unit,'CDELT2',pixel_scale_y,-7,'pixel scale y [deg]',status)
         call ftpkys(unit,'CUNIT2',"deg",'',status)

         call ftpkys(unit,'BUNIT',"W.m-2.Hz-1.pixel-1",'F_nu',status)

         !linear in cos(i)
         call ftpkye(unit,'imin',minval(tab_RT_incl),-7,'degress',status)
         call ftpkye(unit,'imax',maxval(tab_RT_incl),-7,'degress',status)
         !linear
         call ftpkye(unit,'azmin',minval(tab_RT_az),-7,'degress',status)
         call ftpkye(unit,'azmax',maxval(tab_RT_az),-7,'degress',status)

         call ftpkyj(unit,'i',atom%lines(kr)%i,'',status)
         call ftpkyj(unit,'j',atom%lines(kr)%j,'',status)
         call ftpkyd(unit,'gi',atom%g(atom%lines(kr)%i),-7,'',status)
         call ftpkyd(unit,'gj',atom%g(atom%lines(kr)%j),-7,'',status)
         call ftpkyd(unit,'lambda0',lam0_air(1),-7,'nm (air)',status)
         call ftpkyd(unit,'nu0',1d-6*c_light / atom%lines(kr)%lambda0,-7,'10^15 Hz',status)

         call ftpkys(unit,'CTYPE3',"LAMBDA",'[nm]',status)
         ! call ftpkyd(unit,'CRVAL3',lam0_air(1)*1d-3,-7,'',status)
         call ftpkyd(unit,'CRVAL3',lambda_loc(naxes(3))*1d-3,-7,'',status)
         call ftpkyj(unit,'CRPIX3',naxes(3),'',status)
         call ftpkyd(unit,'CDELT3',1d-3*sum(lambda_loc(2:naxes(3))-&
                  lambda_loc(1:naxes(3)-1))/real(naxes(3)-1),-7,'delta_lambda [micron]',status)
         call ftpkys(unit,'CUNIT3',"micron",'',status)

         ! call ftpkys(unit,'CTYPE4',"cos(i)",'',status)
         ! call ftpkye(unit,'CRVAL4',0.0,-7,'',status)
         ! call ftpkyj(unit,'CRPIX4',size(tab_rt_incl),'',status)
         ! call ftpkyd(unit,'CDELT4',abs(cos(tab_rt_incl(1))-cos(tab_rt_incl(2))),-7,'delta_cos(i)',status)
         ! call ftpkys(unit,'CUNIT4'," ",'',status)
         ! call ftpkys(unit,'CTYPE5',"azim",'',status)
         ! call ftpkye(unit,'CRVAL5',0.0,-7,'',status)
         ! call ftpkyj(unit,'CRPIX5',size(tab_rt_az),'',status)
         ! call ftpkyd(unit,'CDELT5',abs(tab_rt_az(1)-tab_rt_az(2)),-7,'delta_azim',status)
         ! call ftpkys(unit,'CUNIT5'," ",'',status)

         call ftpprd(unit,group,fpixel,naxes(3)*nelements,atom%lines(kr)%map,status)
         if (status > 0) call print_error(status)

         !new hdu for zeeman pol
         !if (lmagnetized and atom%lines(kr)%polarizable) then ...

         !create new hdu for lambda grid
         call ftcrhd(unit, status)
         if (status > 0) call print_error(status)
         call ftphpr(unit,simple,bitpix,1,naxes(3),0,1,extend,status)
         if (status > 0) call print_error(status)
         call ftpkys(unit, "UNIT", "nm (air)", "", status)
         call ftpprd(unit,group,fpixel,naxes(3),lambda_loc,status)
         deallocate(lambda_loc)

         call ftclos(unit, status)
         if (status > 0) then
            call print_error(status)
         endif
         call ftfiou(unit, status)
         if (status > 0) then
            call print_error(status)
         endif

      enddo !over all ray-traced transitions for that atom.
   endif !lsepar_ori

   return
end subroutine write_atomic_maps

!**********************************************************************

subroutine write_total_flux()
   integer :: status,unit,blocksize,bitpix,naxis
   integer, dimension(6) :: naxes
   integer :: group,fpixel,nelements
   logical :: simple, extend
   real(kind=dp) :: lambda_air(N_lambda)

   write(*,*) "Writing total Flux to fits..."

   blocksize=1
   simple=.true.
   extend=.false.
   group=1
   fpixel=1
   bitpix=-64

   !  Get an unused Logical Unit Number to use to open the FITS file.
   status=0
   call ftgiou (unit,status)

    !  Create the new empty FITS file.

   call ftinit(unit,fits_overwrite(trim(data_dir_atom)//"/flux"//trim(cube_ext())),blocksize,status)

   naxis = 3
   naxes(1) = N_lambda
   naxes(2) = RT_n_incl
   naxes(3) = RT_n_az

   nelements = naxes(1)*naxes(2)*naxes(3)

   !  Write the required header keywords.
   call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
   if (status > 0) then
      call print_error(status)
   endif
   call ftpkys(unit,'BUNIT',"W/m2/Hz/pixel",'Fnu',status)
   call ftpkye(unit,'TIME',real(simu_time),-7,'s',status)

   !  Write the array to the FITS file.
   call ftpprd(unit,group,fpixel,nelements,sum(Flux_total(:,:,:,:),dim=4),status)
   ! 	call ftpprd(unit,group,fpixel,nelements,Flux(:,:,:),status)
   if (status > 0) then
      call print_error(status)
   endif

   !write stokes flux


   ! create new hdu for wavelength grid
   call ftcrhd(unit, status)

   if (status > 0) then
      call print_error(status)
   endif

   lambda_air(:) = vacuum2air(N_lambda, tab_lambda_nm)

   naxis = 1
   naxes(1) = N_lambda
   call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)
   call ftpkys(unit, "UNIT", "nm (air)", "", status)
   call ftpprd(unit,group,fpixel,N_lambda,lambda_air,status)
   if (status > 0) then
      call print_error(status)
   endif


   ! Close the file and free the unit number.
    call ftclos(unit, status)
    if (status > 0) then
       call print_error(status)
    endif

    call ftfiou(unit, status)
    if (status > 0) then
       call print_error(status)
    endif

   return
end subroutine write_total_flux

!**********************************************************************

subroutine write_star_properties(unit,status)
  ! Create 3 extra hdu with :
  ! - the position of the stars
  ! - the radial velocity of the stars
  ! - the mass, Teff and radius of the stars

  use dust_ray_tracing, only : star_position, star_vr
  use parameters, only : star

  integer, intent(in) :: unit
  integer, intent(inout) :: status

  integer :: bitpix,naxis
  integer, dimension(4) :: naxes
  integer :: group,fpixel,nelements
  logical :: simple, extend

  real, dimension(3,n_stars) :: star_prop

  group=1
  fpixel=1
  bitpix=-32

  naxis = 4
  naxes(1) = n_stars
  naxes(2)= RT_n_incl
  naxes(3)= RT_n_az
  naxes(4)= 2
  nelements=naxes(1)*naxes(2)*naxes(3)*naxes(4)

  ! create new hdu
  call ftcrhd(unit, status)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  call ftpkys(unit,'UNIT',"arcsec",'',status)

  !  Write the array to the FITS file.
  call ftppre(unit,group,fpixel,nelements,star_position,status)

  !------------------------
  ! radial velocities
  !------------------------
  naxis = 3
  naxes(1) = n_stars
  naxes(2)= RT_n_incl
  naxes(3)= RT_n_az
  nelements=naxes(1)*naxes(2)*naxes(3)

  ! create new hdu
  call ftcrhd(unit, status)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  call ftpkys(unit,'UNIT',"m/s",'',status)

  !  Write the array to the FITS file.
  call ftppre(unit,group,fpixel,nelements,star_vr,status)

  !---------------------------------
  ! Setllar properties : M, Teff, r
  !---------------------------------
  naxis = 2
  naxes(1) = 3
  naxes(2) = n_stars
  nelements=naxes(1)*naxes(2)

  ! create new hdu
  call ftcrhd(unit, status)

  !  Write the required header keywords.
  call ftphpr(unit,simple,bitpix,naxis,naxes,0,1,extend,status)

  call ftpkys(unit,'UNIT',"Msun, K, Rsun",'',status)

  star_prop(1,:) = star(1:n_stars)%M
  star_prop(2,:) = star(1:n_stars)%T
  star_prop(3,:) = star(1:n_stars)%r / Rsun_to_AU

  !  Write the array to the FITS file.
  call ftppre(unit,group,fpixel,nelements,star_prop,status)

  return

end subroutine write_star_properties

!**********************************************************************

end module output
