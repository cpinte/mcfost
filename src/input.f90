module input

  use parameters
  use mcfost_env
  use constants
  use molecular_emission
  use grains
  use read_DustEM
  use utils, only : in_dir
  use messages
  use wavelengths
  use temperature
  use density, only : dust_density_o_n_grains, gas_density, gas_mass, gas_density_midplane
  use grid, only : cell_map, volume

  implicit none

  character(len=512) :: Tfile = "./data_th/Temperature.fits.gz"
  character(len=512) :: Tfile_nLTE = "./data_th/Temperature_nLTE.fits.gz"
  character(len=512) :: Tfile_nRE = "./data_th/Temperature_nRE.fits.gz"

  contains


subroutine read_molecules_names(imol)

  integer, intent(in) :: imol

  character(len=80) :: junk
  character(len=512) :: filename, dir
  integer :: ios

  filename = trim(mol(imol)%filename)
  dir = in_dir(filename, mol_dir,  status=ios)
  if (ios /=0) then
     call error("molecule file cannot be found: "//trim(filename))
  else
     filename = trim(dir)//trim(filename) ;
     write(*,*) "Reading "//trim(filename) ;
  endif

  open(unit=1, file=filename, status="old")

  read(1,*) junk
  read(1,'(a)') junk
  mol(imol)%name = trim(adjustl(junk))
  close(unit=1)

  return

end subroutine read_molecules_names

!*************************************************************


subroutine readmolecule(imol)
  ! Reads the parameters of the molecule under study
  ! fills Aul, Bul, Blu + f, Level_energy, transfreq,
  ! iTransUpper, iTransLower + collision data

  use utils, only : split_line

  integer, intent(in) :: imol

  type coll_partner_t
     real, dimension(:), allocatable :: temps
     real, dimension(:,:), allocatable :: rates ! nTrans, nTemps
     integer, dimension(:), allocatable :: up, low
  end type coll_partner_t
  type(coll_partner_t), dimension(:), allocatable :: part
  integer :: n_known, n_trans_max, n_temps_max

  character(len=512) :: filename, dir
  character(len=80) :: junk, line
  character(len=20)  :: tokens(10)
  integer :: i, j, iLow, iUp, iPart, ios, numtokens
  real :: a, freq, eu, molecularWeight

  write(*,*) ""
  write(*,*) "-------------------------------------------------------"

  filename = trim(mol(imol)%filename)
  dir = in_dir(filename, mol_dir,  status=ios)
  if (ios /=0) then
     call error("molecule file cannot be found: "//trim(filename))
  else
     filename = trim(dir)//trim(filename) ;
     write(*,*) "Reading "//trim(filename) ;
  endif

  open(unit=1, file=filename, status="old")

  read(1,*) junk
  read(1,'(a)') junk
  mol(imol)%name = trim(adjustl(junk))

  read(1,*) junk
  read(1,*) molecularWeight
  mol(imol)%molecularWeight = molecularWeight

  read(1,*) junk
  read(1,*) nLevels

  allocate(Level_energy(nLevels),stat_weight_g(nLevels),j_qnb(nLevels),v_qnb(nLevels))

  read(1,*) junk
  lrovib = .false.
  do i = 1, nLevels
     read(1,'(A)', iostat=ios) line
     call split_line(line, tokens, numTokens)

     ! Parse based on number of tokens
     read(tokens(1),*) j
     read(tokens(2),*) Level_energy(i)
     read(tokens(3),*) stat_weight_g(i)
     if (numTokens == 4) read(tokens(4),*) j_qnb(i) !
     if (numTokens == 5) then ! rovib file
        lrovib = .true.
        read(tokens(4),*) v_qnb(i)
        read(tokens(5),*) j_qnb(i)
     endif

     Level_energy(i) = Level_energy(i) / 8065.541  ! per cm to ev
  enddo

  read(1,*) junk
  read(1,*) nTrans_tot

  allocate(Aul(1:nTrans_tot),fAul(nTrans_tot))
  allocate(Bul(1:nTrans_tot),fBul(nTrans_tot))
  allocate(Blu(1:nTrans_tot),fBlu(nTrans_tot))
  allocate(transfreq(1:nTrans_tot))
  allocate(itransUpper(1:nTrans_tot))
  allocate(itransLower(1:nTrans_tot))
  read(1,*) junk
  do i = 1, nTrans_tot
     read(1,*) j, iUp, iLow, a, freq, eu

     Aul(i) = a ! en s-1
     transfreq(i) = freq*1.d9 ! passage en Hz
     itransUpper(i) = iUp
     itransLower(i) = iLow

     ! Transformation Aul -> Bul
     Bul(i) = a * (c_light**2)/(2.d0*hp*(transfreq(i))**3)
     ! Transformation Bul -> Blu
     Blu(i) = Bul(i) * stat_weight_g(iUp)/stat_weight_g(iLow)
  enddo

  fAul(:) = Aul(:) * hp * transfreq(:)/(4*pi)
  fBul(:) = Bul(:) * hp * transfreq(:)/(4*pi)
  fBlu(:) = Blu(:) * hp * transfreq(:)/(4*pi)

  read(1,*) junk
  read(1,*) nCollPart

  ! Partners read first: the rate arrays are sized from the largest partner
  allocate(nCollTrans(nCollPart), nCollTemps(nCollPart), collBetween(nCollPart), collPartner(nCollPart))
  allocate(part(nCollPart))
  do iPart = 1, nCollPart
     read(1,*) junk
     read(1,'(a)') collBetween(iPart)
     collPartner(iPart) = 0 ! left unchanged by a list-directed read of an empty value or "/"
     read(collBetween(iPart),*,iostat=ios) collPartner(iPart)
     if ((ios /= 0) .or. (collPartner(iPart) < 1) .or. (collPartner(iPart) > size(coll_partner_name))) then
        ! collision rates are not used in LTE
        if (.not.lmol_LTE) call error("unknown collision partner (LAMDA id 1 to 7 expected): "//trim(collBetween(iPart)))
        collPartner(iPart) = 0
     endif

     read(1,*) junk
     read(1,*) nCollTrans(iPart)

     read(1,*) junk
     read(1,*) nCollTemps(iPart)

     allocate(part(iPart)%temps(nCollTemps(iPart)), part(iPart)%rates(nCollTrans(iPart),nCollTemps(iPart)), &
          part(iPart)%up(nCollTrans(iPart)), part(iPart)%low(nCollTrans(iPart)))
     read(1,*) junk
     read(1,*) part(iPart)%temps(:)

     read(1,*) junk
     do j = 1, nCollTrans(iPart)
        read(1,*) i, part(iPart)%up(j), part(iPart)%low(j), part(iPart)%rates(j,:)
     enddo
  enddo

  ! max(0, .): maxval of an empty array (no collision partner) is the most negative integer
  n_trans_max = max(0, maxval(nCollTrans)) ; n_temps_max = max(0, maxval(nCollTemps))
  allocate(collTemps(nCollPart, n_temps_max))
  allocate(collRates(nCollPart, n_trans_max, n_temps_max))
  allocate(iCollUpper(nCollPart, n_trans_max), iCollLower(nCollPart, n_trans_max))
  collTemps = 0.0 ; collRates = 0.0 ; iCollUpper = 0 ; iCollLower = 0
  n_known = 0
  do iPart = 1, nCollPart
     collTemps(iPart,1:nCollTemps(iPart)) = part(iPart)%temps(:)
     collRates(iPart,1:nCollTrans(iPart),1:nCollTemps(iPart)) = part(iPart)%rates(:,:)
     iCollUpper(iPart,1:nCollTrans(iPart)) = part(iPart)%up(:)
     iCollLower(iPart,1:nCollTrans(iPart)) = part(iPart)%low(:)

     select case(collPartner(iPart))
     case(coll_H2, coll_pH2, coll_oH2, coll_He)
        n_known = n_known + 1
        if (.not.lmol_LTE) write(*,*) "Collision partner ", trim(coll_partner_name(collPartner(iPart)))
     case default
        if (.not.lmol_LTE) call warning("no density for collision partner "// &
             trim(coll_partner_name(collPartner(iPart)))//": collisions ignored")
     end select
  enddo
  deallocate(part)

  if ((n_known == 0) .and. (.not.lmol_LTE)) then
     call error("no collision partner with a known density (H2, p-H2, o-H2, He) in "//trim(filename))
  endif

  close(unit=1)

  write(*,*) ""
  write(*,*) "-------------------------------------------------------"
  write(*,*) trim(mol(imol)%name)//" molecular file read successfully"

  return

end subroutine readmolecule

!*************************************************************

subroutine lect_Temperature()

  integer :: status, readwrite, unit, blocksize,nfound,group,firstpix,nbuffer,npixels, hdutype
  character(len=1024) :: filename
  real :: nullval
  integer :: inullval
  integer, dimension(10) :: naxes ! ftgknj reads up to 10 NAXISn keywords
  logical :: anynull, there_is_dust
  integer, dimension(:,:), allocatable :: is_eq
  real, dimension(:), allocatable :: file_tab_Temp

  !future: lgas_transfer. Dust could not always be present in the gas RT.
  if (lemission_atom) then
     there_is_dust = (maxval(dust_density_o_n_grains) > 0_dp)
     if ( .not.there_is_dust ) then
        call warning("(lect_Temperature) Do not attempt to read Tdust file when there is not dust!")
        return
     endif
  endif

  if (lRE_LTE) then
     status=0
     !  Get an unused Logical Unit Number to use to open the FITS file.
     call ftgiou(unit,status)

     filename = temperature_filename(Tfile)
     write(*,*) "Reading temperature file : "//trim(filename)

     readwrite=0
     call ftopen(unit,filename,readwrite,blocksize,status)
     if (status /= 0) call error("temperature file needed")

     group=1
     firstpix=1
     nullval=-999

     !  determine the size of temperature file
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if (lVoronoi) then
        if (nfound /= 1) then
           write(*,*) "# fits file,   required"
           write(*,*) nfound, 1
           call error('failed to read the NAXISn keywords of '//trim(filename))
        endif
        if ((naxes(1) /= n_cells)) then
           write(*,*) "# fits file,   required"
           write(*,*) naxes(1), n_cells
           call error("Temperature.fits.gz does not have the right dimensions.")
        endif
        npixels=naxes(1)
     else
        if (l3D) then
           if (nfound /= 3) then
              write(*,*) "# fits file,   required"
              write(*,*) nfound, 3
              call error('failed to read the NAXISn keywords of '//trim(filename))
           endif
           if ((naxes(1) /= n_rad).or.(naxes(2) /= 2*nz).or.(naxes(3) /= n_az)) then
              write(*,*) "# fits file,   required"
              write(*,*) naxes(1), n_rad
              write(*,*) naxes(2), 2*nz
              write(*,*) naxes(3), n_az
              call error("Temperature.fits.gz does not have the right dimensions.")
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)
        else
           if (nfound /= 2) then
              write(*,*) "# fits file,   required"
              write(*,*) nfound, 2
              call error('failed to read the NAXISn keywords of '//trim(filename))
           endif

           if ((naxes(1) /= n_rad).or.(naxes(2) /= nz)) then
              call error("Temperature.fits.gz does not have the right dimensions.")
           endif
           npixels=naxes(1)*naxes(2)
        endif ! l3D
     endif ! lVoronoi

     call check_temperature_hdu(filename, 1, status, naxes(1), naxes(1), npixels, size(Tdust))
     nbuffer=npixels
     ! read_image
     call ftgpve(unit,group,firstpix,nbuffer,nullval,Tdust,anynull,status)
     if (status /= 0) call error("cannot read "//trim(filename))

     call ftclos(unit, status)
     call ftfiou(unit, status)
  endif

  if (lRE_nLTE) then
     status=0
     !  Get an unused Logical Unit Number to use to open the FITS file.
     call ftgiou(unit,status)

     filename = temperature_filename(Tfile_nLTE)
     write(*,*) "Reading temperature file : "//trim(filename)

     readwrite=0
     call ftopen(unit,filename,readwrite,blocksize,status)
     if (status /= 0) call error("temperature file needed")

     group=1
     firstpix=1
     nullval=-999

     ! determine the size of temperature file
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if (lVoronoi) then
        if (nfound /= 2) then
           write(*,*) "Found", nfound, "axes", naxes
           call error('failed to read the NAXISn keywords of '//trim(filename))
        endif
        npixels=naxes(1)*naxes(2)
     else
        if (l3D) then
           if (nfound /= 4) then
              write(*,*) "Found", nfound, "axes", naxes
              call error('failed to read the NAXISn keywords of '//trim(filename)//' file.')
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        else
           if (nfound /= 3) then
              write(*,*) "Found", nfound, "axes", naxes
              call error('failed to read the NAXISn keywords of '//trim(filename)//' file.')
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)
        endif
     endif

     call check_temperature_hdu(filename, 1, status, naxes(1), n_grains_RE_nLTE, npixels, size(Tdust_1grain))
     nbuffer=npixels
     ! read_image
     call ftgpve(unit,group,firstpix,nbuffer,nullval,Tdust_1grain,anynull,status)
     if (status /= 0) call error("cannot read "//trim(filename))

     call ftclos(unit, status)
     call ftfiou(unit, status)
  endif



  if (lnRE) then
     status=0
     !  Get an unused Logical Unit Number to use to open the FITS file.
     call ftgiou(unit,status)

     filename = temperature_filename(Tfile_nRE)
     write(*,*) "Reading temperature file : "//trim(filename)
     call init_tab_Temp() ! temperature grid of this run, compared with the grid of the file (HDU 3)

     readwrite=0
     call ftopen(unit,filename,readwrite,blocksize,status)
     if (status /= 0) call error("ERROR : temperature file needed")

     group=1
     firstpix=1
     nullval=-999

     ! HDU 1 : Teq
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if (lVoronoi) then
        if (nfound /= 2) then
           write(*,*) "Found", nfound, "axes", naxes
           call error('failed to read the NAXISn keywords of '//trim(filename)//' file.')
        endif
        npixels=naxes(1)*naxes(2)
     else
        if (l3D) then
           if (nfound /= 4) then
              call error('failed to read the NAXISn keywords of Temperature_nRE.fits.gz file HDU 1.')
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        else
           if (nfound /= 3) then
              call error('failed to read the NAXISn keywords of Temperature_nRE.fits.gz file HDU 1.')
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)
        endif
     endif
     call check_temperature_hdu(filename, 1, status, naxes(1), n_grains_nRE, npixels, size(Tdust_1grain_nRE))
     nbuffer=npixels
     ! read_image
     call ftgpve(unit,group,firstpix,nbuffer,nullval,Tdust_1grain_nRE,anynull,status)
     if (status /= 0) call error("cannot read HDU 1 of "//trim(filename))

     ! HDU 2 : is_eq
     call ftmahd(unit,2,hdutype,status)
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if (lVoronoi) then
        if (nfound /= 2) then
           write(*,*) "Found", nfound, "axes", naxes
           call error('failed to read the NAXISn keywords of '//trim(filename)//' file.')
        endif
        npixels=naxes(1)*naxes(2)
     else
        if (l3D) then
           if (nfound /= 4) then
              call error('failed to read the NAXISn keywords of Temperature_nRE.fits.gz file HDU 2.')
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        else
           if (nfound /= 3) then
              call error('failed to read the NAXISn keywords of Temperature_nRE.fits.gz file HDU 2.')
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)
        endif
     endif
     call check_temperature_hdu(filename, 2, status, naxes(1), n_grains_nRE, npixels, size(l_RE))
     nbuffer=npixels
     ! read_image: 1 if the grain is at equilibrium, 0 otherwise
     allocate(is_eq(size(l_RE,1),size(l_RE,2)))
     inullval = -999
     call ftgpvj(unit,group,firstpix,nbuffer,inullval,is_eq,anynull,status)
     if (status /= 0) call error("cannot read HDU 2 of "//trim(filename))
     l_RE = (is_eq == 1)
     deallocate(is_eq)

     ! HDU 3 : temperature grid, must be the grid of this run
     call ftmahd(unit,3,hdutype,status)
     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if ((status /= 0).or.(nfound /= 1)) call error("cannot read HDU 3 of "//trim(filename))
     if (naxes(1) /= n_T) then
        write(*,*) "Number of temperature bins: ", naxes(1), " in the file, ", n_T, " required (-nT)"
        call error(trim(filename)//" was computed with another temperature grid")
     endif
     allocate(file_tab_Temp(n_T))
     call ftgpve(unit,group,firstpix,n_T,nullval,file_tab_Temp,anynull,status)
     if (status /= 0) call error("cannot read HDU 3 of "//trim(filename))
     if (maxval(abs(file_tab_Temp - tab_Temp)) > 1.0e-5 * maxval(tab_Temp)) then
        write(*,*) "Temperature range: ", file_tab_Temp(1), file_tab_Temp(n_T), " in the file, ", &
             tab_Temp(1), tab_Temp(n_T), " required"
        call error(trim(filename)//" was computed with another temperature grid (-Tmax_PAH)")
     endif
     deallocate(file_tab_Temp)

     ! HDU 4 : proba temperature
     call ftmahd(unit,4,hdutype,status)

     call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)
     if (lVoronoi) then
        if (nfound /= 3) then
           write(*,*) "Found", nfound, "axes", naxes
           call error('failed to read the NAXISn keywords of '//trim(filename)//' file.')
        endif
        npixels=naxes(1)*naxes(2)*naxes(3)
     else
        if (l3D) then
           if (nfound /= 5) then
              call error('failed to read the NAXISn keywords of Temperature_nRE.fits.gz file HDU 4.')
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)*naxes(4)*naxes(5)
        else
           if (nfound /= 4) then
              call error('failed to read the NAXISn keywords of Temperature_nRE.fits.gz file HDU 4.')
           endif
           npixels=naxes(1)*naxes(2)*naxes(3)*naxes(4)
        endif
     endif
     if (naxes(2) /= n_grains_nRE) call error(trim(filename)//" HDU 4: wrong number of grains")
     call check_temperature_hdu(filename, 4, status, naxes(1), n_T, npixels, size(Proba_Tdust))
     nbuffer=npixels
     ! read_image
     call ftgpve(unit,group,firstpix,nbuffer,nullval,Proba_Tdust,anynull,status)
     if (status /= 0) call error("cannot read HDU 4 of "//trim(filename))

     call ftclos(unit, status)
     call ftfiou(unit, status)
  endif

  return

end subroutine lect_Temperature

!********************************************************************

subroutine check_temperature_hdu(filename, hdu, status, n_first, n_first_expected, npixels, n_expected)
  ! Checks a temperature file before reading an HDU into an array of n_expected elements:
  ! a file from another grid or grain distribution would overflow or misfill the array

  character(len=*), intent(in) :: filename
  integer, intent(in) :: hdu, status, n_first, n_first_expected, npixels, n_expected

  if (status /= 0) then
     write(*,*) "cfitsio status", status, "in HDU", hdu
     call error("cannot read the header of "//trim(filename))
  endif
  if ((n_first /= n_first_expected).or.(npixels /= n_expected)) then
     write(*,*) "HDU", hdu, ": first axis", n_first, ", size", npixels
     write(*,*) "required: first axis", n_first_expected, ", size", n_expected
     call error(trim(filename)//" does not match the grid or the grains of this model")
  endif

end subroutine check_temperature_hdu

!********************************************************************

function temperature_filename(file) result(filename)
  ! Path of a temperature file: default files (./data_th/...) are in the data
  ! directory of the run, root_dir/seed_dir/data_th; a file given with -Tfile is
  ! relative to root_dir unless it is an absolute path

  character(len=*), intent(in) :: file
  character(len=1024) :: filename

  if (index(file, "/") == 1) then
     filename = file
  else if (index(file, "./data_th/") == 1) then
     filename = trim(root_dir)//"/"//trim(seed_dir)//"/"//trim(file(3:))
  else
     filename = trim(root_dir)//"/"//trim(file)
  endif

end function temperature_filename

!**********************************************************************

function find_latest_hydro_iteration() result(latest)
  ! Scans for existing Temperature_iterNNNN.fits.gz files in data_th/
  ! and returns the highest iteration number found, or 0 if none exist.

  implicit none

  integer :: latest
  integer :: iter
  logical :: lexist, lexist_dens
  character(len=512) :: filename, filename_dens
  character(len=4) :: iter_str

  latest = 0
  do iter = 1, 9999
     write(iter_str, '(i4.4)') iter
     filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_th/Temperature_iter"//trim(iter_str)//".fits.gz"
     filename_dens = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/gas_density_iter"//trim(iter_str)//".fits.gz"
     inquire(file=trim(filename), exist=lexist)
     inquire(file=trim(filename_dens), exist=lexist_dens)
     ! Both temperature and density files must exist for an iteration to be valid
     if (lexist .and. lexist_dens) then
        latest = iter
     else
        exit
     endif
  enddo

end function find_latest_hydro_iteration

!**********************************************************************

subroutine read_gas_density_hydro_iter(iter)
  ! Reads gas density from data_disk/gas_density_iterNNNN.fits.gz
  ! (written by ecriture_gas_density_hydro_iter in output.f90).
  ! Converts from g/cm^3 back to the internal unit (nH2/m^3) and
  ! recomputes gas_mass and gas_density_midplane.

  implicit none

  integer, intent(in) :: iter

  integer :: status, readwrite, unit, blocksize, nfound, group, firstpix, nbuffer, npixels
  real :: nullval
  integer, dimension(3) :: naxes
  logical :: anynull
  character(len=512) :: filename
  character(len=4) :: iter_str

  real, dimension(:), allocatable :: dens
  integer :: i, k, icell

  write(iter_str, '(i4.4)') iter
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_disk/gas_density_iter"//trim(iter_str)//".fits.gz"
  write(*,*) "Reading gas density from: "//trim(filename)

  status = 0
  call ftgiou(unit, status)

  readwrite = 0
  call ftopen(unit, trim(filename), readwrite, blocksize, status)
  if (status /= 0) call error("Cannot open gas density file: "//trim(filename))

  group = 1
  firstpix = 1
  nullval = -999

  call ftgknj(unit, 'NAXIS', 1, 10, naxes, nfound, status)

  if (lVoronoi) then
     npixels = naxes(1)
  else
     if (l3D) then
        npixels = naxes(1)*naxes(2)*naxes(3)
     else
        npixels = naxes(1)*naxes(2)
     endif
  endif

  if (npixels /= n_cells) then
     call error("gas_density_iter file dimensions do not match the current grid")
  endif

  allocate(dens(npixels))
  nbuffer = npixels
  call ftgpve(unit, group, firstpix, nbuffer, nullval, dens, anynull, status)

  call ftclos(unit, status)
  call ftfiou(unit, status)

  ! Convert g/cm^3 --> nH2/m^3 (inverse of the write conversion)
  gas_density(1:n_cells) = real(dens(1:npixels), kind=dp) * m3_to_cm3 / mu_mH
  deallocate(dens)

  ! Recompute derived quantities
  do icell = 1, n_cells
     gas_mass(icell) = gas_density(icell) * volume(icell) * mu_mH * AU3_to_m3
  enddo

  if (.not.lVoronoi) then
     do k = 1, n_az
        do i = 1, n_rad
           gas_density_midplane(i,k) = gas_density(cell_map(i,1,k))
        enddo
     enddo
  endif

  write(*,*) "Gas density restored from iteration ", iter

end subroutine read_gas_density_hydro_iter

!**********************************************************************

subroutine read_Tdust_hydro_iter(iter)
  ! Reads LTE dust temperature from data_th/Temperature_iterNNNN.fits.gz
  ! into the global Tdust array. Used during hydrostatic restart to
  ! populate Tdust_hydro_prev for the convergence check.

  implicit none

  integer, intent(in) :: iter

  integer :: status, readwrite, unit, blocksize, nfound, group, firstpix, nbuffer, npixels
  real :: nullval
  integer, dimension(3) :: naxes
  logical :: anynull
  character(len=512) :: filename
  character(len=4) :: iter_str

  write(iter_str, '(i4.4)') iter
  filename = trim(root_dir)//"/"//trim(seed_dir)//"/data_th/Temperature_iter"//trim(iter_str)//".fits.gz"
  write(*,*) "Reading temperature from: "//trim(filename)

  status = 0
  call ftgiou(unit, status)

  readwrite = 0
  call ftopen(unit, trim(filename), readwrite, blocksize, status)
  if (status /= 0) call error("Cannot open temperature file: "//trim(filename))

  group = 1
  firstpix = 1
  nullval = -999

  call ftgknj(unit, 'NAXIS', 1, 10, naxes, nfound, status)

  if (lVoronoi) then
     npixels = naxes(1)
  else
     if (l3D) then
        npixels = naxes(1)*naxes(2)*naxes(3)
     else
        npixels = naxes(1)*naxes(2)
     endif
  endif

  if (npixels /= n_cells) then
     call error("Temperature_iter file dimensions do not match the current grid")
  endif

  nbuffer = npixels
  call ftgpve(unit, group, firstpix, nbuffer, nullval, Tdust, anynull, status)

  call ftclos(unit, status)
  call ftfiou(unit, status)

  write(*,*) "Temperature restored from iteration ", iter

end subroutine read_Tdust_hydro_iter

!**********************************************************************

subroutine read_abundance(imol)

  ! C.pinte   1/10/07

  integer, intent(in) :: imol

  integer :: status, readwrite, unit, blocksize,nfound,group,firstpix,nbuffer,npixels
  real :: nullval
  integer, dimension(4) :: naxes
  logical :: anynull
  character(len=512) abundance_file

  abundance_file = mol(imol)%abundance_file

  status=0
  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou(unit,status)

  write(*,*) "Reading abundance file : "//trim(abundance_file)

  readwrite=0
  call ftopen(unit,abundance_file,readwrite,blocksize,status)
  if (status /= 0)call error("abundance file needed")

  group=1
  firstpix=1
  nullval=-999

  !  determine the size of temperature file
  call ftgknj(unit,'NAXIS',1,10,naxes,nfound,status)

  if (lVoronoi) then
     if (nfound /= 1) then
        write(*,*) "# fits file,   required"
        write(*,*) nfound, 1
        call error('failed to read the NAXISn keywords of '//trim(abundance_file)//' file.')
     endif
     if ((naxes(1) /= n_cells)) then
        write(*,*) "# fits file,   required"
        write(*,*) naxes(1), n_cells
        call error(trim(abundance_file)//" does not have the right dimensions.")
     endif
     npixels=naxes(1)
  else
     if (l3D) then
        if (nfound /= 3) then
           write(*,*) "# fits file,   required"
           write(*,*) nfound, 3
           call error('failed to read the NAXISn keywords of '//trim(abundance_file)//' file.')
        endif
        if ((naxes(1) /= n_rad).or.(naxes(2) /= 2*nz).or.(naxes(3) /= n_az)) then
           write(*,*) "# fits file,   required"
           write(*,*) naxes(1), n_rad
           write(*,*) naxes(2), 2*nz
           write(*,*) naxes(3), n_az
           call error(trim(abundance_file)//" does not have the right dimensions.")
        endif
        npixels=naxes(1)*naxes(2)*naxes(3)
     else
        if (nfound /= 2) then
           write(*,*) "# fits file,   required"
           write(*,*) nfound, 2
           call error('failed to read the NAXISn keywords of '//trim(abundance_file)//' file.')
        endif
        if ((naxes(1) /= n_rad).or.(naxes(2) /= nz)) then
           call error(trim(abundance_file)//" does not have the right dimensions.")
        endif
        npixels=naxes(1)*naxes(2)
     endif
  endif
  nbuffer=npixels

  ! read_image
  call ftgpve(unit,group,firstpix,nbuffer,nullval,tab_abundance,anynull,status)

  call ftclos(unit, status)
  call ftfiou(unit, status)

  return

end subroutine read_abundance

!**********************************************************************

subroutine lect_lambda()
  ! Fills the lambda_filename variable
  ! and the lambda array for sed2

  integer :: alloc_status, lambda, status, n_comment, i, ios
  real :: fbuffer

  real :: wl_factor = 1.0005

  character(len=512) :: dir

  lambda_filename = trim(tab_wavelength)

  dir = in_dir(lambda_filename, lambda_dir,  status=ios)
  if (ios /=0) then
     call error("lambda file cannot be found: "//trim(lambda_filename))
  else
     lambda_filename = trim(dir)//trim(lambda_filename) ;
     write(*,*) "Reading "//trim(lambda_filename) ;
  endif

  open(unit=1,file=lambda_filename,status="old",iostat=status)
  if (status /= 0) then
     call warning(trim(lambda_filename)//"' does not exit.", &
          msg2="Looking into working directory ...")

     lambda_filename = trim(tab_wavelength)
     open(unit=1,file=lambda_filename,status="old",iostat=status)
     if (status /= 0) then
        call error(trim(lambda_filename)//" does not exit.")
     else
        write(*,*) "Using local file: "//trim(lambda_filename)
     endif
  endif

  ! Remove lines with comments
  status = 1
  n_comment = 0
  do while (status /= 0)
     n_comment = n_comment + 1
     read(1,*,iostat=status) fbuffer
  enddo
  n_comment = n_comment - 1

  ! First count the number of lines
  status=0
  n_lambda2=1 ! One line has already been read while searching for comments
  do while(status==0)
     n_lambda2=n_lambda2+1
     read(1,*,iostat=status)
  enddo
  n_lambda2 = n_lambda2-1

  rewind(1)

  ! Skip comment lines
  do i=1, n_comment
     read(1,*)
  enddo

  ! Allocations des tab
  allocate(tab_lambda2(n_lambda2), tab_lambda2_inf(n_lambda2),tab_lambda2_sup(n_lambda2), &
       tab_delta_lambda2(n_lambda2), stat=alloc_status)
  if (alloc_status > 0) call error('Allocation error tab_lambda2')

  ! Lecture proprement dite
  do lambda=1, n_lambda2
     read(1,*) tab_lambda2(lambda)!, tab_delta_lambda2(lambda)
     tab_lambda2_inf(lambda) = tab_lambda2(lambda) / wl_factor
     tab_lambda2_sup(lambda) = tab_lambda2(lambda) * wl_factor
     tab_delta_lambda2(lambda) = tab_lambda2_sup(lambda) - tab_lambda2_inf(lambda)
  enddo
  close(unit=1)

  if (lProDiMo) then
     if (abs(tab_lambda2(1) - 0.0912) > 1e-6) then
        call warning("matching step2 wavelength bins to ProDiMo set-up")
        tab_lambda2_inf(1) = 0.0912
        tab_lambda2_sup(1) = tab_lambda2(1) * tab_lambda2(1)/tab_lambda2_inf(1)
        tab_delta_lambda2(1) = tab_lambda2_sup(1) - tab_lambda2_inf(1)
        do lambda=2, n_lambda2
           tab_lambda2_inf(lambda) = tab_lambda2_sup(lambda-1)
           tab_lambda2_sup(lambda) = tab_lambda2(lambda)  * tab_lambda2(lambda)/tab_lambda2_inf(lambda)
           tab_delta_lambda2(lambda) = tab_lambda2_sup(lambda) - tab_lambda2_inf(lambda)
        enddo

        do lambda=1, n_lambda2
           if (tab_delta_lambda2(lambda) <= 0.0) then
              write(*,*) "ERROR in ProDiMo wavelength grid."
              write(*,*) "Exiting"
              write(*,*) lambda, "wl=", tab_lambda2(lambda), "delta=", tab_delta_lambda2(lambda)
              write(*,*) "            min, max =", tab_lambda2_inf(lambda), tab_lambda2_sup(lambda)
              call exit(1)
           endif
        enddo
     endif ! test tab_lambda2 == 0.0912
  endif !  lProDiMo

  do lambda=1, n_lambda2
     tab_delta_lambda2(lambda) = 0.01 * tab_lambda2(lambda)
  enddo

  return

end subroutine lect_lambda

!***************************************************

subroutine read_limb_darkening_file(lambda)

  integer, intent(in) :: lambda

  integer :: lb_n_wl, lb_n_mu
  real, dimension(:,:), allocatable :: Imu, Q_o_Imu ! lb_n_mu, lb_n_wl
  real, dimension(:), allocatable :: lb_wavelength ! lb_n_wl
  real, dimension(:), allocatable :: tmp ! lb_n_mu

  character(len=4) :: buffer4
  character(len=20) :: buffer8
  real :: fbuffer

  real :: frac
  integer :: i, j, alloc_status


  write(*,*) "Reading limb darkening & stellar polarisation file: "//trim(limb_darkening_file)

  open(unit=1,file=limb_darkening_file)
  ! line 1 : skipping header line
  read(1,*) buffer4

  if (buffer4 == "Teff") then
     lb_n_wl = 20 ; lb_n_mu = 159
  else if (buffer4 == "Rmax") then
     lb_n_wl = 10 ; lb_n_mu = 99
  else
     call error("Unknown limb darkening file format")
  endif

  allocate(limb_darkening(lb_n_mu), pola_limb_darkening(lb_n_mu), mu_limb_darkening(lb_n_mu), stat=alloc_status)
  if (alloc_status /= 0) call error("Allocation error in limb_darkening")

  allocate(Imu(lb_n_mu, lb_n_wl), Q_o_Imu(lb_n_mu, lb_n_wl), lb_wavelength(lb_n_wl), tmp(lb_n_mu), stat=alloc_status)
  if (alloc_status /= 0) call error("Allocation error in limb_darkening (local variables)")

  if (buffer4 == "Teff") then
     ! line 2 : reading 20 wavelengths & converting to mum
     read(1,*) lb_wavelength ! the wavelengths are from long to short
     lb_wavelength = lb_wavelength * A_to_mum

     if ( (tab_lambda(lambda) > lb_wavelength(1)).or.(tab_lambda(lambda) < lb_wavelength(lb_n_wl)) ) then
        write(*,*) "ERROR : wavelength is outside limb darkening wavelength range"
        write(*,*) "valod values are between", lb_wavelength(lb_n_wl), "and", lb_wavelength(1), "mum"
        write(*,*) "Exiting"
        call exit(1)
     endif

     ! line 3 : sKipping Flux line
     read(1,*)

     ! line 4 : reading 159 mu values
     read(1,*) mu_limb_darkening

     ! line 5 : skipping the theta values
     read(1,*)

     do i=1, lb_n_wl
        read(1,*) tmp ; Imu(:,i) = tmp(:)
        read(1,*) ! skipping Q
        read(1,*) tmp ; Q_o_Imu(:,i) = tmp(:)
     enddo

     ! Interpolation
     do i= lb_n_wl-1, 1, -1 ! the wavelengths are from long to short
        if (lb_wavelength(i) > tab_lambda(lambda)) exit
     enddo
     i = max(i,1) ! longer than the longest wavelength of the file: i = 0 at the end of the loop
     ! constant outside the range of the file
     frac = (tab_lambda(lambda) - lb_wavelength(i+1)) / (lb_wavelength(i) - lb_wavelength(i+1))
     frac = min(max(frac,0.0),1.0)

     limb_darkening(:) = frac * Imu(:,i) + (1.0 - frac) * Imu(:,i+1)
     pola_limb_darkening(:) = -(frac * Q_o_Imu(:,i) + (1.0 - frac) * Q_o_Imu(:,i+1)) ! signe - in file

  else if (buffer4 == "Rmax") then
     do i=1, lb_n_wl
        read(1,*) buffer8, buffer8, fbuffer
        lb_wavelength(i) = fbuffer

        if (i==1) read(1,*) ! header line (only 1st block)
        do j=1, lb_n_mu
           read(1,*) mu_limb_darkening(j), fbuffer, Imu(j,i), Q_o_Imu(j,i)
        enddo ! j
     enddo ! i

     ! Interpolation
     do i= 2, lb_n_wl ! the wavelengths are from short to long
        if (lb_wavelength(i) > tab_lambda(lambda)) exit
     enddo
     i = min(i,lb_n_wl) ! longer than the longest wavelength of the file: i = lb_n_wl+1 at the end of the loop
     ! weight of wavelength i (was the weight of i-1); constant outside the range of the file
     frac = (tab_lambda(lambda) - lb_wavelength(i-1)) / (lb_wavelength(i) - lb_wavelength(i-1))
     frac = min(max(frac,0.0),1.0)

     limb_darkening(:) = frac * Imu(:,i) + (1.0 - frac) * Imu(:,i-1)
     pola_limb_darkening(:) = frac * Q_o_Imu(:,i) + (1.0 - frac) * Q_o_Imu(:,i-1)

  else
     write(*,*) "mcfost dhould never be here"
     write(*,*) "Exiting"
  endif

  ! Normalizing limb_darkening
  limb_darkening(:) =  limb_darkening(:) / limb_darkening(lb_n_mu)

  write(*,*) "Maximum limb darkening = ", limb_darkening(1)
  write(*,*) "Maximum pola limb darkening = ", pola_limb_darkening(1)

  deallocate(Imu, Q_o_Imu, lb_wavelength, tmp)

  return

end subroutine read_limb_darkening_file

!*************************************************************

subroutine read_phase_function(phase_function_file)

  character(len=512), intent(in) :: phase_function_file

  integer :: status, readwrite, unit, blocksize,nfound,group,firstpix,nbuffer,npixels, i
  real :: nullval
  integer, dimension(2) :: naxes
  logical :: anynull

  real, dimension(0:nang_scatt,2) :: PF

  allocate(s11_file(0:nang_scatt))

  status=0
  !  Get an unused Logical Unit Number to use to open the FITS file.
  call ftgiou(unit,status)

  write(*,*) "Reading phase function file : "//trim(phase_function_file)

  readwrite=0
  call ftopen(unit,phase_function_file,readwrite,blocksize,status)
  if (status /= 0) call error("phase function file needed")

  group=1
  firstpix=1
  nullval=-999

  !  determine the size of temperature file
  call ftgknj(unit,'NAXIS',1,2,naxes,nfound,status)
  if ((naxes(1) /= nang_scatt+1)) then
     write(*,*) "AXIS #1"
     write(*,*) "# fits file,   required"
     write(*,*) naxes(1), nang_scatt+1
     call error("phase function file does not have the right dimensions.")
  endif
  if ((naxes(2) /= 2)) then
     write(*,*) "AXIS #2"
     write(*,*) "# fits file,   required"
     write(*,*) naxes(1), nang_scatt+1
     call error("phase function file does not have the right dimensions.")
  endif
  npixels=naxes(1)*naxes(2)

  ! read_image
  nbuffer=npixels
  call ftgpve(unit,group,firstpix,nbuffer,nullval,PF,anynull,status)

  call ftclos(unit, status)
  call ftfiou(unit, status)

  ! Checking angles, will replace by interpolation later
  do i=0,nang_scatt
     if (abs(PF(i,1) - i) > 1e-5) then
        write(*,*) PF(i,1)
        write(*,*) "ERROR: phase function file"
        write(*,*) "Angle #", i, "should be equal to", i
        write(*,*) "Exiting"
        call exit(1)
     endif
  enddo
  s11_file(:) = PF(:,2)

  return

end subroutine read_phase_function


end module input
