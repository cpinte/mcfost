program test_version
  ! Unit test: version comparison used by the automatic update (utils)
  !  - is_newer_version : a binary is only updated to a newer release, never
  !    downgraded (e.g. a development version not released yet)
  !  - unix_time : time of the last update check, same as "date +%s"
  ! Built by "make unit_tests" in src/ and run by test_suite/test_unit.py.
  ! Exits with status 1 on failure.

  use utils, only : is_newer_version, unix_time, system_call, shell_quote, tmp_filename

  implicit none

  integer :: n_fail, n_test, unit, ios, status
  integer(kind=8) :: t_shell, t_mcfost
  character(len=:), allocatable :: tmp

  n_fail = 0 ; n_test = 0

  call check("newer patch",               is_newer_version("4.1.16", "4.1.15"), .true.)
  call check("older patch (no downgrade)", is_newer_version("4.1.14", "4.1.15"), .false.)
  call check("same version",              is_newer_version("4.1.15", "4.1.15"), .false.)
  call check("numeric, not lexical",      is_newer_version("4.1.10", "4.1.9"),  .true.)
  call check("newer minor",               is_newer_version("4.2.0", "4.1.15"),  .true.)
  call check("newer major",               is_newer_version("5.0.0", "4.9.99"),  .true.)
  call check("missing patch number",      is_newer_version("4.2", "4.1.15"),    .true.)
  call check("missing patch, same",       is_newer_version("4.1", "4.1.0"),     .false.)
  ! calendar versions (year.month.patch) from 2027: newer than every 4.x release
  call check("calendar after 4.1.x",      is_newer_version("2026.12.0", "4.1.17"), .true.)
  call check("4.1.x before calendar",     is_newer_version("4.1.17", "2026.12.0"), .false.)
  call check("numeric month",             is_newer_version("2027.12.0", "2027.2.0"), .true.)
  call check("calendar patch",            is_newer_version("2027.3.1", "2027.3.0"), .true.)
  call check("next year",                 is_newer_version("2028.1.0", "2027.12.3"), .true.)

  tmp = tmp_filename("date.txt")
  t_mcfost = unix_time()
  call system_call("date +%s > "//shell_quote(tmp), status)
  t_shell = 0
  open(newunit=unit, file=tmp, status="old", iostat=ios)
  if (ios == 0) read(unit,*,iostat=ios) t_shell
  close(unit, status="delete", iostat=ios)
  call check("unix_time as date +%s", abs(t_shell - t_mcfost) <= 2, .true.)

  write(*,'(a,i0,a,i0)') "test_version: failures = ", n_fail, " / ", n_test
  if (n_fail > 0) stop 1

contains

  subroutine check(name, got, expected)
    character(len=*), intent(in) :: name
    logical, intent(in) :: got, expected

    n_test = n_test + 1
    if (got .neqv. expected) then
       n_fail = n_fail + 1
       write(*,'(a,a,a,l1,a,l1)') "FAIL ", name, ": got ", got, ", expected ", expected
    endif
  end subroutine check

end program test_version
