!> astrolinedata_reader
!>
!> Reads the common format written by the astrolinedata Python package:
!>   <name>.par  HITRAN 160-character line list
!>   <name>.pf   partition function: first line = number of data lines, then T [K], Q(T)
!>   <name>.kv   metadata as "key = value" lines (-1 = unknown)
!>
!> Every field of the .par line is read; the user decides what to use.
!> Blank broadening fields are detected (has_* flags) instead of being read as
!> 0.0, which Fortran would do with a fixed-format read. Blank ierr/iref codes
!> are -1. The quanta strings are kept as the raw 15-character fields.
!>
!> Usage:
!>   use astrolinedata_reader
!>   type(ald_species) :: sp
!>   integer :: ierr
!>   character(len=256) :: msg
!>   call ald_read_species("path/to/28Si-16O__EBJT", sp, ierr, msg)
!>   if (ierr /= 0) stop trim(msg)
!>   q = ald_pf_interp(sp%pf, 1500.0_ald_dp)
!>
!> Fortran 2008. Distributed with astrolinedata (MIT license).
module astrolinedata_reader
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private

  integer, parameter, public :: ald_dp = real64
  integer, parameter, public :: ald_par_len = 160
  integer, parameter, public :: ald_quanta_len = 15  !< width of a HITRAN quanta field
  integer, parameter, public :: ald_ncodes = 6       !< ierr/iref: nu, S, gamma_air, gamma_self, n_air, delta_air
  integer, parameter :: str_len = 64
  integer, parameter :: buf_len = 512

  !> Line list (one entry per transition)
  type, public :: ald_linelist
    integer :: n = 0
    integer, allocatable :: mol_id(:)            !< HITRAN molecule id (99 = dummy for ExoMol)
    integer, allocatable :: iso_id(:)            !< isotopologue id (code 0 -> 10, A -> 11, ...)
    real(ald_dp), allocatable :: nu(:)           !< wavenumber [cm-1]
    real(ald_dp), allocatable :: S(:)            !< intensity at 296 K [cm-1/(molecule cm-2)]
    real(ald_dp), allocatable :: A(:)            !< Einstein A coefficient [s-1]
    real(ald_dp), allocatable :: gamma_air(:)    !< air-broadened HWHM [cm-1/atm]
    real(ald_dp), allocatable :: gamma_self(:)   !< self-broadened HWHM [cm-1/atm]
    real(ald_dp), allocatable :: elower(:)       !< lower-state energy [cm-1]
    real(ald_dp), allocatable :: n_air(:)        !< temperature exponent of gamma_air
    real(ald_dp), allocatable :: delta_air(:)    !< air pressure shift [cm-1/atm]
    character(len=ald_quanta_len), allocatable :: global_upper_quanta(:)  !< V' (vibronic, upper)
    character(len=ald_quanta_len), allocatable :: global_lower_quanta(:)  !< V'' (vibronic, lower)
    character(len=ald_quanta_len), allocatable :: local_upper_quanta(:)   !< Q' (rotational, upper)
    character(len=ald_quanta_len), allocatable :: local_lower_quanta(:)   !< Q'' (rotational, lower)
    integer, allocatable :: ierr(:,:)            !< (ald_ncodes, n) uncertainty codes; -1 = blank
    integer, allocatable :: iref(:,:)            !< (ald_ncodes, n) reference codes; -1 = blank
    character(len=1), allocatable :: line_mixing_flag(:)
    real(ald_dp), allocatable :: gup(:)          !< upper-state statistical weight g'
    real(ald_dp), allocatable :: glow(:)         !< lower-state statistical weight g''
    logical, allocatable :: has_gamma_air(:), has_gamma_self(:), has_n_air(:), has_delta_air(:)
  end type ald_linelist

  !> Partition function Q(T)
  type, public :: ald_partfunc
    integer :: n = 0
    real(ald_dp), allocatable :: T(:)   !< temperature [K], increasing
    real(ald_dp), allocatable :: Q(:)
  end type ald_partfunc

  !> One isotopologue: metadata, line list and partition function
  type, public :: ald_species
    character(len=str_len) :: database = ''
    character(len=str_len) :: dataset = ''
    character(len=str_len) :: molecule = ''
    character(len=str_len) :: isotopologue = ''
    real(ald_dp) :: mass = -1.0_ald_dp        !< molar mass [g/mol]; -1 = unknown
    real(ald_dp) :: abundance = -1.0_ald_dp   !< natural abundance; -1 = unknown
    real(ald_dp) :: g_i = -1.0_ald_dp         !< nuclear-spin degeneracy; -1 = unknown
    logical :: abundance_scaled = .false.     !< .true. if S includes the natural abundance (HITRAN)
    type(ald_linelist) :: lines
    type(ald_partfunc) :: pf
  end type ald_species

  public :: ald_read_par, ald_read_pf, ald_read_kv, ald_read_species, ald_pf_interp
  public :: ald_allocate_lines

contains

  subroutine set_msg(errmsg, text)
    character(len=*), intent(out), optional :: errmsg
    character(len=*), intent(in) :: text
    if (present(errmsg)) errmsg = text
  end subroutine set_msg

  !> HITRAN isotopologue code -> local id; a blank code is read as 1 (as in Python).
  integer function iso_number(c)
    character(len=1), intent(in) :: c
    select case (c)
    case (' ')
      iso_number = 1
    case ('0')
      iso_number = 10
    case ('1':'9')
      iso_number = ichar(c) - ichar('0')
    case ('A':'Z')
      iso_number = ichar(c) - ichar('A') + 11
    case default
      iso_number = -1
    end select
  end function iso_number

  !> Read an optional numeric field; blank -> value 0 and has = .false.
  subroutine read_optional(field, val, has)
    character(len=*), intent(in) :: field
    real(ald_dp), intent(out) :: val
    logical, intent(out) :: has
    integer :: ios
    val = 0.0_ald_dp
    has = .false.
    if (len_trim(field) == 0) return
    read(field, *, iostat=ios) val
    if (ios == 0) then
      has = .true.
    else
      val = 0.0_ald_dp
    end if
  end subroutine read_optional

  !> Allocate all arrays of a line list with n entries.
  subroutine ald_allocate_lines(lines, n)
    type(ald_linelist), intent(inout) :: lines
    integer, intent(in) :: n
    lines%n = n
    allocate(lines%mol_id(n), lines%iso_id(n), lines%nu(n), lines%S(n), lines%A(n), &
             lines%gamma_air(n), lines%gamma_self(n), lines%elower(n), lines%n_air(n), &
             lines%delta_air(n), lines%gup(n), lines%glow(n), lines%has_gamma_air(n), &
             lines%has_gamma_self(n), lines%has_n_air(n), lines%has_delta_air(n), &
             lines%global_upper_quanta(n), lines%global_lower_quanta(n), &
             lines%local_upper_quanta(n), lines%local_lower_quanta(n), &
             lines%ierr(ald_ncodes, n), lines%iref(ald_ncodes, n), lines%line_mixing_flag(n))
  end subroutine ald_allocate_lines

  !> Read ald_ncodes integer codes of the given width; blank -> -1.
  subroutine read_codes(field, width, codes, ios)
    character(len=*), intent(in) :: field
    integer, intent(in) :: width
    integer, intent(out) :: codes(ald_ncodes)
    integer, intent(out) :: ios
    integer :: k, a
    character(len=8) :: fmt
    write(fmt, '(A,I0,A)') '(I', width, ')'
    ios = 0
    do k = 1, ald_ncodes
      a = (k - 1) * width + 1
      if (len_trim(field(a:a+width-1)) == 0) then
        codes(k) = -1
      else
        read(field(a:a+width-1), fmt, iostat=ios) codes(k)
        if (ios /= 0) return
      end if
    end do
  end subroutine read_codes

  !> Read a HITRAN 160-character .par file.
  subroutine ald_read_par(filename, lines, ierr, errmsg)
    character(len=*), intent(in) :: filename
    type(ald_linelist), intent(out) :: lines
    integer, intent(out) :: ierr
    character(len=*), intent(out), optional :: errmsg
    character(len=buf_len) :: buf
    character(len=32) :: num
    integer :: unit, ios, n, i, lineno

    ierr = 0
    call set_msg(errmsg, '')
    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 1
      call set_msg(errmsg, 'cannot open '//trim(filename))
      return
    end if

    n = 0
    do
      read(unit, '(A)', iostat=ios) buf
      if (ios /= 0) exit
      if (len_trim(buf) > 0) n = n + 1
    end do
    rewind(unit)

    call ald_allocate_lines(lines, n)

    i = 0
    lineno = 0
    do while (i < n)
      read(unit, '(A)', iostat=ios) buf
      if (ios /= 0) exit
      lineno = lineno + 1
      if (len_trim(buf) == 0) cycle
      i = i + 1
      write(num, '(I0)') lineno
      if (len_trim(buf) /= ald_par_len) then
        ierr = 2
        call set_msg(errmsg, trim(filename)//': line '//trim(num)//' is not 160 characters long')
        exit
      end if
      read(buf(1:2), *, iostat=ios) lines%mol_id(i)
      if (ios /= 0) lines%mol_id(i) = -1
      lines%iso_id(i) = iso_number(buf(3:3))
      read(buf(4:15), *, iostat=ios) lines%nu(i)
      if (ios == 0) read(buf(16:25), *, iostat=ios) lines%S(i)
      if (ios == 0) read(buf(26:35), *, iostat=ios) lines%A(i)
      if (ios == 0) read(buf(46:55), *, iostat=ios) lines%elower(i)
      if (ios == 0) read(buf(147:153), *, iostat=ios) lines%gup(i)
      if (ios == 0) read(buf(154:160), *, iostat=ios) lines%glow(i)
      if (ios == 0) call read_codes(buf(128:133), 1, lines%ierr(:, i), ios)
      if (ios == 0) call read_codes(buf(134:145), 2, lines%iref(:, i), ios)
      if (ios /= 0) then
        ierr = 3
        call set_msg(errmsg, trim(filename)//': cannot read line '//trim(num))
        exit
      end if
      call read_optional(buf(36:40), lines%gamma_air(i), lines%has_gamma_air(i))
      call read_optional(buf(41:45), lines%gamma_self(i), lines%has_gamma_self(i))
      call read_optional(buf(56:59), lines%n_air(i), lines%has_n_air(i))
      call read_optional(buf(60:67), lines%delta_air(i), lines%has_delta_air(i))
      lines%global_upper_quanta(i) = buf(68:82)
      lines%global_lower_quanta(i) = buf(83:97)
      lines%local_upper_quanta(i) = buf(98:112)
      lines%local_lower_quanta(i) = buf(113:127)
      lines%line_mixing_flag(i) = buf(146:146)
    end do
    close(unit)
  end subroutine ald_read_par

  !> Read a .pf file (first line: number of data lines; then T, Q).
  subroutine ald_read_pf(filename, pf, ierr, errmsg)
    character(len=*), intent(in) :: filename
    type(ald_partfunc), intent(out) :: pf
    integer, intent(out) :: ierr
    character(len=*), intent(out), optional :: errmsg
    integer :: unit, ios, n, i

    ierr = 0
    call set_msg(errmsg, '')
    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 1
      call set_msg(errmsg, 'cannot open '//trim(filename))
      return
    end if
    read(unit, *, iostat=ios) n
    if (ios /= 0 .or. n <= 0) then
      ierr = 2
      call set_msg(errmsg, trim(filename)//': first line must hold the number of data lines')
      close(unit)
      return
    end if
    pf%n = n
    allocate(pf%T(n), pf%Q(n))
    do i = 1, n
      read(unit, *, iostat=ios) pf%T(i), pf%Q(i)
      if (ios /= 0) then
        ierr = 3
        call set_msg(errmsg, trim(filename)//': fewer data lines than announced')
        exit
      end if
    end do
    close(unit)
  end subroutine ald_read_pf

  !> Read the "key = value" metadata file into the species header fields.
  subroutine ald_read_kv(filename, sp, ierr, errmsg)
    character(len=*), intent(in) :: filename
    type(ald_species), intent(inout) :: sp
    integer, intent(out) :: ierr
    character(len=*), intent(out), optional :: errmsg
    character(len=buf_len) :: buf, key, val
    integer :: unit, ios, p

    ierr = 0
    call set_msg(errmsg, '')
    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      ierr = 1
      call set_msg(errmsg, 'cannot open '//trim(filename))
      return
    end if
    do
      read(unit, '(A)', iostat=ios) buf
      if (ios /= 0) exit
      buf = adjustl(buf)
      if (len_trim(buf) == 0 .or. buf(1:1) == '#') cycle
      p = index(buf, '=')
      if (p == 0) cycle
      key = adjustl(buf(:p-1))
      val = adjustl(buf(p+1:))
      select case (trim(key))
      case ('database')
        sp%database = val(1:str_len)
      case ('dataset')
        sp%dataset = val(1:str_len)
      case ('molecule')
        sp%molecule = val(1:str_len)
      case ('isotopologue')
        sp%isotopologue = val(1:str_len)
      case ('mass')
        read(val, *, iostat=ios) sp%mass
      case ('abundance')
        read(val, *, iostat=ios) sp%abundance
      case ('g_i')
        read(val, *, iostat=ios) sp%g_i
      case ('abundance_scaled')
        read(val, *, iostat=ios) sp%abundance_scaled
      end select
    end do
    close(unit)
  end subroutine ald_read_kv

  !> Read <basename>.par, <basename>.pf and (if present) <basename>.kv.
  subroutine ald_read_species(basename, sp, ierr, errmsg)
    character(len=*), intent(in) :: basename
    type(ald_species), intent(out) :: sp
    integer, intent(out) :: ierr
    character(len=*), intent(out), optional :: errmsg
    logical :: exists

    call ald_read_par(trim(basename)//'.par', sp%lines, ierr, errmsg)
    if (ierr /= 0) return
    call ald_read_pf(trim(basename)//'.pf', sp%pf, ierr, errmsg)
    if (ierr /= 0) return
    inquire(file=trim(basename)//'.kv', exist=exists)
    if (exists) call ald_read_kv(trim(basename)//'.kv', sp, ierr, errmsg)
  end subroutine ald_read_species

  !> Q(T) by linear interpolation. Outside the tabulated range the nearest end
  !> value is returned and inrange (if present) is .false.; no extrapolation.
  function ald_pf_interp(pf, T, inrange) result(Q)
    type(ald_partfunc), intent(in) :: pf
    real(ald_dp), intent(in) :: T
    logical, intent(out), optional :: inrange
    real(ald_dp) :: Q
    integer :: lo, hi, mid
    logical :: ok

    ok = .true.
    if (pf%n == 0) then
      Q = -1.0_ald_dp
      ok = .false.
    else if (T <= pf%T(1)) then
      Q = pf%Q(1)
      ok = (T == pf%T(1))
    else if (T >= pf%T(pf%n)) then
      Q = pf%Q(pf%n)
      ok = (T == pf%T(pf%n))
    else
      lo = 1
      hi = pf%n
      do while (hi - lo > 1)
        mid = (lo + hi) / 2
        if (pf%T(mid) <= T) then
          lo = mid
        else
          hi = mid
        end if
      end do
      Q = pf%Q(lo) + (pf%Q(hi) - pf%Q(lo)) * (T - pf%T(lo)) / (pf%T(hi) - pf%T(lo))
    end if
    if (present(inrange)) inrange = ok
  end function ald_pf_interp

end module astrolinedata_reader
