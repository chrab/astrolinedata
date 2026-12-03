!> astrolinedata_reader_fits
!>
!> Reads the astrolinedata FITS file of one isotopologue (<name>.fits) into the
!> derived types of the module astrolinedata_reader:
!>   PRIMARY   keywords -> species header fields (undefined value -> -1)
!>   LINES     binary table -> line list, all columns (NaN in a broadening column
!>             -> has_* = .false.; blank ierr/iref code -> -1)
!>   QN_GLOBAL, QN_LOCAL  lookup tables: the quanta codes of LINES are decoded
!>             into the same 15-character strings as in the .par file
!>   PARTFUNC  binary table -> partition function
!>
!> Reduced files (<name>.red.fits, keyword ALDLAYOU = 'reduced') hold only the line
!> data ProDiMo uses; read them with ald_read_fits_red into an ald_red_species
!> (ald_read_fits refuses them). ald_read_fits_red also reads full files (only the
!> reduced columns):
!>   type(ald_red_species) :: red
!>   call ald_read_fits_red("path/to/12C-16O__HITRAN2024.red.fits", red, ierr, msg)
!>   ! red%lines%nu(i), red%lines%A(i), ald_red_global_upper(red%lines, i), red%pf
!>
!> Needs CFITSIO (link with -lcfitsio) and astrolinedata_reader.f90.
!>
!> Usage:
!>   use astrolinedata_reader
!>   use astrolinedata_reader_fits
!>   type(ald_species) :: sp
!>   integer :: ierr
!>   character(len=256) :: msg
!>   call ald_read_fits("path/to/28Si-16O__EBJT.fits", sp, ierr, msg)
!>   if (ierr /= 0) then
!>     print *, trim(msg)   ! F2008: a STOP code must be a constant
!>     error stop 1
!>   end if
!>
!> Fortran 2008. Distributed with astrolinedata (MIT license).
module astrolinedata_reader_fits
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use astrolinedata_reader, only: ald_dp, ald_species, ald_linelist, ald_partfunc, &
                                  ald_quanta_len, ald_ncodes, ald_allocate_lines, &
                                  ald_red_species, ald_red_linelist
  implicit none
  private

  integer, parameter :: binary_tbl = 2       !< CFITSIO HDU type of a binary table
  integer, parameter :: value_undefined = 204 !< CFITSIO status: keyword has no value
  integer, parameter :: key_missing = 202     !< CFITSIO status: keyword does not exist
  integer, parameter :: bad_code = 1001       !< own status: quanta code outside its lookup table

  public :: ald_read_fits, ald_read_fits_red

contains

  subroutine set_msg(errmsg, text)
    character(len=*), intent(out), optional :: errmsg
    character(len=*), intent(in) :: text
    if (present(errmsg)) errmsg = text
  end subroutine set_msg

  !> Real keyword; an undefined value gives -1. With missing_ok, a keyword that does
  !> not exist (files written by older versions) also gives -1 instead of an error.
  subroutine key_real(unit, key, val, status, missing_ok)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: key
    real(ald_dp), intent(out) :: val
    integer, intent(inout) :: status
    logical, intent(in), optional :: missing_ok
    character(len=80) :: comment
    val = -1.0_ald_dp
    if (status /= 0) return
    call ftgkyd(unit, key, val, comment, status)
    if (status == value_undefined) then
      status = 0
      val = -1.0_ald_dp
    else if (status == key_missing .and. present(missing_ok)) then
      if (missing_ok) then
        status = 0
        val = -1.0_ald_dp
        call ftcmsg()
      end if
    end if
  end subroutine key_real

  !> Integer keyword; an undefined value gives -1.
  subroutine key_int(unit, key, val, status)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: key
    integer, intent(out) :: val
    integer, intent(inout) :: status
    character(len=80) :: comment
    val = -1
    if (status /= 0) return
    call ftgkyj(unit, key, val, comment, status)
    if (status == value_undefined) then
      status = 0
      val = -1
    end if
  end subroutine key_int

  !> String keyword; an undefined value gives ''. With missing_ok, a keyword that does
  !> not exist (files written by older versions) also gives '' instead of an error.
  subroutine key_str(unit, key, val, status, missing_ok)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: key
    character(len=*), intent(out) :: val
    integer, intent(inout) :: status
    logical, intent(in), optional :: missing_ok
    character(len=80) :: comment
    val = ''
    if (status /= 0) return
    call ftgkys(unit, key, val, comment, status)
    if (status == value_undefined) then
      status = 0
      val = ''
    else if (status == key_missing .and. present(missing_ok)) then
      if (missing_ok) then
        status = 0
        val = ''
        call ftcmsg()
      end if
    end if
  end subroutine key_str

  !> Logical keyword; an undefined value gives .false.
  subroutine key_log(unit, key, val, status)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: key
    logical, intent(out) :: val
    integer, intent(inout) :: status
    character(len=80) :: comment
    val = .false.
    if (status /= 0) return
    call ftgkyl(unit, key, val, comment, status)
    if (status == value_undefined) then
      status = 0
      val = .false.
    end if
  end subroutine key_log

  !> Read a numeric column of the current table as real64 (NaN is kept).
  subroutine read_column(unit, name, n, values, status)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    real(ald_dp), intent(out) :: values(n)
    integer, intent(inout) :: status
    integer :: colnum
    logical :: anynull
    values = 0.0_ald_dp
    if (status /= 0 .or. n == 0) return
    call ftgcno(unit, .false., name, colnum, status)
    call ftgcvd(unit, colnum, 1, 1, n, 0.0_ald_dp, values, anynull, status)
  end subroutine read_column

  !> Read nelem elements of an integer column (vector columns span the rows);
  !> null values (TNULL) are returned as nullval.
  subroutine read_int_column(unit, name, nelem, nullval, values, status)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    integer, intent(in) :: nelem, nullval
    integer, intent(out) :: values(nelem)
    integer, intent(inout) :: status
    integer :: colnum
    logical :: anynull
    values = nullval
    if (status /= 0 .or. nelem == 0) return
    call ftgcno(unit, .false., name, colnum, status)
    call ftgcvj(unit, colnum, 1, 1, nelem, nullval, values, anynull, status)
  end subroutine read_int_column

  !> Read a string column of the current table.
  subroutine read_str_column(unit, name, n, values, status)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    character(len=*), intent(out) :: values(n)
    integer, intent(inout) :: status
    integer :: colnum
    logical :: anynull
    values = ''
    if (status /= 0 .or. n == 0) return
    call ftgcno(unit, .false., name, colnum, status)
    call ftgcvs(unit, colnum, 1, 1, n, ' ', values, anynull, status)
  end subroutine read_str_column

  !> Read the quanta lookup table of HDU extname (row i = code i).
  subroutine read_lookup(unit, extname, table, status)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: extname
    character(len=ald_quanta_len), allocatable, intent(out) :: table(:)
    integer, intent(inout) :: status
    integer :: n
    n = 0
    if (status == 0) then
      call ftmnhd(unit, binary_tbl, extname, 0, status)
      call ftgnrw(unit, n, status)
    end if
    allocate(table(n))
    call read_str_column(unit, 'quanta', n, table, status)
  end subroutine read_lookup

  !> Quanta codes -> strings via the lookup table.
  subroutine decode_quanta(codes, table, quanta, status)
    integer, intent(in) :: codes(:)
    character(len=ald_quanta_len), intent(in) :: table(:)
    character(len=ald_quanta_len), intent(out) :: quanta(:)
    integer, intent(inout) :: status
    quanta = ''
    if (status /= 0) return
    if (any(codes < 1 .or. codes > size(table))) then
      status = bad_code
      return
    end if
    quanta = table(codes)
  end subroutine decode_quanta

  !> NaN (blank .par field) -> value 0 and has = .false.
  subroutine split_missing(values, has)
    real(ald_dp), intent(inout) :: values(:)
    logical, intent(out) :: has(:)
    has = .not. ieee_is_nan(values)
    where (.not. has) values = 0.0_ald_dp
  end subroutine split_missing

  subroutine read_lines(unit, lines, mol_id, iso_id, status)
    integer, intent(in) :: unit
    type(ald_linelist), intent(out) :: lines
    integer, intent(in) :: mol_id, iso_id
    integer, intent(inout) :: status
    integer :: n
    integer, allocatable :: gu(:), gl(:), lu(:), ll(:)
    character(len=ald_quanta_len), allocatable :: qn_global(:), qn_local(:)

    n = 0
    call ftmnhd(unit, binary_tbl, 'LINES', 0, status)
    call ftgnrw(unit, n, status)
    if (status /= 0) return
    call ald_allocate_lines(lines, n)
    allocate(gu(n), gl(n), lu(n), ll(n))
    lines%mol_id = mol_id
    lines%iso_id = iso_id
    call read_column(unit, 'nu', n, lines%nu, status)
    call read_column(unit, 'sw', n, lines%S, status)
    call read_column(unit, 'a', n, lines%A, status)
    call read_column(unit, 'gamma_air', n, lines%gamma_air, status)
    call read_column(unit, 'gamma_self', n, lines%gamma_self, status)
    call read_column(unit, 'elower', n, lines%elower, status)
    call read_column(unit, 'n_air', n, lines%n_air, status)
    call read_column(unit, 'delta_air', n, lines%delta_air, status)
    call read_column(unit, 'gp', n, lines%gup, status)
    call read_column(unit, 'gpp', n, lines%glow, status)
    call read_int_column(unit, 'global_upper_quanta', n, 0, gu, status)
    call read_int_column(unit, 'global_lower_quanta', n, 0, gl, status)
    call read_int_column(unit, 'local_upper_quanta', n, 0, lu, status)
    call read_int_column(unit, 'local_lower_quanta', n, 0, ll, status)
    call read_int_column(unit, 'ierr', ald_ncodes * n, -1, lines%ierr, status)
    call read_int_column(unit, 'iref', ald_ncodes * n, -1, lines%iref, status)
    call read_str_column(unit, 'line_mixing_flag', n, lines%line_mixing_flag, status)
    call split_missing(lines%gamma_air, lines%has_gamma_air)
    call split_missing(lines%gamma_self, lines%has_gamma_self)
    call split_missing(lines%n_air, lines%has_n_air)
    call split_missing(lines%delta_air, lines%has_delta_air)

    call read_lookup(unit, 'QN_GLOBAL', qn_global, status)
    call read_lookup(unit, 'QN_LOCAL', qn_local, status)
    call decode_quanta(gu, qn_global, lines%global_upper_quanta, status)
    call decode_quanta(gl, qn_global, lines%global_lower_quanta, status)
    call decode_quanta(lu, qn_local, lines%local_upper_quanta, status)
    call decode_quanta(ll, qn_local, lines%local_lower_quanta, status)
  end subroutine read_lines

  subroutine read_partfunc(unit, pf, status)
    integer, intent(in) :: unit
    type(ald_partfunc), intent(out) :: pf
    integer, intent(inout) :: status
    integer :: n

    n = 0
    call ftmnhd(unit, binary_tbl, 'PARTFUNC', 0, status)
    call ftgnrw(unit, n, status)
    if (status /= 0) return
    pf%n = n
    allocate(pf%T(n), pf%Q(n))
    call read_column(unit, 'T', n, pf%T, status)
    call read_column(unit, 'Q', n, pf%Q, status)
  end subroutine read_partfunc

  !> Open a FITS file read-only; on failure ierr = 1, the message is set and the unit is
  !> freed.
  subroutine open_fits(filename, unit, ierr, errmsg)
    character(len=*), intent(in) :: filename
    integer, intent(out) :: unit, ierr
    character(len=*), intent(out), optional :: errmsg
    integer :: status, close_status, blocksize
    character(len=30) :: text
    ierr = 0
    status = 0
    call ftgiou(unit, status)
    call ftopen(unit, filename, 0, blocksize, status)
    if (status /= 0) then
      call ftgerr(status, text)
      ierr = 1
      call set_msg(errmsg, 'cannot open '//trim(filename)//': '//trim(text))
      close_status = 0
      call ftfiou(unit, close_status)
    end if
  end subroutine open_fits

  !> CFITSIO status -> ierr (2 = CFITSIO error, 3 = bad quanta code) and message; close the file.
  subroutine finish(unit, filename, status, ierr, errmsg)
    integer, intent(in) :: unit, status
    character(len=*), intent(in) :: filename
    integer, intent(inout) :: ierr
    character(len=*), intent(out), optional :: errmsg
    integer :: close_status
    character(len=30) :: text
    if (status == bad_code) then
      ierr = 3
      call set_msg(errmsg, trim(filename)//': quanta code outside its QN_GLOBAL/QN_LOCAL table')
    else if (status /= 0) then
      call ftgerr(status, text)
      ierr = 2
      call set_msg(errmsg, trim(filename)//': '//trim(text))
    end if
    close_status = 0
    call ftclos(unit, close_status)
    call ftfiou(unit, close_status)
  end subroutine finish

  !> Read an astrolinedata FITS file (header keywords, LINES and PARTFUNC).
  !> ierr: 0 = ok, 1 = cannot open, 2 = CFITSIO error, 3 = bad quanta code,
  !> 4 = reduced file (use ald_read_fits_red).
  subroutine ald_read_fits(filename, sp, ierr, errmsg)
    character(len=*), intent(in) :: filename
    type(ald_species), intent(out) :: sp
    integer, intent(out) :: ierr
    character(len=*), intent(out), optional :: errmsg
    integer :: unit, status, close_status, mol_id, iso_id
    character(len=16) :: layout

    call set_msg(errmsg, '')
    call open_fits(filename, unit, ierr, errmsg)
    if (ierr /= 0) return
    status = 0
    call key_str(unit, 'ALDLAYOU', layout, status, missing_ok=.true.)
    if (status == 0 .and. trim(layout) == 'reduced') then
      ierr = 4
      call set_msg(errmsg, trim(filename)//': reduced FITS file (not all .par fields); read it with ald_read_fits_red')
      close_status = 0
      call ftclos(unit, close_status)
      call ftfiou(unit, close_status)
      return
    end if

    call key_str(unit, 'DATABASE', sp%database, status)
    call key_str(unit, 'DATASET', sp%dataset, status)
    call key_str(unit, 'MOLECULE', sp%molecule, status)
    call key_str(unit, 'ISOTOPOL', sp%isotopologue, status)
    call key_real(unit, 'MASS', sp%mass, status)
    call key_real(unit, 'ABUNDANC', sp%abundance, status)
    call key_real(unit, 'G_I', sp%g_i, status)
    call key_log(unit, 'ABUNSCAL', sp%abundance_scaled, status)
    call key_real(unit, 'WLMIN', sp%wl_min, status, missing_ok=.true.)
    call key_real(unit, 'WLMAX', sp%wl_max, status, missing_ok=.true.)
    call key_int(unit, 'MOLEC_ID', mol_id, status)
    call key_int(unit, 'ISO_ID', iso_id, status)
    call read_lines(unit, sp%lines, mol_id, iso_id, status)
    call read_partfunc(unit, sp%pf, status)
    call finish(unit, filename, status, ierr, errmsg)
  end subroutine ald_read_fits

  !> LINES columns of the reduced layout (also present in full files)
  subroutine read_red_lines(unit, lines, status)
    integer, intent(in) :: unit
    type(ald_red_linelist), intent(out) :: lines
    integer, intent(inout) :: status
    integer :: n

    n = 0
    call ftmnhd(unit, binary_tbl, 'LINES', 0, status)
    call ftgnrw(unit, n, status)
    if (status /= 0) return
    lines%n = n
    allocate(lines%nu(n), lines%A(n), lines%elower(n), lines%gup(n), lines%glow(n))
    allocate(lines%global_upper(n), lines%global_lower(n), lines%local_upper(n), lines%local_lower(n))
    call read_column(unit, 'nu', n, lines%nu, status)
    call read_column(unit, 'a', n, lines%A, status)
    call read_column(unit, 'elower', n, lines%elower, status)
    call read_column(unit, 'gp', n, lines%gup, status)
    call read_column(unit, 'gpp', n, lines%glow, status)
    call read_int_column(unit, 'global_upper_quanta', n, 0, lines%global_upper, status)
    call read_int_column(unit, 'global_lower_quanta', n, 0, lines%global_lower, status)
    call read_int_column(unit, 'local_upper_quanta', n, 0, lines%local_upper, status)
    call read_int_column(unit, 'local_lower_quanta', n, 0, lines%local_lower, status)
    call read_lookup(unit, 'QN_GLOBAL', lines%qn_global, status)
    call read_lookup(unit, 'QN_LOCAL', lines%qn_local, status)
    if (status /= 0) return
    if (any(lines%global_upper < 1 .or. lines%global_upper > size(lines%qn_global)) .or. &
        any(lines%global_lower < 1 .or. lines%global_lower > size(lines%qn_global)) .or. &
        any(lines%local_upper < 1 .or. lines%local_upper > size(lines%qn_local)) .or. &
        any(lines%local_lower < 1 .or. lines%local_lower > size(lines%qn_local))) status = bad_code
  end subroutine read_red_lines

  !> Read the reduced line data of an astrolinedata FITS file (<name>.red.fits, or the
  !> reduced columns of a full <name>.fits) into an ald_red_species.
  !> ierr: 0 = ok, 1 = cannot open, 2 = CFITSIO error, 3 = bad quanta code.
  subroutine ald_read_fits_red(filename, sp, ierr, errmsg)
    character(len=*), intent(in) :: filename
    type(ald_red_species), intent(out) :: sp
    integer, intent(out) :: ierr
    character(len=*), intent(out), optional :: errmsg
    integer :: unit, status

    call set_msg(errmsg, '')
    call open_fits(filename, unit, ierr, errmsg)
    if (ierr /= 0) return
    status = 0
    call key_str(unit, 'DATABASE', sp%database, status)
    call key_str(unit, 'DATASET', sp%dataset, status)
    call key_str(unit, 'MOLECULE', sp%molecule, status)
    call key_str(unit, 'ISOTOPOL', sp%isotopologue, status)
    call key_int(unit, 'MOLEC_ID', sp%mol_id, status)
    call key_int(unit, 'ISO_ID', sp%iso_id, status)
    call key_real(unit, 'MASS', sp%mass, status)
    call key_real(unit, 'ABUNDANC', sp%abundance, status)
    call key_real(unit, 'G_I', sp%g_i, status)
    call key_log(unit, 'ABUNSCAL', sp%abundance_scaled, status)
    call key_real(unit, 'WLMIN', sp%wl_min, status, missing_ok=.true.)
    call key_real(unit, 'WLMAX', sp%wl_max, status, missing_ok=.true.)
    call read_red_lines(unit, sp%lines, status)
    call read_partfunc(unit, sp%pf, status)
    call finish(unit, filename, status, ierr, errmsg)
  end subroutine ald_read_fits_red

end module astrolinedata_reader_fits
