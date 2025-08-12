module reader
  implicit none 
  private 
  public :: reader_int, reader_double, reader_logical, reader_string
  public :: reader_double_vec

contains

!...............................................................................

  subroutine reader_int(path, key, val, found, use_last, istat, errmsg)
    implicit none
    character(*), intent(in)  :: path, key
    integer, intent(out) :: val
    logical, intent(out) :: found
    logical, intent(in),  optional :: use_last
    integer, intent(out), optional :: istat
    character(*), intent(out), optional :: errmsg
    integer :: ierr
    character(:), allocatable :: s

    call find_value_string(path, key, s, found, use_last, istat, errmsg)
    if (found) then
      read(s, *, iostat=ierr) val
    else
      ierr = 0
    endif
    call set_stat(ierr, istat, errmsg, 'integer')

    return
  end subroutine reader_int

!...............................................................................

  subroutine reader_double(path, key, val, found, use_last, istat, errmsg)
    implicit none
    character(*), intent(in) :: path, key
    double precision, intent(out) :: val
    logical, intent(out) :: found
    logical, intent(in),  optional :: use_last
    integer, intent(out), optional :: istat
    character(*), intent(out), optional :: errmsg
    integer :: ierr
    character(:), allocatable :: s

    call find_value_string(path, key, s, found, use_last, istat, errmsg)
    if (found) then
      read(s, *, iostat=ierr) val
    else
      ierr = 0
    endif
    call set_stat(ierr, istat, errmsg, 'double')

    return
  end subroutine reader_double

!...............................................................................

  subroutine reader_double_vec(path, key, val, found, use_last, istat, errmsg)
    implicit none
    character(*), intent(in) :: path, key
    double precision, intent(out) :: val(:)
    logical, intent(out) :: found
    logical, intent(in),  optional :: use_last
    integer, intent(out), optional :: istat
    character(*), intent(out), optional :: errmsg
    double precision :: x
    integer :: ierr, i, n, j
    character(:), allocatable :: s, tok

    call find_value_string(path, key, s, found, use_last, istat, errmsg)
    
    n = 0 
    i = 1
    if (found) then
      do 
        do while ((i .le. len(s)) .and. (s(i:i) .eq. ' '))
          i = i + 1
        enddo 

        if (i .gt. len(s)) then 
          exit 
        endif 

        j=i 
        do while ((j.le. len(s)) .and. (s(j:j) .ne. ' '))
          j = j + 1
        enddo 
        tok = s(i:j-1) 
        read(tok,*,iostat=ierr) x 
        if (ierr .eq. 0) then 
          n = n + 1
        endif 
        i = j
      enddo

      if (size(val) .ne. n) then 
        ierr = -1
      else 
        read(s, *, iostat=ierr) val
      endif
    endif
    call set_stat(ierr, istat, errmsg, 'vector')

    return
  end subroutine reader_double_vec

!...............................................................................

  subroutine reader_logical(path, key, val, found, use_last, istat, errmsg)
    implicit none
    character(*), intent(in)  :: path, key
    logical, intent(out) :: val
    logical, intent(out) :: found
    logical, intent(in),  optional :: use_last
    integer, intent(out), optional :: istat
    character(*), intent(out), optional :: errmsg
    integer :: ierr
    character(:), allocatable :: s, t

    call find_value_string(path, key, s, found, use_last, istat, errmsg)
    if (found) then
      t = to_lower(trim(s))
      select case (t)
        case('true','t','yes','y','1','on') 
          val = .true. 
          ierr = 0
        case('false','f','no','n','0','off')
          val = .false.
          ierr = 0
        case default                        
          ierr = 1
      end select
    else
      ierr = 0
    endif
    call set_stat(ierr, istat, errmsg, 'logical (true/false/yes/no/1/0/on/off)')

    return
  end subroutine reader_logical

!...............................................................................  

  subroutine reader_string(path, key, val, found, use_last, istat, errmsg)
    implicit none
    character(*), intent(in)  :: path, key
    character(:), allocatable :: val
    logical, intent(out) :: found
    logical, intent(in),  optional :: use_last
    integer, intent(out), optional :: istat
    character(*), intent(out), optional :: errmsg
    integer :: ierr
    character(:), allocatable :: s

    call find_value_string(path, key, s, found, use_last, istat, errmsg)
    if (found) then
      ierr = 0
    else
      ierr = 0
      if (.not. allocated(val)) then 
        val = ''
      endif
    endif
    call set_stat(ierr, istat, errmsg, 'string')

    return
  end subroutine reader_string

!...............................................................................

  subroutine find_value_string(path, key, valstr, found, use_last, istat, errmsg)
    character(*), intent(in)  :: path, key
    character(:), allocatable :: valstr
    logical, intent(out) :: found
    logical, intent(in),  optional :: use_last
    integer, intent(out), optional :: istat
    character(*), intent(out), optional :: errmsg
    integer :: u, ios
    logical :: want_last
    character(len=:), allocatable :: key_lc
    character(len=1024) :: raw
    character(len=:), allocatable :: line, lhs, rhs

    want_last = (present(use_last)) .and. (use_last)
    key_lc = to_lower(trim(key))
    
    found = .false. 
    if (allocated(valstr)) then 
      deallocate(valstr)
    endif 

    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios .ne. 0) then
      call set_stat(ios, istat, errmsg, 'open file')
      return
    end if

    do
      read(u,'(A)', iostat=ios) raw
      if (ios .ne. 0) then
        exit
      endif

      line = strip_comments(raw)
      if (len_trim(line) .eq. 0) then
        cycle
      endif

      call split_key_value(line, lhs, rhs)

      if (len(lhs) .eq. 0) then
        cycle
      endif

      if (to_lower(lhs) .eq. key_lc) then
        if (allocated(valstr)) then
          deallocate(valstr)
        endif
        valstr = trim(rhs)
        found = .true.
        if (.not. want_last) then 
          exit
        endif
      endif
    end do

    close(u)
    call set_stat(0, istat, errmsg)  ! success (or not found -> found=.false.)

    return
  end subroutine find_value_string

!...............................................................................

  pure function to_lower(s) result(t)
    implicit none
    character(*), intent(in) :: s
    character(len(s)) :: t
    integer :: i, c

    do i=1,len(s)
      c = iachar(s(i:i))
      if ((c .ge. iachar('A')) .and. (c .le. iachar('Z'))) then
        t(i:i) = achar(c + 32)
      else
        t(i:i) = s(i:i)
      endif
    enddo

    return
  end function

!...............................................................................
! function to remove comments.

  pure function strip_comments(s) result(t)
    character(*), intent(in) :: s
    character(len=:), allocatable :: t
    integer :: i1, i2, i3, cut

    i1 = index(s, '!')  
    if (i1 .eq. 0) then 
      i1 = huge(1)
    endif
    i2 = index(s, '#')  
    if (i2 .eq. 0) then 
      i2 = huge(1)
    endif 
    i3 = index(s, ';')  
    if (i3 .eq. 0) then 
      i3 = huge(1)
    endif
    
    cut = min(i1, min(i2, i3))
    if (cut .eq. huge(1)) then
      t = trim(s)
    elseif (cut .le. 1) then
      t = ''
    else
      t = trim(s(:cut-1))
    endif

    return
  end function strip_comments

!...............................................................................

  subroutine split_key_value(line, key, val)
    implicit none
    character(*), intent(in) :: line
    character(:), allocatable :: key, val
    integer :: n, i, j
    character(len=:), allocatable :: s

    s = adjustl(line) 
    n = len_trim(s)
    if (n .eq. 0) then 
      key = '' 
      val = '' 
      return 
    endif

! key: first token up to whitespace or '=' or ':'

    i = 1
    do while ((i .le. n) .and. (s(i:i) .ne. ' ') .and. (s(i:i) .ne. '=' ) &
             .and. (s(i:i) .ne. char(9)))
      i = i + 1
    enddo
    key = s(1:i-1)

! skip spaces

    j = i
    do while ((j .le. n) .and. ((s(j:j) .eq. ' ') .or. (s(j:j) .eq. char(9))))
      j = j + 1
    end do

! optional separator
    
    if ((j .le. n) .and. (s(j:j) .eq. '=')) then 
      j = j + 1
    endif

! skip spaces

    do while ((j .le. n) .and. ((s(j:j) .eq. ' ') .or. (s(j:j) .eq. char(9))))
      j = j + 1
    enddo

    if (j .le. n) then
      val = trim(s(j:))
    else
      val = ''  
    endif

    return
  end subroutine split_key_value

!...............................................................................

  subroutine set_stat(io, istat, errmsg, ctx)
    integer, intent(in) :: io
    integer, intent(out), optional :: istat
    character(*), intent(out), optional :: errmsg
    character(*), intent(in), optional :: ctx
    
    if (present(istat)) then 
      istat = io
    endif
    
    if (present(errmsg)) then
      if (io .eq. 0) then
        errmsg = ''
      else
        if (present(ctx)) then
          write(errmsg, '(a,1x,i0)') trim(ctx)//' open error, iostat =', io
        else
          write(errmsg, '(a,i0)') 'iostat = ', io
        end if
      end if
    end if

    return
  end subroutine set_stat 

!...............................................................................

end module reader