! functions.f90 - chara - david gallina
!...............................................................................
! module contains a large number of auxiliary functions.
! 
! mathematical routines:
!   1) outer: outer product between two 3-vectors.
!   2) inner: inner product between two n-vectors.
!   3) rms: root mean square of a n-vector.
!   4) dist_euclid: euclidean distance between two n-vectors.
!   5) dist_sphere: spherical distance between two n-vectors.
!   6) dist_polar: polar distance between two n-vectors.
!   7) convert_s2c: transformation from spherical to cartesian coordinates.
!   8) convert_c2s: transformation from cartesian to spherical coordinates.
!   9) convert_p2c: transformation from polar to cartesian coordinates.
!  10) convert_c2p: transformation from cartesian to polar coordinates.
!  11) angle: calculates angle between two vectors based on the inner product.
!  12) dsyev: calculates eigenvectors/eigenvalues of a symmetric matrix.
!  13) mean: calculates the mean of a set of values.
!  14) stdev: calculates standard deviation of a set of values.
!  15) variance: calculates variance of a set of values.
!  16) res_cart: rescale cartesian coordinates.
!  17) res_sphere: rescale spherical coordinates.
!  18) res_polar: rescale polar coordinates.
!
! basic routines:
!   1) read: routines to read values from parameter file.
!   2) trimmed: routines to remove whitespaces from strings.
!
! update: 11/08/25
! removed some unnecessary routines that were not used.
!...............................................................................

module functions
  use constants 
  implicit none 

!...............................................................................
! interface for f_read_ function.

  interface f_read_
    procedure f_read_int
    procedure f_read_dbl
    procedure f_read_chr
    procedure f_read_log
    procedure f_read_vec
  end interface f_read_

! interface for f_read_store_ function.

  interface f_read_store_
    procedure f_read_store_int
    procedure f_read_store_dbl
    procedure f_read_store_chr
    procedure f_read_store_log
    procedure f_read_store_vec
  end interface f_read_store_  

! interface for f_trimmed_ function.

  interface f_trimmed_
    procedure f_trimmed_int
    procedure f_trimmed_dbl
    procedure f_trimmed_chr
    procedure f_trimmed_log
    procedure f_trimmed_vec
  end interface f_trimmed_ 

contains 

!...............................................................................
! mathematical routines - outer product.

  pure function f_outer(x, y)
    double precision, intent(in) :: x(3), y(3)
    double precision :: f_outer(3)

    f_outer(1) = x(2)*y(3) - x(3)*y(2)
    f_outer(2) = x(3)*y(1) - x(1)*y(3)
    f_outer(3) = x(1)*y(2) - x(2)*y(1)

    return 
  end function f_outer 

! inner product.

  pure function f_inner(x, y)
    implicit none 
    double precision, intent(in) :: x(:), y(:)
    double precision :: f_inner 

    f_inner = dot_product(x, y)

    return 
  end function f_inner

! root mean square of an input vector x.

  pure function f_rms(x)
    implicit none
    double precision, intent(in) :: x(:)
    double precision :: f_rms 

    f_rms = dot_product(x, x)
    f_rms = sqrt(f_rms/dble(size(x)))

    return
  end function f_rms

! euclidean distance between two vectors.

  pure function f_dist_euclid(x, y)
    implicit none 
    double precision, intent(in) :: x(:), y(:) 
    double precision :: f_dist_euclid

    f_dist_euclid = sqrt(dot_product(x-y, x-y))

    return 
  end function f_dist_euclid

! spherical distance between two vectors that live on the spherical product 
! manifold (S2)N and are defined by the spherical angles theta and phi.

  pure function f_dist_sphere(x, y)
    implicit none 
    double precision, intent(in) :: x(:), y(:)
    double precision :: mx(3), my(3), f_dist_sphere, angle 
    integer :: i 

    f_dist_sphere = 0.d0
    do i=1,size(x),2
      mx = [ sin(x(i))*cos(x(i+1)), sin(x(i))*sin(x(i+1)), cos(x(i)) ]
      my = [ sin(y(i))*cos(y(i+1)), sin(y(i))*sin(y(i+1)), cos(y(i)) ]

      angle = dot_product(mx, my)
      angle = max(min(angle, 1.d0), -1.d0)
      angle = acos(angle)

      f_dist_sphere = f_dist_sphere + angle*angle
    enddo 
    f_dist_sphere = sqrt(f_dist_sphere)

    return 
  end function f_dist_sphere

! polar distance between two vectors that live on the polar product manifold 
! (S1)N and are defined by the polar angle phi.

  pure function f_dist_polar(x, y)
    implicit none 
    double precision, intent(in) :: x(:), y(:)
    double precision :: mx(2), my(2), f_dist_polar, angle
    integer :: i

    f_dist_polar = 0.d0
    do i=1,size(x)
      mx = [ cos(x(i)), sin(x(i)) ]
      my = [ cos(y(i)), sin(y(i)) ]

      angle = dot_product(mx, my)
      angle = max(min(angle, 1.d0), -1.d0)
      angle = acos(angle)

      f_dist_polar = f_dist_polar + angle*angle
    enddo 
    f_dist_polar = sqrt(f_dist_polar)

    return 
  end function f_dist_polar

! transforms unit vector from spherical to euclidean coordinates.

  pure function f_convert_s2c(x)
    implicit none
    double precision, intent(in) :: x(2) 
    double precision :: f_convert_s2c(3)

    f_convert_s2c(1) = sin(x(1))*cos(x(2)) 
    f_convert_s2c(2) = sin(x(1))*sin(x(2))
    f_convert_s2c(3) = cos(x(1))

    return 
  end function f_convert_s2c 

! convert unit vector from cartesian coordinates to spherical coordinates.

  pure function f_convert_c2s(x)
    implicit none
    double precision, intent(in) :: x(3) 
    double precision :: f_convert_c2s(2)
    
    f_convert_c2s(1) = acos(x(3))
    f_convert_c2s(2) = atan2(x(2), x(1))

    return 
  end function f_convert_c2s

! convert unit vector from polar coordinates to cartesian coordinates.

  pure function f_convert_p2c(x)
    implicit none
    double precision, intent(in) :: x
    double precision :: f_convert_p2c(2) 

    f_convert_p2c(1) = COS(x)
    f_convert_p2c(2) = SIN(x)

    return 
  end function f_convert_p2c 

! convert unit vector from cartesian coordinates to polar coordinates.

  pure function f_convert_c2p(x)
    implicit none 
    double precision, intent(in) :: x(3)
    double precision :: f_convert_c2p 

    f_convert_c2p = atan2(x(2), x(1))

    return 
  end function f_convert_c2p

! angle between two cartesian 3-vectors.

  pure function f_angle(x, y)
    implicit none
    double precision, intent(in) :: x(3), y(3)
    double precision :: f_angle
    
    f_angle = acos(dot_product(x/norm2(x),y/norm2(y)))

    return 
  end function f_angle

! eigenvalues and eigenvectors of a symmetric matrix hsym:

  subroutine f_dsyev(hsym, evec, eval)
    implicit none
    double precision, intent(in) :: hsym(:,:)
    double precision, intent(out) :: evec(:,:), eval(:)
    double precision, allocatable :: copy(:,:), work(:)
    integer :: lwork, info, n, i

! define work arrays.

    n = size(hsym,1)
    lwork = 33*n

! allocate memory.

    allocate(copy(n,n))
    allocate(work(lwork))
    copy = hsym
    work = 0.d0

  ! call dsyev routine.

    call dsyev('V', 'U', n, copy, n, eval, work, lwork, info)
    if (info .ne. 0) then
      print *,''
      print *,'    f_dsyev > diagonalisation failed!'
      print *,''
      return
    endif

  ! store eigenvalues and eigenvectors:  

    do i=1,n 
      evec(i,:) = copy(:,i)
    enddo

    deallocate(copy)
    deallocate(work)

    return
  end subroutine f_dsyev  

! eigenvalues and eigenvectors of a nonsymmetric matrix mat:

  subroutine f_dgeev(mat, eval, evec)
    implicit none 
    double precision, intent(in) :: mat(:,:)
    double precision, intent(out) :: eval(:), evec(:,:)
    double precision, allocatable :: copy(:,:), work(:), evec_left(:,:)
    double precision, allocatable :: eval_real(:), eval_img(:), evec_right(:,:)
    integer :: lwork, info, n

! set parameters.

    n = size(mat,1)
    lwork = 10*n 

! allocate space

    allocate(copy(n,n), source=0.d0)
    allocate(eval_real(n), source=0.d0)
    allocate(eval_img(n), source=0.d0)
    allocate(evec_left(n,n), source=0.d0)
    allocate(evec_right(n,n), source=0.d0)
    allocate(work(lwork), source=0.d0)

! use a copy of mat since dgeev changes input matrix.

    copy = mat 

! diagonalize.

    call dgeev('N', 'V', n, copy, n, eval_real, eval_img, evec_left, n, &
               evec_right, n, work, lwork, info)
    if (info .ne. 0) then 
      print *,''
      print *,'    f_dgeev > diagonalisation failed!'
      print *,''
      return 
    endif 

! return data.

    eval = eval_real 
    evec = evec_right 

! deallocate.

    deallocate(work, eval_real, eval_img, evec_left, evec_right, copy)

    return 
  end subroutine f_dgeev

! average of a set of values.

  pure function f_mean(x)
    implicit none 
    double precision, dimension(:), intent(in) :: x
    double precision :: f_mean 
    integer :: i 

    f_mean = 0.d0 
    do i=1,size(x)
      f_mean = f_mean + x(i)
    enddo
    f_mean = f_mean / dble(size(x))

    return 
  end function f_mean

! variance of a set of values.

  pure function f_variance(x, mean)
    implicit none 
    double precision, intent(in) :: x(:)
    double precision, intent(in), optional :: mean
    double precision :: f_variance, dmean 
    integer :: i

    if (present(mean)) then 
      dmean = mean 
    else 
      dmean = f_mean(x)
    endif 

    f_variance = 0.d0 
    do i=1,size(x)
      f_variance = f_variance + (x(i) - dmean)*(x(i) - dmean)
    enddo 
    f_variance = f_variance / dble(size(x))

    return 
  end function f_variance

! standard deviation of a set of values.

  pure function f_stdev(x, mean)
    implicit none 
    double precision, intent(in) :: x(:)
    double precision, intent(in), optional :: mean 
    double precision :: f_stdev, dmean

    if (present(mean)) then 
      dmean = mean 
    else 
      dmean = f_mean(x) 
    endif 

    f_stdev = sqrt(f_variance(x,dmean))

    return 
  end function f_stdev

! rescaling of a cartesian 3-vector.

  pure function f_res_cart(x)
    implicit none 
    double precision, intent(in) :: x(3)
    double precision :: f_res_cart(3)
    
    f_res_cart = x(3) / norm2(x)

    return 
  end function f_res_cart

! rescaling a spherical 2-vector.

  pure function f_res_sphere(x)
    implicit none 
    double precision, intent(in) :: x(2)
    double precision :: f_res_sphere(2)

    f_res_sphere = x
    do while (f_res_sphere(1) .lt. 0.d0) 
      f_res_sphere(1) = f_res_sphere(1) + 2.d0*c_pi 
    enddo 
    do while(f_res_sphere(1) .gt. 2.d0*c_pi)
      f_res_sphere(1) = f_res_sphere(1) - 2.d0*c_pi 
    enddo 

    if (f_res_sphere(1) .gt. c_pi) then 
      f_res_sphere(1) = 2.d0*c_pi - f_res_sphere(1)
      f_res_sphere(2) = f_res_sphere(2) + c_pi
    endif 

    do while (f_res_sphere(2) .lt. 0.d0) 
      f_res_sphere(2) = f_res_sphere(2) + 2.d0*c_pi 
    enddo 
    do while(f_res_sphere(2) .gt. 2.d0*c_pi)
      f_res_sphere(2) = f_res_sphere(2) - 2.d0*c_pi 
    enddo 

    return 
  end function f_res_sphere

! rescaling a polar 1-vector.

  pure function f_res_polar(x)
    implicit none 
    double precision, intent(in) :: x
    double precision :: f_res_polar

    f_res_polar = x
    do while (f_res_polar .lt. 0.d0)
      f_res_polar = f_res_polar + 2.d0*C_PI 
    enddo 
    do while (f_res_polar .gt. 2.d0*C_PI)
      f_res_polar = f_res_polar - 2.d0*C_PI 
    enddo

    return 
  end function f_res_polar

!...............................................................................
! STRING routines

! removes all white spaces from a string:

  subroutine f_stripspaces(chr)
    implicit none
    character(len=*), intent(inout) :: chr
    integer                         :: stringlen
    integer                         :: last
    integer                         :: actual

    stringlen = len(chr)
    last = 1
    actual = 1
    do while (actual .lt. stringlen)
      if (chr(last:last) .eq. ' ') then
        actual = actual + 1
        chr(last:last) = chr(actual:actual)
        chr(actual:actual) = ' '
      else
        last = last + 1
        if (actual .lt. last) then
          actual = last
        endif
      endif
    enddo
    
    return
  end subroutine f_stripspaces

! read integers:

  subroutine f_read_int(chartag,charfile,value,info)
    implicit none
    character(len=*), intent(in)  :: chartag
    character(len=*), intent(in)  :: charfile
    integer, intent(out)          :: value
    integer, intent(out)          :: info
    character(len=25)             :: tag
    integer                       :: ioerr

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_int > ',trim(charfile),' could not be openend. no value is'
      print *,'            returned.'
      return
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif
      
      if (trim(chartag) .eq. trim(tag)) then
        backspace(12)
        read(12,*,iostat=ioerr) tag,value
        if (ioerr .ne. 0) then
          info = -1
          exit
        endif
        info = 0
        exit
      endif
    enddo
    close(12)

    return
  end subroutine f_read_int

! read doubles:

  subroutine f_read_dbl(chartag,charfile,value,info)
    implicit none
    character(len=*), intent(in)                :: chartag
    character(len=*), intent(in)                :: charfile
    double precision                            :: value
    integer, intent(out)                        :: info
    character(len=25)                           :: tag
    integer                                     :: ioerr

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_dp > ',trim(charfile),' could not be openend. no value is '
      print *,'           returned.'
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif

      if (trim(chartag) .eq. trim(tag)) then
        backspace(12)
        read(12,*,iostat=ioerr) tag,value
        if (ioerr .ne. 0) then
          info = -1
          exit
        endif
        info = 0
        exit
      endif
    enddo
    close(12)

    return
  end subroutine f_read_dbl

! read characters:

  subroutine f_read_chr(chartag,charfile,value,info)
    implicit none
    character(len=*), intent(in)  :: chartag
    character(len=*), intent(in)  :: charfile
    character(len=*), intent(out) :: value
    integer, intent(out)          :: info
    character(len=25)             :: tag
    integer                       :: ioerr

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_char > ',trim(charfile),' could not be openend. no value'
      print *,'             is returned.'
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif

      if (trim(chartag) .eq. trim(tag)) then
        backspace(12)
        read(12,*,iostat=ioerr) tag,value
        if (ioerr .ne. 0) then
          info = -1
          exit
        endif
        info = 0
        exit
      endif
    enddo
    value = trim(value)
    close(12)

    return
  end subroutine f_read_chr

! read vectors:

  subroutine f_read_vec(chartag,charfile,value,info)
    implicit none
    character(len=*), intent(in)                :: chartag
    character(len=*), intent(in)                :: charfile
    double precision, dimension(:), intent(out) :: value
    integer, intent(out)                        :: info
    character(len=25)                           :: tag
    integer                                     :: ioerr

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_vec > ',trim(charfile),' could not be openend. no value is '
      print *,'             returned.'
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif

      if (trim(chartag) .eq. trim(tag)) then
        backspace(12)
        read(12,*,iostat=ioerr) tag,value
        if (ioerr .ne. 0) then
          info = -1
          exit
        endif
        info = 0
        exit
      endif
    enddo
    close(12)

    return
  end subroutine f_read_vec

! read logicals:

  subroutine f_read_log(chartag,charfile,value,info)
    implicit none
      character(len=*), intent(in)    :: chartag
      character(len=*), intent(in)    :: charfile
      logical, intent(out)            :: value
      integer, intent(out)            :: info
      character(len=30)               :: tag
      integer                         :: ioerr

    value = .false.

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_char > ',trim(charfile),' could not be openend. no value'
      print *,'             is returned.'
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif

      if (trim(chartag) .eq. trim(tag)) then
        info = 0
        value = .true.
        exit
      endif
    enddo
    close(12)

    return
  end subroutine f_read_log

! read integers:

  subroutine f_read_store_int(chartag,charfile,values,default,info)
    implicit none
    character(len=*), intent(in)  :: chartag
    character(len=*), intent(in)  :: charfile
    integer, intent(out)          :: values
    integer, intent(in)           :: default
    integer, intent(out)          :: info
    character(len=25)             :: tag
    integer                       :: ioerr

    values = 0
    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_int > ',trim(charfile),' could not be openend. no value is'
      print *,'            returned.'
      return
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif
      
      if (trim(chartag) .eq. trim(tag)) then
        backspace(12)
        read(12,*,iostat=ioerr) tag,values
        if (ioerr .ne. 0) then
          info = -1
          exit
        endif
        info = 0
        exit
      endif
    enddo
    close(12)

    if (info .ne. 0) then
      values = default 
    endif

    return
  end subroutine f_read_store_int

! read doubles:

  subroutine f_read_store_dbl(chartag,charfile,values,default,info)
    implicit none
      character(len=*), intent(in)                :: chartag
      character(len=*), intent(in)                :: charfile
      double precision, intent(out)               :: values
      double precision, intent(in)                :: default
      integer, intent(out)                        :: info
      character(len=25)                           :: tag
      integer                                     :: ioerr

    values = 0.d0

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_dp > ',trim(charfile),' could not be openend. no value is '
      print *,'           returned.'
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif

      if (trim(chartag) .eq. trim(tag)) then
        backspace(12)
        read(12,*,iostat=ioerr) tag,values
        if (ioerr .ne. 0) then
          info = -1
          exit
        endif
        info = 0
        exit
      endif
    enddo
    close(12)

    if (info .ne. 0) then 
      values = default 
    endif

    return
  end subroutine f_read_store_dbl

! read characters:

  subroutine f_read_store_chr(chartag,charfile,values,default,info)
    implicit none
      character(len=*), intent(in)  :: chartag
      character(len=*), intent(in)  :: charfile
      character(len=*), intent(out) :: values
      character(len=*), intent(in)  :: default
      integer, intent(out)          :: info
      character(len=25)             :: tag
      integer                       :: ioerr

    values = ''

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_char > ',trim(charfile),' could not be openend. no value'
      print *,'             is returned.'
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif

      if (trim(chartag) .eq. trim(tag)) then
        backspace(12)
        read(12,*,iostat=ioerr) tag,values
        if (ioerr .ne. 0) then
          info = -1
          exit
        endif
        info = 0
        exit
      endif
    enddo
    close(12)
    
    if (info .eq. 0) then
      values = trim(values)
    else 
      values = trim(default)
    endif

    return
  end subroutine f_read_store_chr

! read vectors:

  subroutine f_read_store_vec(chartag,charfile,values,default,info)
    implicit none
    character(len=*), intent(in)                :: chartag
    character(len=*), intent(in)                :: charfile
    double precision, dimension(:), intent(out) :: values
    double precision, dimension(:), intent(in)  :: default
    integer, intent(out)                        :: info
    character(len=25)                           :: tag
    integer                                     :: ioerr

    values = 0.d0

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_vec > ',trim(charfile),' could not be openend. no value is '
      print *,'             returned.'
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif

      if (trim(chartag) .eq. trim(tag)) then
        backspace(12)
        read(12,*,iostat=ioerr) tag,values
        if (ioerr .ne. 0) then
          info = -1
          exit
        endif
        info = 0
        exit
      endif
    enddo
    close(12)

    if (info .ne. 0) then
      values = default 
    endif

    return
  end subroutine f_read_store_vec

! read logicals:

  subroutine f_read_store_log(chartag,charfile,values,default,info)
    implicit none
      character(len=*), intent(in)    :: chartag
      character(len=*), intent(in)    :: charfile
      logical, intent(out)            :: values
      logical, intent(in)             :: default
      integer, intent(out)            :: info
      character(len=30)               :: tag
      integer                         :: ioerr

    values = .false.

    open(12,file=trim(charfile),action='read',status='old',iostat=ioerr)
    if (ioerr .ne. 0) then
      print *,' read_char > ',trim(charfile),' could not be openend. no value'
      print *,'             is returned.'
    endif

    info = 1
    do
      read(12,*,iostat=ioerr) tag
      if (ioerr .ne. 0) then
        exit
      endif

      if (trim(chartag) .eq. trim(tag)) then
        info = 0
        values = .true.
        exit
      endif
    enddo
    close(12)
    if (info .ne. 0) then
      values = default 
    endif

    return
  end subroutine f_read_store_log

! trim integer string:
  
  function f_trimmed_int(int)
    implicit none
    character(len=15) :: f_trimmed_int
    integer           :: int
    character(len=30) :: dchr

    write(dchr,'(I15)') int
    call f_stripspaces(dchr)
    f_trimmed_int = trim(dchr)

    return
  end function f_trimmed_int

! trim character string:

  function f_trimmed_chr(chr)
    implicit none
    character(len=15) :: f_trimmed_chr
    character(len=30) :: chr
    character(len=30) :: dchr

    dchr = trim(chr)
    call f_stripspaces(dchr)
    f_trimmed_chr = trim(dchr)

    return
  end function f_trimmed_chr

! trim logical string:

  function f_trimmed_log(log)
    implicit none
    character(len=15) :: f_trimmed_log
    logical           :: log

    if (log) then
      f_trimmed_log = 'true'
    else
      f_trimmed_log = 'false'
    endif

    return
  end function f_trimmed_log

! trim double string:

  function f_trimmed_dbl(dbl)
    implicit none
    character(len=15) :: f_trimmed_dbl
    double precision  :: dbl
    character(len=30) :: dchr

    write(dchr,'(F15.5)') dbl
    call f_stripspaces(dchr)
    f_trimmed_dbl = trim(dchr)

    return
  end function f_trimmed_dbl
 
! trim vector:

  function f_trimmed_vec(dbl)
    implicit none
    character(len=15)               :: f_trimmed_vec
    double precision, dimension(3)  :: dbl
    character(len=15)               :: dchr

    write(dchr,100) dbl
100 format(F4.1,' ',F4.1,' ',F4.1)
    f_trimmed_vec = dchr 

    return
  end function f_trimmed_vec

! errors

  subroutine f_critical_(chr,line)
    implicit none 
    character(len=*), intent(in) :: chr 
    integer, intent(in)           :: line 

    print *,'    > critical error in line ',f_trimmed_(line)
    print *,'      of file ',trim(chr)
    stop 

    return 
  end subroutine f_critical_

! create a file name based on the initial file name provided by the user.

  subroutine f_getfilename(chrin,chrout)
    implicit none 
    character(len=*) :: chrin, chrout 
    character(len=4) :: chrnum
    integer :: i 
    logical :: res

    inquire(file=trim(chrin), exist=res)
    if (.not. res) then 
      chrout = chrin 
      return
    endif

    do i=1,5000
      write(chrnum,'(I4)') i 
      chrout = trim(chrnum) // trim(chrin)
      call f_stripspaces(chrout)

      inquire(file=trim(chrout), exist=res)
      if (.not. res) then 
        exit 
      endif 
    enddo
  end subroutine f_getfilename

!...............................................................................

  subroutine f_readlines(filename, lines)
    implicit none 
    character(len=*), intent(in) :: filename 
    integer, intent(out) :: lines 
    integer :: ierr

    open(unit=31, file=trim(filename), action='read', status='old', iostat=ierr)
    if (ierr .ne. 0) then 
      lines = 0 
      return 
    endif 

    lines = 0
    do 
      read(31,*,iostat=ierr)
      if (ierr .ne. 0) then 
        exit 
      endif 
      lines = lines + 1
    enddo 
    close(31)

    return 
  end subroutine f_readlines 

!...............................................................................

end module functions