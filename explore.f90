! explore.f90 - chara - david gallina
!...............................................................................

module explore
  use constants 
  use functions
  use potential
  use lbfgs
  use efol
  use bintree
  use reader
  use omp_lib
  implicit none

! explore parameters.

  double precision, private :: p_deps                 ! grad. conv. criterion
  double precision, private :: p_dnrg                 ! energy conv. criterion
  double precision, private :: p_nnrg                 ! inverse energy criterion
  double precision, private :: p_dvec                 ! state conv. criterion
  double precision, private :: p_offset               ! size of saddle offset
  
  integer, private :: p_modes                         ! number of ef modes
  integer, private :: p_pool                          ! size of lm pool
  integer, private :: p_nm                            ! maximum number of lm 
  integer, private :: p_ns                            ! maximum number of ts
  integer, private :: p_out                           ! output periodicity
  
! storage arrays.

  type(t_lm), allocatable :: mvec(:)                  ! local minima storage
  type(t_ts), allocatable :: svec(:)                  ! transition state storage
  type(t_tree) :: lmtree                              ! local minima tree
  type(t_tree) :: tstree                              ! transition state tree

! control variables.

  integer :: nm                                       ! current number of lm
  integer :: ns                                       ! current number of ts

contains

!...............................................................................

  subroutine explore_()
    implicit none
    double precision :: xopt(c_n), energy, grad(c_n)
    integer :: pos, i, j, iter
    logical :: conv
    
! read parameters:

    call explore_readparms()

! output.

    print *,''
    print *,'    >>> explore settings...'
    print *,'      > max. number of lm:      ',trim(f_trimmed_(p_nm))
    print *,'      > max. number of ts:      ',trim(f_trimmed_(p_ns))
    print *,'      > number of pool lm:      ',trim(f_trimmed_(p_pool))
    print *,'      > number of ef searches:  ',trim(f_trimmed_(p_modes))
    print *,''

! allocate minima and saddle point arrays.

    allocate(mvec(p_nm))
    do i=1,p_nm
      allocate(mvec(i)%x(C_N))
    enddo
    nm = 0

    allocate(svec(p_ns))
    do i=1,p_ns
      allocate(svec(i)%x(C_N))
    enddo
    ns = 0

! create initial pool of local minima.

    do i=1,p_pool
      xopt = potential_random()
      call lbfgs_(c_n, 5, xopt, p_deps, conv, energy, 5000, j, .false.)
      call potential_(xopt, energy, grad)
      if (.not. conv) then
        cycle
      endif

      call explore_add_lm(xopt, pos)
      call potential_(xopt, energy, grad)
    enddo

! start of the main algorithm.

    iter = 1
    do while (iter .le. nm)

! every p_out iterations, the located stationary configurations are stored.

      if (mod(iter-1,p_out) .eq. 0) then
        print *,''
        print *,'    explore > explored lm:   ',trim(f_trimmed_(iter))
        print *,'            > total lm:      ',trim(f_trimmed_(nm))
      endif

      call explore_search_ef(iter)

      iter = iter + 1
    enddo

! store minima and saddle points.

    open(unit=15,file='min.data',action='write',status='replace')
    do i=1,nm
      write(15,'(F15.5,F15.5,I8,F12.5,F12.5,F12.5)') &
            mvec(i)%e, mvec(i)%s, i, mvec(i)%m
    enddo
    close(15)

    open(unit=15,file='ts.data',action='write',status='replace')
    do i=1,ns
      write(15,'(F15.5,F15.5,I3,I8,I8,I3,I3,I3)') &
            svec(i)%e,svec(i)%s,0,svec(i)%iloc,0,0,0
    enddo
    close(15)

! store the associated configurations.

    open(unit=15,file='min.pts',action='write',status='replace')
    do i=1,nm 
      write(15,*) mvec(i)%x 
    enddo 
    close(15)

    open(unit=15,file='ts.pts',action='write',status='replace')
    do i=1,ns 
      write(15,*) svec(i)%x 
    enddo 
    close(15)

! deallocate:

    deallocate(mvec)
    deallocate(svec)
    call lmtree%destroy()
    call tstree%destroy()

    return
  end subroutine explore_

!...............................................................................
! routine to add a local minimum to the current database of local minima.

  subroutine explore_add_lm(x, pos)
    implicit none
    double precision, dimension(c_n), intent(in) :: x     ! input state
    integer, intent(out) :: pos                           ! id of state
    double precision :: g(c_n), s, e, m(3)                ! properties of state
    integer :: i, nev, zev                                ! iterators

! at first, we calculate the energy and vibrational entropy.

    call potential_(x, e, g)
    call potential_entropy(x, s, nev, zev)
    m = potential_moment(x) 
    if (nev .gt. 0) then
      pos = -1
      return
    endif

! see if lm is new.

    pos = 0
    do i=1,nm 
      if (abs(e - mvec(i)%e) .lt. p_dnrg) then 
        if (potential_distance(x, mvec(i)%x) .lt. p_dvec) then 
          pos = i 
          exit 
        endif 
      endif 
    enddo

    if (pos .eq. 0) then
      if (nm + 1 .le. p_nm) then 
        nm = nm + 1 
        mvec(nm)%x = x 
        mvec(nm)%e = e 
        mvec(nm)%s = s 
        mvec(nm)%m = m
        mvec(nm)%pos = nm 
        pos = nm 
      else 
        pos = -1
      endif
    endif

    return
  end subroutine explore_add_lm

!...............................................................................
! routine to add a first-order saddle point to the current database:

  subroutine explore_add_ts(x, evec)
    implicit none
    double precision, intent(in) :: x(c_n), evec(c_n)
    double precision :: g(c_n), xp(c_n), xm(c_n), s, e, ep, em
    integer :: i, mpos, ppos, nev, j, zev, pos
    logical :: conv

! at first, we calculate the energy and moment.

    call potential_(x, e, g)
    pos = 0
    do i=1,ns 
      if (abs(e - svec(i)%e) .lt. p_dnrg) then 
        if (potential_distance(x, svec(i)%x) .lt. p_dvec) then 
          pos = i 
          exit 
        endif 
      endif
    enddo

    if (pos .gt. 0) then 
      return 
    endif

! check if array is full.

    if (ns+1 .gt. p_ns) then
      return
    endif

! if the state is new, we calculate its vibrational entropy.

    call potential_entropy(x, s, nev, zev)

! we calculate the adjacent minima and its time-reversed configuration.

    xp = x + p_offset * evec
    call lbfgs_(c_n, 5, xp, p_deps, conv, ep, 5000, j, .false.)
    if (.not. conv) then
      return
    endif
    call explore_add_lm(xp,ppos)

    xm = x - p_offset * evec
    call lbfgs_(c_n, 5, xm, p_deps, conv, em, 5000, j, .false.)
    if (.not. conv) then
      return
    endif
    call explore_add_lm(xm,mpos)

    if ((mpos .le. 0) .or. (ppos .le. 0)) then
      return
    endif

    if (mpos .eq. ppos) then 
      return 
    endif

! we update the transition state array:

    ns = ns + 1
    svec(ns)%x = x
    svec(ns)%e = e
    svec(ns)%s = s
    svec(ns)%iloc = (/ mpos, ppos /)

    return
  end subroutine explore_add_ts

!...............................................................................
! routine to find first-order saddle points from a given local minimum ipos by 
! employing a number of eigenvector following searches.

  subroutine explore_search_ef(ipos)
    implicit none
    integer, intent(in) :: ipos
    double precision :: xopt(C_N), evec(C_N), prod 
    integer :: mode 
    logical :: conv 

! searching along the modes of the hessian of the local minimum ipos.

!$omp parallel do private(xopt,evec,prod,conv)

    do mode=-p_modes,p_modes 
      if (mode .eq. 0) then 
        cycle 
      endif 

      xopt = mvec(ipos)%x
      call efol_(xopt, c_n, mode, evec, prod, conv)
      if (.not. conv) then
        cycle 
      endif
      
!$omp critical (addTS) 

!$omp flush(ns)

      call explore_add_ts(xopt, evec)

!$omp end critical (addTS)
    
    enddo

!$omp end parallel do 

    return
  end subroutine explore_search_ef

!...............................................................................
! parameters of the explore module.

  subroutine explore_readparms()
    implicit none
    integer :: istat 
    character(len=30) :: errmsg
    logical :: found

    call reader_int('params.dat', 'explore_nm', p_nm, found, .false., istat, & 
                    errmsg)
    if (.not. found) then 
      p_nm = 1000
    endif 

    call reader_int('params.dat', 'explore_ns', p_ns, found, .false., istat, & 
                    errmsg)
    if (.not. found) then 
      p_ns = 10000
    endif 

    call reader_int('params.dat', 'explore_modes', p_modes, found, .false., &
                    istat, errmsg)
    if (.not. found) then 
      p_modes = 10
    endif 

    call reader_int('params.dat', 'explore_pool', p_pool, found, .false., &
                    istat, errmsg)
    if (.not. found) then 
      p_pool = 1000
    endif 

    call reader_int('params.dat', 'explore_output', p_out, found, .false., &
                    istat, errmsg)
    if (.not. found) then 
      p_out = 25
    endif 

    call reader_double('params.dat', 'explore_deps', p_deps, found, .false., &
                       istat, errmsg)
    if (.not. found) then 
      p_deps = 1.d-6
    endif 

    call reader_double('params.dat', 'explore_dnrg', p_dnrg, found, .false., &
                       istat, errmsg)
    if (.not. found) then 
      p_dnrg = 1.d-4 
    endif 
    p_nnrg = 1.d0/p_dnrg

    call reader_double('params.dat', 'explore_dvec', p_dvec, found, .false., &
                       istat, errmsg)
    if (.not. found) then 
      p_dvec = 1.d-2 
    endif 

    call reader_double('params.dat', 'explore_offset', p_offset, found, &
                       .false., istat, errmsg)
    if (.not. found) then 
      p_offset = 1.d-2
    endif 

    return
  end subroutine explore_readparms

!...............................................................................
! implementation of binary search. 
  
! insertion routine.

  subroutine bs_insert(m, position)
    type(t_lm), intent(in) :: m
    integer, intent(out) :: position 
    integer :: pos

    call bs_lower_bound(m, pos)
    if (pos .le. size(mvec)) then 
      if (bs_compare(mvec(pos), m) .eq. 0) then 
        position = pos 
        return 
      endif 
    endif
    
    nm = nm + 1
    mvec(1:nm) = [mvec(:pos-1), m, mvec(pos:nm)]
    
    return
  end subroutine bs_insert

! function to create energy key.

  pure function bs_energy_key(energy) result(key)
    double precision, intent(in) :: energy
    integer :: key
    
    key = nint(energy*p_nnrg)

    return 
  end function bs_energy_key

! function to compare two local minima with each other.

  function bs_compare(m1, m2) result(sign)
    type(t_lm), intent(in) :: m1, m2 
    integer :: sign, ek1, ek2, i 

! first compare energies.

    ek1 = bs_energy_key(m1%e)
    ek2 = bs_energy_key(m2%e)
    if (ek1 .lt. ek2) then 
      sign = -1
      return 
    elseif (ek1 .gt. ek2) then 
      sign = 1
      return 
    endif 

! tie in the energy key. compare coordinates lexicographically.

    do i=1,c_n 
      if (m1%x(i) .lt. m2%x(i) - 1.d-1) then 
        sign = -1
        return 
      elseif (m1%x(i) .gt. m2%x(i) + 1.d-1) then 
        sign = 1 
        return 
      endif
    enddo
    sign = 0

    return 
  end function bs_compare

!...............................................................................
! find lower bound.

  subroutine bs_lower_bound(m, pos)
    type(t_lm), intent(in) :: m
    integer, intent(out) :: pos 
    integer :: lo, hi, mid, cmp 

    lo = 1 
    hi = nm + 1
    do while (lo .lt. hi) 
      mid = (lo + hi)/2
      cmp = bs_compare(mvec(mid), m)
      if (cmp .lt. 0) then
        lo = mid + 1
      else
        hi = mid 
      endif 
    enddo 
    pos = lo 

    return
  end subroutine bs_lower_bound

!...............................................................................

end module explore





