! connect.f90 <> wraith <> 2025 <> david gallina
!
! the module attempts to connect a database of local minima by employing nudged 
! elastic band calculations.

module connect
  use constants
  use functions 
  use potential 
  use lbfgs
  use dneb
  use efol
  use bintree
  use omp_lib
  implicit none

  type(t_node), pointer :: lmtree => null()
  type(t_lm), allocatable :: mvec(:)
  type(t_ts), allocatable :: svec(:)
  integer, allocatable :: amatrix(:,:)
  double precision, allocatable :: dmatrix(:,:), disgs(:)
  integer :: nm, ns, ninit, nmmax, nsmax, iter

contains 

  subroutine connect_()
    implicit none 
    double precision :: x(c_n), e, xts(c_n), evec(c_n), prod
    integer :: i, j, ierr, pos
    logical :: conv, new

! set maximum number of local minima and transition states.

    nmmax = 10000
    nsmax = 10000
    nm = 0 
    ns = 0

! allocate database.


    allocate(amatrix(nmmax,nmmax), source=0)
    allocate(dmatrix(nmmax,nmmax), source=0.d0)

    allocate(mvec(nmmax))
    do i=1,nmmax 
      allocate(mvec(i)%x(c_n))
    enddo 
    allocate(svec(nsmax))
    do i=1,nsmax 
      allocate(svec(i)%x(c_n))
    enddo
    print *,' get minima'

! get initial database.

    open(unit=12, file='minseed.pts', action='read', status='old')
    do 
      read(12,*,iostat=ierr) x 
      if (ierr .ne. 0) then 
        exit 
      endif 
      call lbfgs_(c_n, 5, x, 1.d-5, conv, e, 1000, j, .false.)
      if (conv) then 
        call connect_addlm(x, pos, new)

        !call bintree_add(lmtree, x, e, pos, nm)
      endif 
    enddo 
    close(12)
    !call bintree_traversal(lmtree)
    !stop
    ninit = nm

    print *,'sort distances:'

! sort after distances:

    allocate(disgs(nm), source=0.d0)
    do i=1,nm 
      disgs(i) = potential_distance(mvec(i)%x, mvec(1)%x)
    enddo

    do 
      new = .false.
      do i=3,nm 
        if (disgs(i) .lt. disgs(i-1)) then 
          x = mvec(i)%x 
          e = mvec(i)%e 
          mvec(i)%x = mvec(i-1)%x 
          mvec(i)%e = mvec(i-1)%e 
          mvec(i-1)%x = x 
          mvec(i-1)%e = e

          e = disgs(i) 
          disgs(i) = disgs(i-1)
          disgs(i-1) = e
          new = .true.
        endif
      enddo 
      if (.not. new) then 
        exit 
      endif
    enddo
    deallocate(disgs)

! get distances.

    do i=1,nm 
      do j=1,nm 
        if (i .eq. j) then 
          dmatrix(i,j) = 1.d8
          dmatrix(j,i) = 1.d8 
        else 
          dmatrix(i,j) = potential_distance(mvec(i)%x,mvec(j)%x)
        endif 
      enddo 
    enddo 

! start to connect minima.

!$omp parallel private(i, pos, xts, evec, prod, conv, iter)

    iter = 1
    do while (iter .lt. nm)
      if (omp_get_thread_num() .eq. 0) then 
        print *,iter,nm,ns,omp_get_num_threads() 
      endif

!$omp do

     do j=1,10

!$omp critical (findpos)

        pos = connect_findpos(iter)
        amatrix(iter,pos) = -1
        
!$omp end critical (findpos)
        
        call dneb_(mvec(iter)%x, mvec(pos)%x, xts, 9)
        call efol_(xts, c_n, 1, evec, prod, conv)

!$omp critical (addts)

        if (conv) then
          call connect_addts(xts, evec)
        endif

!$omp end critical (addts)

      enddo

!$omp end do

!$omp flush(nm)
!$omp barrier

      iter = iter + 1
 
      if (ns .ge. nsmax) then 
        exit
      endif
    enddo

!$omp end parallel

    open(unit=11, file='min.data', action='write', status='replace')
    open(unit=12, file='min.pts', action='write', status='replace')
    open(unit=13, file='ts.data', action='write', status='replace')
    open(unit=14, file='ts.pts', action='write', status='replace')

    do i=1,nm 
      write(11,'(F12.5,F12.5,I4,I4,I4,I4)') mvec(i)%e, 0.d0, 0, 0, 0, 0
      write(12,'(94(F12.5))') mvec(i)%x
    enddo 

    do i=1,ns 
      write(13,'(F12.5,F12.5,I4,I6,I6,I4,I4,I4)') svec(i)%e, 0.d0, 0, svec(i)%iloc(1), svec(i)%iloc(2), 0, 0, 0
      write(14,'(94(F12.5))') svec(i)%x 
    enddo 

    close(11)
    close(12)
    close(13)
    close(14)

    return
  end subroutine connect_

!...............................................................................

  function connect_findpos(iter)
    implicit none 
    double precision :: dmin
    integer :: connect_findpos, iter, i, j, queue(nm), front, rear, startNode 
    integer :: current  
    logical :: visited(nm)

    connect_findpos = 0

! find all connected nodes.

    visited = .false.
    queue = 0
    front = 1
    rear = 0

    startNode = 1 
    rear = rear + 1
    queue(rear) = startNode 
    visited(startNode) = .true.

    do while (front .le. rear)
      current = queue(front)
      front = front + 1
      do j=1,nm 
        if ((amatrix(current, j) .eq. 1) .and. (.not. visited(j))) then 
          rear = rear + 1
          queue(rear) = j 
          visited(j) = .true.
        endif 
      enddo 
    enddo

! find unconnected one with shortest distance:

    dmin = 1.d8
    connect_findpos = 0
    do i=1,nm
      if (i .eq. iter) then 
        cycle 
      endif
      if (amatrix(iter, i) .eq. -1) then 
        cycle 
      endif 

      if (visited(i) .eqv. .false.) then 
        if (dmatrix(iter, i) .lt. dmin) then
          dmin = dmatrix(iter,i)
          connect_findpos = i
        endif 
      endif 
    enddo 

    return 
  end function connect_findpos 

!...............................................................................

  subroutine connect_addlm(x, pos, new)
    implicit none 
    double precision :: x(c_n), g(c_n), e 
    integer :: pos, i
    logical :: new

    call potential_(x, e, g)
    
    pos = 0
    new = .true.
    do i=1,nm 
      if (abs(mvec(i)%e - e) .lt. 1.d-5) then 
        if (potential_distance(mvec(i)%x, x) .lt. 1.d-2) then
          pos = i 
          new = .false.
          exit 
        endif 
      endif 
    enddo

    if (nm .eq. nmmax) then 
      pos = 0
      return 
    endif

    if (pos .eq. 0) then 
      nm = nm + 1
      mvec(nm)%x = x 
      mvec(nm)%e = e 
      pos = nm 
    endif

    return 
  end subroutine connect_addlm 

!...............................................................................

  subroutine connect_addts(xts, evec)
    implicit none 
    double precision :: xts(c_n), evec(c_n), g(c_n), ets, ep, em, xp(c_n)
    double precision :: xm(c_n)
    integer :: i, ppos, mpos, j 
    logical :: pnew, mnew, conv  

    if (ns .eq. nsmax) then 
      return 
    endif

    call potential_(xts, ets, g)
    do i=1,ns 
      if (abs(svec(i)%e - ets) .lt. 1.d-5) then 
        if (potential_distance(svec(i)%x, xts) .lt. 1.d-1) then 
          return 
        endif 
      endif 
    enddo 

    xp = xts + 1.d-2*evec 
    call lbfgs_(c_n, 5, xp, 1.d-5, conv, ep, 1000, j, .false.)
    call connect_addlm(xp, ppos, pnew)

    xm = xts - 1.d-2*evec 
    call lbfgs_(c_n, 5, xm, 1.d-5, conv, em, 1000, i, .false.)
    call connect_addlm(xm, mpos, mnew)

    if (mpos .eq. ppos) then 
      return 
    endif

    if ((mpos .eq. 0) .or. (ppos .eq. 0)) then 
      return 
    endif

    print *,mpos,ppos
    ns = ns + 1
    svec(ns)%x = xts 
    svec(ns)%e = ets 
    svec(ns)%iloc(1) = mpos 
    svec(ns)%iloc(2) = ppos

    if (amatrix(ppos, mpos) .eq. 0) then 
      amatrix(ppos, mpos) = 1
      amatrix(mpos, ppos) = 1
    endif

    if ((pnew) .and. (mnew)) then 
      do i=1,nm 
        do j=1,nm 
          if ((i .ge. nm-1) .or. (j .ge. nm-1)) then
            dmatrix(i,j) = potential_distance(mvec(i)%x, mvec(j)%x)
          endif
        enddo 
      enddo
    elseif ((pnew) .and. (.not. mnew)) then 
      do i=1,nm 
        do j=1,nm 
          if ((i .ge. nm) .or. (j .ge. nm)) then 
            dmatrix(i,j) = potential_distance(mvec(i)%x, mvec(j)%x)
          endif 
        enddo 
      enddo
    elseif ((.not. pnew) .and. (mnew)) then 
      do i=1,nm 
        do j=1,nm 
          if ((i .ge. nm) .or. (j .ge. nm)) then 
            dmatrix(i,j) = potential_distance(mvec(i)%x, mvec(j)%x)
          endif 
        enddo 
      enddo
    endif

    return 
  end subroutine connect_addts 

!...............................................................................

end module connect
