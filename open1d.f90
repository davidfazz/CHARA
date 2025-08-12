! open1d.f90 - chara - david gallina
!...............................................................................
! this potential describes an ensemble of interacting magnetic nanoparticles, in 
! which each np carries a classical superspin that is described by one single 
! polar angle.
! the nps are deposited on a two-dimensional planar surface with different 
! degrees of disorder and different kinds of underlying lattice structures.
! the following magnetic effects are implemented:
!  - dipolar interactions between the mnps.
!  - zeeman interactions between the mnps and external magnetic fields.
! in contrast to dpls1d potential, the ensemble is read from file and not 
! created.
!
! update: 11/08/25
! streamlined potential and added get and set routines for magnetic field.
!...............................................................................

module open1d
  use constants
  use functions
  use random
  implicit none 
  
  double precision, allocatable, private :: xx(:,:)   ! xx interaction
  double precision, allocatable, private :: xy(:,:)   ! xy interaction
  double precision, allocatable, private :: yy(:,:)   ! yy interaction

  double precision, private :: p_e0                   ! energy scaling
  double precision, private :: p_b0                   ! field scaling
  double precision, private :: p_t0                   ! temp scaling

  double precision, private :: p_field(3)             ! magnetic field
  logical, private :: p_field_relative                ! relative field

  type(t_np), allocatable, private :: p_ens(:)        ! ensemble

contains

!...............................................................................
! initialization routine:

  subroutine open1d_init()
    implicit none 
    double precision :: rvec(3), rabs, rabs5          ! position of nps
    double precision :: dvec(3), mindist              ! distance of nps
    integer :: i, j                                   ! iterators

! output of settings:

    print *,'    > open1d potential initializing..      '
    print *,'                                           '

! read potential parameters.

    call open1d_readparms()
    print *,'      > number of particles:',c_p

! get scaling parameters.

    mindist = 1.d8
    do i=1,c_p
      dvec = p_ens(1)%xyz - p_ens(i)%xyz 
      if (norm2(dvec) .lt. mindist) then 
        mindist = norm2(dvec)
      endif
    enddo

! calculate scaling parameters.

    p_e0 = (c_mu0 * p_ens(1)%moment * p_ens(1)%moment) &
         / (8.d0 * c_pi * mindist * mindist * mindist)
    p_b0 = p_e0 / p_ens(1)%moment
    p_t0 = p_e0 / c_kb 

! output.

    print *,'    >>> scaling..'
    print *,'      > energy scaling:     ',f_trimmed_(p_e0) 
    print *,'      > field scaling:      ',f_trimmed_(p_b0)
    print *,'      > temperature scaling:',f_trimmed_(p_t0)
    print *,'' 

! calculate the interactions:

    allocate(xx(c_p,c_p),yy(c_p,c_p),xy(c_p,c_p))
    xx = 0.d0 
    xy = 0.d0 
    yy = 0.d0
    do i=1,c_p 
      do j=1,c_p 
        rvec = p_ens(i)%xyz - p_ens(j)%xyz
        rabs = norm2(rvec)
        rabs5 = rabs**5
        if (i .eq. j) then
          cycle 
        endif
        xx(i,j) = xx(i,j) + rvec(1)*rvec(1) / rabs5
        xy(i,j) = xy(i,j) + rvec(1)*rvec(2) / rabs5
        yy(i,j) = yy(i,j) + rvec(2)*rvec(2) / rabs5 
      enddo
    enddo 

    return
  end subroutine open1d_init

!...............................................................................
! deinitialization.

  subroutine open1d_deinit()
    implicit none

    deallocate(p_ens)
    deallocate(xx)
    deallocate(xy)
    deallocate(yy)

    return 
  end subroutine open1d_deinit

!...............................................................................
! energy and gradient of input configuration x.

  subroutine open1d_potential(x,e,g)
    implicit none
    double precision, intent(in) :: x(c_n) 
    double precision, intent(out) :: g(c_n), e  
    double precision :: cosx(c_n), sinx(c_n), si(3), sj(3), di(3), term(3) 
    integer :: i, j

! initialize variables.

    sinx = sin(x)
    cosx = cos(x)

! calculate dipolar energy and gradient.

    e = 0.d0
    g = 0.d0
    do i=1,c_p
      si = p_ens(i)%moment * [ cosx(i), sinx(i), 0.d0 ]
      di = p_ens(i)%moment * [-sinx(i), cosx(i), 0.d0 ]
      
      term = 0.d0
      do j=1,c_p
        sj = p_ens(j)%moment * [ cosx(j), sinx(j), 0.d0 ]

        term(1) = term(1) + yy(i,j)*sj(1) - 2.d0*xx(i,j)*sj(1) - 3.d0*xy(i,j)*sj(2)
        term(2) = term(2) + xx(i,j)*sj(2) - 2.d0*yy(i,j)*sj(2) - 3.d0*xy(i,j)*sj(1)
        term(3) = 0.d0
      enddo
      e = e + c_mu0/(8.d0*c_pI) * dot_product(si,term)
      g(i) = c_mu0/(4.d0*c_pI) * dot_product(di,term)
    enddo

! calculate zeeman energy and gradient.

    do i=1,c_p
      si = p_ens(i)%moment * [ cosx(i), sinx(i), 0.d0 ]
      di = p_ens(i)%moment * [-sinx(i), cosx(i), 0.d0 ]

      e = e - dot_product(si,p_field)
      g(i) = g(i) - dot_product(di,p_field)
    enddo

    return 
  end subroutine open1d_potential

!...............................................................................
! calculate hessian matrix of input configuration x.
  
  subroutine open1d_hessian(x,h)
    implicit none 
    double precision, intent(in) :: x(c_n)
    double precision, intent(out) :: h(c_n,c_n)
    double precision :: sinx(c_n), cosx(c_n), sj(3), dj(3), di(3), ti(3) 
    double precision :: oterm(3), dterm(3) 
    integer :: i, j

! initialize variables:

    sinx = sin(x)
    cosx = cos(x)

! calculate hessian of dipole interaction;

    h = 0.d0
    do i=1,c_p
      di = p_ens(i)%moment * [ -sinx(i),  cosx(i), 0.d0 ]
      ti = p_ens(i)%moment * [ -cosx(i), -sinx(i), 0.d0 ]

      dterm = 0.d0
      do j=1,c_p
        sj = p_ens(j)%moment * [ cosx(j), sinx(j), 0.d0 ]
        dj = p_ens(j)%moment * [-sinx(j), cosx(j), 0.d0 ]

! off-diagonal terms:

        oterm(1) = yy(i,j)*dj(1) - 2.d0*xx(i,j)*dj(1) - 3.d0*xy(i,j)*dj(2)
        oterm(2) = xx(i,j)*dj(2) - 2.d0*yy(i,j)*dj(2) - 3.d0*xy(i,j)*dj(1)
        oterm(3) = xx(i,j)*dj(3) + yy(i,j)*dj(3)
        h(i,j) = h(i,j) + c_mu0/(4.d0*c_pI) * dot_product(di,oterm)

! diagonal terms:

        dterm(1) = dterm(1) + yy(i,j)*sj(1) - 2.d0*xx(i,j)*sj(1) - 3.d0*xy(i,j)*sj(2)
        dterm(2) = dterm(2) + xx(i,j)*sj(2) - 2.d0*yy(i,j)*sj(2) - 3.d0*xy(i,j)*sj(1)
        dterm(3) = 0.d0
      enddo

      h(i,i) = h(i,i) + c_mu0/(4.d0*c_pI) * dot_product(ti,dterm)
    enddo

! calculate hessian of zeeman interaction;

    do i=1,c_n
      ti = p_ens(i)%moment * [ -cosx(i), -sinx(i), 0.d0 ] 
      
      h(i,i) = h(i,i) - dot_product(ti,p_field)
    enddo

    return
  end subroutine open1d_hessian

!...............................................................................
! rescaling of the vector x into the interval [0,2pi];

  function open1d_rescale(x)
    implicit none
    double precision, intent(in) :: x(c_n)
    double precision :: open1d_rescale(c_n)
    integer :: i 

    do i=1,c_n
      open1d_rescale(i) = f_res_polar(x(i))
    enddo

    return 
  end function open1d_rescale

!...............................................................................
! create random magnetic configuration:

  function open1d_random()
    implicit none
    double precision :: open1d_random(c_p) 
    integer :: i

    do i=1,c_p
      open1d_random(i) = random_uniform()*c_pi*2.d0
    enddo

    return 
  end function open1d_random

!...............................................................................
! calculate distance between vectors.

  function open1d_distance(x,y)
    implicit none 
    double precision, intent(in) :: x(c_p), y(c_p)
    double precision :: open1d_distance

    open1d_distance = f_dist_polar(x,y)

    return 
  end function open1d_distance

!...............................................................................
! find state having the opposite magnetization of x.

  function open1d_reversal(x) 
    implicit none 
    double precision, intent(in) :: x(c_n)
    double precision :: open1d_reversal(c_n)

    open1d_reversal = x + c_pi
    open1d_reversal = open1d_rescale(open1d_reversal)

    return 
  end function open1d_reversal

!...............................................................................
! vibrational entropy of magnetic configuration x:

  subroutine open1d_entropy(x, s, nev, zev)
    implicit none 
    double precision, intent(in) :: x(c_n) 
    double precision, intent(out) :: s 
    integer, intent(out) :: nev, zev
    double precision :: h(c_n,c_n), evec(c_n,c_n), eval(c_n)
    integer :: i

    call open1d_hessian(x,h)
    call f_dsyev(h,evec,eval)

    nev = 0
    s = 0.d0
    zev = 0
    do i=1,c_n
      if (ABS(eval(i)) .lt. 1.d-5) then
        zev = zev + 1 
      elseif (eval(i) .lt. -1.d-5) then
        nev = nev + 1 
      else 
        s = s + LOG(eval(i))
      endif 
    enddo

    return 
  end subroutine open1d_entropy

!...............................................................................

  function open1d_moment(x)
    implicit none 
    double precision, intent(in) :: x(c_n)
    double precision :: open1d_moment(3)
    integer :: i 

    open1d_moment = 0.d0
    do i=1,c_n
      open1d_moment = open1d_moment + [ cos(x(i)), sin(x(i)), 0.d0]
    enddo 
    open1d_moment = open1d_moment/dble(c_n)

    return 
  end function open1d_moment

!...............................................................................

  subroutine open1d_ensemble(ensemble)
    implicit none 
    type(t_np) :: ensemble(c_p)
    integer :: i

    do i=1,c_n
      ensemble(i) = p_ens(i)
    enddo 

    return 
  end subroutine open1d_ensemble

!...............................................................................

  subroutine open1d_setfield(field)
    implicit none 
    double precision :: field(3) 

    p_field = field 

    return 
  end subroutine open1d_setfield

!...............................................................................

  function open1d_getfield()
    implicit none 
    double precision :: open1d_getfield(3)

    open1d_getfield = p_field 

    return 
  end function open1d_getfield 

!...............................................................................
! read parameters:

  subroutine open1d_readparms()
    implicit none 
    integer   :: info, i, ierr

! magnetic field.

    p_field = 0.d0
    call f_read_('magnetic_field','params.dat',p_field,info)
    call f_read_('magnetic_field_rel','params.dat',p_field_relative,info)

! ensemble. 

    open(unit=11,file='ensemble.data',action='read',status='old')
    c_p = 0
    do
      read(11,*,iostat=ierr)
      if (ierr .ne. 0) then 
        exit 
      endif 
      c_p = c_p + 1
    enddo 
    allocate(p_ens(c_p))

    rewind(11)
    do i=1,c_p 
      read(11,*) p_ens(i)%xyz, p_ens(i)%radius, p_ens(i)%moment
    enddo 
    close(11)

    c_n = c_p

    return 
  end subroutine open1d_readparms 

!...............................................................................

end module open1d
