! dpls1d.f90 - chara - david gallina
!...............................................................................
! this potential describes an ensemble of interacting magnetic nanoparticles, in 
! which each np carries a classical superspin that is described by one single 
! polar angle.
! the nps are deposited on a two-dimensional planar surface with different 
! degrees of disorder and different kinds of underlying lattice structures.
! the following magnetic effects are implemented:
!  - dipolar interactions between the mnps.
!  - zeeman interactions between the mnps and external magnetic fields.
!
! update: 11/08/25
! streamlined potential and added get and set routines for magnetic field.
!...............................................................................

module dpls1d
  use constants
  use functions
  use random
  implicit none 

! module globals.

  double precision, allocatable, private :: xx(:,:)   ! xx interaction
  double precision, allocatable, private :: xy(:,:)   ! xy interaction
  double precision, allocatable, private :: yy(:,:)   ! yy interaction
  
  type(t_np), allocatable, private :: p_ens(:)        ! ensemble

  double precision, private :: p_dx                   ! x latt constant (nm)
  double precision, private :: p_dy                   ! y latt constant (nm)
  double precision, private :: p_angle                ! angle of unit cell
  double precision, private :: p_dsig                 ! lattice disorder
  double precision, private :: p_radius               ! radius of nps (nm)
  double precision, private :: p_rsig                 ! disorder of nps 
  double precision, private :: p_mag                  ! np magn. (muB/nm^3)
  double precision, private :: p_field(3)             ! magnetic field (mT)
  double precision, private :: p_e0                   ! energy scaling (meV)
  double precision, private :: p_b0                   ! field scaling (mT)
  double precision, private :: p_t0                   ! temp scaling (K)

  integer, private :: p_nx                            ! number of x nps
  integer, private :: p_ny                            ! number of y nps 
  integer, private :: p_npbcx                         ! number of x pbcs
  integer, private :: p_npbcy                         ! number of y pbcs

  logical, private :: p_field_relative                ! relative or total field

contains

!...............................................................................
! initialization routine:

  subroutine dpls1d_init()
    implicit none 
    double precision, allocatable :: xgrad(:)         ! grad for np relaxation
    double precision :: sigx, sigy                    ! dummies for disorder 
    double precision :: rvec(2), rabs, rabs5          ! position of np 
    double precision :: dvec(2), dabs                 ! distance between nps
    double precision :: dx, dy                        ! total size of unit cell
    double precision :: u(2), v(2), hu, hv, s, t      ! unit cell boundaries
    double precision :: xvec(4)                       ! unit cell boundaries
    double precision :: cpos(2)                       ! unit cell center
    double precision :: maxdist                       ! max distance for pbcs
    double precision :: cvec(2)                       ! vector to unit cell copy
    integer :: ix, iy, ibx, iby, i, j, k
    logical :: overlap

! read potential parameters and allocate space.

    call dpls1d_readparms()

! output of settings:

    print *,'    > dpls1d potential initializing..      '
    print *,'                                           '
    print *,'    >>> lattice settings..                 '
    print *,'      > x lattice constant: ',f_trimmed_(p_dx)
    print *,'      > y lattice constant: ',f_trimmed_(p_dy)
    print *,'      > lattice angle:      ',f_trimmed_(p_angle)
    print *,'      > lattice disorder:   ',f_trimmed_(p_dsig)
    print *,'    >>> particle settings..                '
    print *,'      > particle radius:    ',f_trimmed_(p_radius)
    print *,'      > particle disorder:  ',f_trimmed_(p_rsig)
    print *,'      > particle magnet.:   ',f_trimmed_(p_mag)
    print *,'    >>> unit cell settings..               '
    print *,'      > x dimensions:       ',f_trimmed_(p_nx)
    print *,'      > y dimensions:       ',f_trimmed_(p_ny)
    print *,'      > x boundary cells:   ',f_trimmed_(p_npbcx)
    print *,'      > y boundary cells:   ',f_trimmed_(p_npbcy)
    print *,'                                           '

! absolute size of unit cell.

    dx = DBLE(p_nx)*p_dx 
    dy = DBLE(p_ny)*p_dy

! create nanoparticles.

    do i=1,c_p
      p_ens(i)%radius = random_gauss(p_radius,p_rsig)
      p_ens(i)%volume = 4.d0/3.d0*c_pi*p_ens(i)%radius**3
      p_ens(i)%moment = p_ens(i)%volume*p_mag*c_mub
    enddo

! calculate scaling parameters.

    p_e0 = (c_mu0 * p_ens(1)%moment * p_ens(1)%moment) &
         / (8.d0 * c_pi * p_dx * p_dx * p_dx)
    p_b0 = p_e0 / p_ens(1)%moment
    p_t0 = p_e0 / c_kb 

! output.

    print *,'    >>> scaling..'
    print *,'      > energy scaling:     ',f_trimmed_(p_e0) 
    print *,'      > field scaling:      ',f_trimmed_(p_b0)
    print *,'      > temp. scaling:      ',f_trimmed_(p_t0)
    print *,'' 

! check if the field is given in relative magnitude.

    if (p_field_relative) then 
      p_field = p_field*p_b0 
    endif

    print *,'    >>> field..'
    print *,'      > magnetic field:     ',f_trimmed_(p_field) 
    print *,'' 

! create underlying lattice.

    i = 0
    do ix=1,p_nx 
      do iy=1,p_ny         
        i = i + 1
        rvec(1) = (dble(ix) - 0.5d0)*p_dx + (dble(iy) - 0.5d0)*p_dy*cos(p_angle) 
        rvec(2) = (dble(iy) - 0.5d0)*p_dy*sin(p_angle)
        p_ens(i)%xyz = [ rvec(1), rvec(2), 0.d0]
      enddo 
    enddo

! create disorder for each np.

    do i=1,c_p
      sigx = random_gauss(0.d0,p_dx*p_dsig)
      sigy = random_gauss(0.d0,p_dy*p_dsig)
      t = random_uniform()*2.d0*c_pI
      
      rvec(1) = sigx*cos(t)
      rvec(2) = sigy*sin(t)

      p_ens(i)%xyz(1:2) = p_ens(i)%xyz(1:2) + rvec
      p_ens(i)%xyz(3) = 0.d0
    enddo

! relaxe particles such that there is no overlap and all particles are within 
! unit cell.

    allocate(xgrad(2*c_p))
    do i=1,10000
      xgrad = 0.d0 
      overlap = .false.

! overlap between nps.

      do j=1,c_p 
        do k=1,c_p 
          if (j .eq. k) then 
            cycle 
          endif 

          dvec = p_ens(k)%xyz(1:2) - p_ens(j)%xyz(1:2) 
          dabs = norm2(dvec)

          if (dabs .lt. 2.d0*p_radius) then 
            overlap = .true.
            xgrad(2*j-1:2*j) = xgrad(2*j-1:2*j) - dvec
          endif 
        enddo 
      enddo

! unit cell boundaries.

      u = [ dx, 0.d0 ]
      v = [ cos(p_angle)*dy, sin(p_angle)*dy ]
      hu = (u(1)*v(2) - u(2)*v(1)) / norm2(u)
      hv = (u(1)*v(2) - u(2)*v(1)) / norm2(v)
      do j=1,c_p
        s = (p_ens(j)%xyz(1)*v(2) - p_ens(j)%xyz(2)*v(1)) / (u(1)*v(2) - u(2)*v(1))
        t = (u(1)*p_ens(j)%xyz(2) - u(2)*p_ens(j)%xyz(1)) / (u(1)*v(2) - u(2)*v(1))

        xvec(1) = s*hu
        xvec(2) = (1.d0 - s)*hu
        xvec(3) = t*hv 
        xvec(4) = (1.d0 - t)*hv

        if (xvec(1) .lt. p_radius) then 
          xgrad(2*j-1) = xgrad(2*j-1) - (p_radius - xvec(1))
          overlap = .true.
        elseif (xvec(2) .lt. p_radius) then  
          xgrad(2*j-1) = xgrad(2*j-1) + (p_radius - xvec(2))
          overlap = .true.
        elseif (xvec(3) .lt. p_radius) then  
          xgrad(2*j) = xgrad(2*j) - (p_radius - xvec(3))
          overlap = .true.
        elseif (xvec(4) .lt. p_radius) then  
          xgrad(2*j) = xgrad(2*j) + (p_radius - xvec(4))
          overlap = .true.
        endif
      enddo

      if (overlap) then 
        do j=1,c_p 
          p_ens(j)%xyz(1:2) = p_ens(j)%xyz(1:2) - 1.d-2*xgrad(2*j-1:2*j)
        enddo
      else 
        exit 
      endif
    enddo
    deallocate(xgrad)

! we calculate the interaction matrices..

    print *,''
    print *,'    > periodic boundaries..'
    print *,''

! calculate center of unit cell:

    cpos = (u + v)/2.d0
    maxdist = dble(p_npbcx)*min(norm2(u+v), norm2(u-v))
    
! calculate the interactions:

    allocate(xx(c_p,c_p), yy(c_p,c_p),xy(c_p,c_p))
    xx = 0.d0 
    xy = 0.d0 
    yy = 0.d0
    do ibx=-p_npbcx,p_npbcx
      do iby=-p_npbcy,p_npbcy
        cvec(1) = dble(ibx)*dx + dble(iby)*dy*cos(p_angle)
        cvec(2) = dble(iby)*dy*sin(p_angle)
        do i=1,c_p
          do j=1,c_p 
            if (norm2(p_ens(j)%xyz(1:2) + cvec - cpos) .gt. maxdist) then
              cycle 
            endif
            rvec = p_ens(i)%xyz(1:2) - p_ens(j)%xyz(1:2) - cvec
            rabs = norm2(rvec)
            rabs5 = rabs**5

            if ((ibx .eq. 0) .and. (iby .eq. 0)) then
              if (i .eq. j) then
                cycle 
              endif
              xx(i,j) = xx(i,j) + rvec(1)*rvec(1) / rabs5
              xy(i,j) = xy(i,j) + rvec(1)*rvec(2) / rabs5
              yy(i,j) = yy(i,j) + rvec(2)*rvec(2) / rabs5 
            else 
              xx(i,j) = xx(i,j) + rvec(1)*rvec(1) / rabs5
              xy(i,j) = xy(i,j) + rvec(1)*rvec(2) / rabs5
              yy(i,j) = yy(i,j) + rvec(2)*rvec(2) / rabs5 
            endif 
          enddo
        enddo
      enddo
    enddo 

! output:
    
    open(unit=11,file='ensemble.data',action='write',status='replace')
    do i=1,c_p 
      write(11,*) p_ens(i)%xyz, p_ens(i)%radius, p_ens(i)%moment
    enddo 
    close(11)

    return
  end subroutine dpls1d_init

!...............................................................................
! deinitialization.

  subroutine dpls1d_deinit()
    implicit none

    deallocate(p_ens)
    deallocate(xx)
    deallocate(xy)
    deallocate(yy)

    return 
  end subroutine dpls1d_deinit

!...............................................................................
! energy and gradient of input configuration x.

  subroutine dpls1d_potential(x, e, g)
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
      e = e + c_mu0/(8.d0*c_pi) * dot_product(si,term)
      g(i) = c_mu0/(4.d0*c_pi) * dot_product(di,term)
    enddo

! calculate zeeman energy and gradient.

    do i=1,c_p
      si = p_ens(i)%moment * [ cosx(i), sinx(i), 0.d0 ]
      di = p_ens(i)%moment * [-sinx(i), cosx(i), 0.d0 ]

      e = e - dot_product(si,p_field)
      g(i) = g(i) - dot_product(di,p_field)
    enddo

    return 
  end subroutine dpls1d_potential

!...............................................................................
! calculate hessian matrix of input configuration x.
  
  subroutine dpls1d_hessian(x,h)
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
        h(i,j) = h(i,j) + c_mu0/(4.d0*c_pi) * dot_product(di,oterm)

! diagonal terms:

        dterm(1) = dterm(1) + yy(i,j)*sj(1) - 2.d0*xx(i,j)*sj(1) - 3.d0*xy(i,j)*sj(2)
        dterm(2) = dterm(2) + xx(i,j)*sj(2) - 2.d0*yy(i,j)*sj(2) - 3.d0*xy(i,j)*sj(1)
        dterm(3) = 0.d0
      enddo

      h(i,i) = h(i,i) + c_mu0/(4.d0*c_pi) * dot_product(ti,dterm)
    enddo

! calculate hessian of zeeman interaction;

    do i=1,c_n
      ti = p_ens(i)%moment * [ -cosx(i), -sinx(i), 0.d0 ] 
      
      h(i,i) = h(i,i) - dot_product(ti,p_field)
    enddo

    return
  end subroutine dpls1d_hessian

!...............................................................................
! rescaling of the vector x into the interval [0,2pi];

  function dpls1d_rescale(x)
    implicit none
    double precision, intent(in) :: x(c_n)
    double precision :: dpls1d_rescale(c_n)
    integer :: i

    do i=1,c_n 
      dpls1d_rescale(i) = f_res_polar(x(i))
    enddo

    return 
  end function dpls1d_rescale

!...............................................................................
! create random magnetic configuration:

  function dpls1d_random()
    implicit none
    double precision :: dpls1d_random(c_p) 
    integer :: i

    do i=1,c_p
      dpls1d_random(i) = random_uniform()*c_pi*2.d0
    enddo

    return 
  end function dpls1d_random

!...............................................................................
! calculate distance between vectors.

  function dpls1d_distance(x,y)
    implicit none 
    double precision, intent(in) :: x(c_p), y(c_p)
    double precision :: dpls1d_distance

    dpls1d_distance = f_dist_polar(x, y)

    return 
  end function dpls1d_distance

!...............................................................................
! find state having the opposite magnetization of x.

  function dpls1d_reversal(x) 
    implicit none 
    double precision, intent(in) :: x(c_n)
    double precision :: dpls1d_reversal(c_n)

    dpls1d_reversal = x + c_pi
    dpls1d_reversal = dpls1d_rescale(dpls1d_reversal)

    return 
  end function dpls1d_reversal

!...............................................................................
! vibrational entropy of magnetic configuration x:

  subroutine dpls1d_entropy(x,s,nev,zev)
    implicit none 
    double precision, intent(in) :: x(c_n) 
    double precision, intent(out) :: s 
    integer, intent(out) :: nev, zev
    double precision :: h(c_n,c_n), evec(c_n,c_n), eval(c_n)
    integer :: i, nzero

    call dpls1d_hessian(x,h)
    call f_dsyev(h,evec,eval)

    nev = 0
    zev = 0
    s = 0.d0
    nzero = 0
    do i=1,c_n
      if (abs(eval(i)) .lt. 1.d-5) then
        nzero = nzero + 1 
        zev = zev + 1
      elseif (eval(i) .lt. -1.d-5) then
        nev = nev + 1 
      else 
        s = s + log(eval(i))
      endif 
    enddo

    return 
  end subroutine dpls1d_entropy

!...............................................................................

  function dpls1d_moment(x)
    implicit none 
    double precision, intent(in) :: x(c_n)
    double precision :: dpls1d_moment(3)
    integer :: i 

    dpls1d_moment = 0.d0
    do i=1,c_n
      dpls1d_moment = dpls1d_moment + [ cos(x(i)), sin(x(i)), 0.d0]
    enddo 
    dpls1d_moment = dpls1d_moment/dble(c_n)

    return 
  end function dpls1d_moment

!...............................................................................

  subroutine dpls1d_ensemble(ensemble)
    implicit none 
    type(t_np) :: ensemble(c_p)
    integer :: i

    do i=1,c_n
      ensemble(i) = p_ens(i)
    enddo 

    return 
  end subroutine dpls1d_ensemble

!...............................................................................

  subroutine dpls1d_setfield(field)
    implicit none 
    double precision :: field(3) 

    p_field = field 

    return 
  end subroutine dpls1d_setfield

!...............................................................................

  function dpls1d_getfield()
    implicit none 
    double precision :: dpls1d_getfield(3)

    dpls1d_getfield = p_field 

    return 
  end function dpls1d_getfield 

!...............................................................................
! read parameters:

  subroutine dpls1d_readparms()
    implicit none 
    integer   :: info

! unit cell parameters.

    call f_read_('unitcell_nx','params.dat',p_nx,info)
    call f_read_('unitcell_ny','params.dat',p_ny,info)

    call f_read_('unitcell_npbcx','params.dat',p_npbcx,info)
    call f_read_('unitcell_npbcy','params.dat',p_npbcy,info)

! lattice parameters.

    call f_read_('lattice_dx','params.dat',p_dx,info)
    call f_read_('lattice_dy','params.dat',p_dy,info)
    call f_read_('lattice_angle','params.dat',p_angle,info)

    p_angle = p_angle / 180.d0 * c_pi
    call f_read_('lattice_sigma','params.dat',p_dsig,info)

! particle parameters.

    call f_read_('particle_radius','params.dat',p_radius,info)
    call f_read_('particle_sigma','params.dat',p_rsig,info)
    call f_read_('particle_magnet','params.dat',p_mag,info)

! magnetic field parameters.

    p_field = 0.d0
    call f_read_('magnetic_field','params.dat',p_field,info)
    call f_read_('magnetic_field_rel','params.dat',p_field_relative,info)

! define some parameters.

    c_p = p_nx * p_ny
    c_n = c_p 

! allocate memore.

    allocate(p_ens(c_p))

    return 
  end subroutine dpls1d_readparms 

!...............................................................................

end module dpls1d
