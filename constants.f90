! constants.f90 - chara - david gallina 
!...............................................................................
! module contains all global constants and variables that are used in the chara 
! code. morover, a number of type structures is defined.
!
! update: 11/08/25
! removed material stuff because it is not very useful.
!...............................................................................

module constants
  implicit none 

! mathematical constants.

  double precision, parameter :: c_pi = 3.1415926535897932d0    ! pi 
  double precision, parameter :: c_exp = 2.7182818284590452d0   ! euler 

! physical constants.

  double precision, parameter :: c_mu0 = 201335.4520789104d0    ! [nm3*mT/meV]
  double precision, parameter :: c_mub = 5.7883818012d-5        ! [meV/mT]
  double precision, parameter :: c_kb = 8.617333262d-2          ! [eV/K]
  double precision, parameter :: c_gamma = 1.760859644d-1       ! [rad/mT*µs]
  double precision, parameter :: c_m = 2.89884d0                ! [meV/mT]

! global variables.

  integer :: c_p                                                ! # particles
  integer :: c_n                                                ! # dimensions
  integer :: c_seed                                             ! rng seed

! potential variables.

  character(len=15) :: c_pot                                    ! potential
  logical :: dpls1d_log                                         ! selector
  logical :: dpls2d_log                                         ! selector
  logical :: open1d_log                                         ! selector

! nanoparticle type.

  type t_np
    double precision, dimension(3) :: xyz                       ! position [nm]
    double precision :: radius                                  ! radius [nm]
    double precision :: height                                  ! height [nm]
    double precision :: volume                                  ! volume [nm^3]
    double precision :: moment                                  ! moment 
  end type t_np

! local minima type.

  type t_lm
    double precision, allocatable :: x(:)                       ! configuration 
    double precision :: m(3)                                    ! moment
    double precision :: e                                       ! energy
    double precision :: s                                       ! vib. entropy
    integer :: pos
  end type t_lm 

! transition state type.

  type t_ts  
    double precision, allocatable :: x(:)                       ! configuration
    double precision :: e                                       ! energy
    double precision :: s                                       ! vib. entropy
    integer :: iloc(2)                                          ! adj. minima
    integer :: pos
  end type t_ts

end module constants                                                            