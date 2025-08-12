! potential.f90. 
! WRAITH - david gallina - gallina@uni-kassel.de - last update: 06/12/23.
!...............................................................................
! this module acts as an interface between the various optimization routines and 
! the different implemented potentials. 
!...............................................................................

module potential
  use constants 
  use functions
  use dpls1d
  use open1d
  implicit none

contains

!...............................................................................
! initialization routines of each implemented potential.

  subroutine potential_init()
    implicit none

    if (dpls1d_log) then 
      call dpls1d_init()
    elseif (open1d_log) then
      call open1d_init()
    endif

    return
  end subroutine potential_init

!...............................................................................
! deinitialization routines of each implemented potential.

  subroutine potential_deinit()
    implicit none

    if (dpls1d_log) then
      call dpls1d_deinit()
    elseif (open1d_log) then
      call open1d_deinit()
    endif

    return
  end subroutine potential_deinit

!...............................................................................
! routine to calculate the potential energy and the associated gradient.

  subroutine potential_(x, e, g)
    implicit none
    double precision, intent(in) :: x(c_n)
    double precision, intent(out) :: e, g(c_n)

    if (dpls1d_log) then
      call dpls1d_potential(x,e,g)
    elseif (open1d_log) then
      call open1d_potential(x,e,g)
    endif

    return
  end subroutine potential_

!...............................................................................
! routine to calculate the hessian matrix.

  subroutine hessian_(x,h)
    implicit none
    double precision, intent(in) :: x(c_n)
    double precision, intent(out) :: h(c_n,c_n)

    if (dpls1d_log) then 
      call dpls1d_hessian(x,h)
    elseif (open1d_log) then 
      call open1d_hessian(x,h)
    endif

    return
  end subroutine hessian_

!...............................................................................
! function to rescale a configuration back into its defined interval.

  function potential_rescale(x)
    implicit none
    double precision, intent(in) :: x(c_n)
    double precision :: potential_rescale(c_n)
    
    if (dpls1d_log) then 
      potential_rescale = dpls1d_rescale(x)
    elseif (open1d_log) then 
      potential_rescale = open1d_rescale(x)
    endif

    return
  end function potential_rescale

!...............................................................................
! function to calculate the distance between two configurations.

  function potential_distance(x, y)
    implicit none
    double precision, intent(in) :: x(c_n), y(c_n)
    double precision :: potential_distance

    potential_distance = 0.d0
    if (dpls1d_log) then 
      potential_distance = dpls1d_distance(x, y)
    elseif (open1d_log) then 
      potential_distance = open1d_distance(x, y)
    endif

    return
  end function potential_distance

!...............................................................................
! function to create a random configuration.

  function potential_random()
    implicit none
    double precision :: potential_random(c_n)

    if (dpls1d_log) then 
      potential_random = dpls1d_random()
    elseif (open1d_log) then 
      potential_random = open1d_random()
    endif

    return
  end function potential_random

!...............................................................................
! routine to calculate the logarithm of the vibrational entropy.

  subroutine potential_entropy(x, s, nev, zev)
    implicit none
    double precision, intent(in) :: x(c_n)
    double precision, intent(out) :: s
    integer, intent(out) :: nev, zev

    if (dpls1d_log) then 
      call dpls1d_entropy(x, s, nev, zev)
    elseif (open1d_log) then 
      call open1d_entropy(x, s, nev, zev)
    endif

    return
  end subroutine potential_entropy

!...............................................................................
! function to create the time-inverted configuration of an input configuration.

  function potential_reversal(x)
    implicit none 
    double precision, intent(in) :: x(c_n)
    double precision :: potential_reversal(c_n)

    if (dpls1d_log) then 
      potential_reversal = dpls1d_reversal(x)
    elseif (open1d_log) then 
      potential_reversal = open1d_reversal(x)
    endif

    return 
  end function potential_reversal

!...............................................................................
! function to calculate the magnetic moment of a configuration.

  function potential_moment(x)
    implicit none 
    double precision, intent(in) :: x(c_n)
    double precision :: potential_moment(3)

    if (dpls1d_log) then 
      potential_moment = dpls1d_moment(x)
    elseif (open1d_log) then 
      potential_moment = open1d_moment(x)
    endif 

    return 
  end function potential_moment 

!...............................................................................
! function to get ensemble information.

  subroutine potential_ensemble(ensemble)
    implicit none 
    type(t_np), intent(out) :: ensemble(c_n)

    if (dpls1d_log) then 
      call dpls1d_ensemble(ensemble)
    elseif (open1d_log) then 
      call open1d_ensemble(ensemble)
    endif 

    return 
  end subroutine potential_ensemble 

!...............................................................................
! set field subroutine.

  subroutine potential_setfield(field)
    implicit none 
    double precision, intent(in) :: field(3)

    if (dpls1d_log) then 
      call dpls1d_setfield(field)
    elseif (open1d_log) then 
      call open1d_setfield(field)
    endif 

    return 
  end subroutine potential_setfield

!...............................................................................
! function to get ensemble information.

  function potential_getfield()
    implicit none 
    double precision :: potential_getfield(3)

    if (dpls1d_log) then 
      potential_getfield = dpls1d_getfield()
    elseif (open1d_log) then 
      potential_getfield = open1d_getfield()
    endif 

    return 
  end function potential_getfield 

!...............................................................................

end module potential
