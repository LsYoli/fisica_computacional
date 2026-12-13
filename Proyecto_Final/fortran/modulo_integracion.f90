! ============================================================
! Módulo:    integracion
! Propósito: reglas compuestas del trapecio y de Simpson para
!            usar desde Python con F2PY.
! ============================================================
module integracion
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
contains

  ! trapecio: regla compuesta del trapecio
  ! Entradas: n, número de puntos; y(n), valores de la función; h, paso
  ! Salida:   s, integral (NaN si n < 2)
  subroutine trapecio(n, y, h, s)
    integer, intent(in)  :: n
    real(8), intent(in)  :: y(n), h
    real(8), intent(out) :: s
    if (n < 2) then
       s = ieee_value(s, ieee_quiet_nan)
    else
       s = h*(0.5d0*(y(1) + y(n)) + sum(y(2:n-1)))
    end if
  end subroutine trapecio

  ! simpson: regla compuesta de Simpson (n impar, n >= 3)
  ! Entradas: n, número de puntos; y(n), valores de la función; h, paso
  ! Salida:   s, integral (NaN si n es par o n < 3)
  subroutine simpson(n, y, h, s)
    integer, intent(in)  :: n
    real(8), intent(in)  :: y(n), h
    real(8), intent(out) :: s
    if (n < 3 .or. mod(n, 2) == 0) then
       s = ieee_value(s, ieee_quiet_nan)
    else
       s = h/3.0d0*(y(1) + y(n) + 4.0d0*sum(y(2:n-1:2)) + 2.0d0*sum(y(3:n-2:2)))
    end if
  end subroutine simpson

end module integracion
