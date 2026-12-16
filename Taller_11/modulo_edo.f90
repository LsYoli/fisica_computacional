! ============================================================
! Modulo:    edo   (Taller 11)
! Proposito: resolver la caida con arrastre cuadratico
!            dv/dt = g (1 - v^2/vt^2) con Euler, RK2 y RK4.
! Libreria:  python -m numpy.f2py -c modulo_edo.f90 -m edof
! ============================================================
module edo
  implicit none
  real(8), parameter :: g  = 9.81d0    ! gravedad [m/s^2]
  real(8), parameter :: vt = 50.0d0    ! velocidad terminal [m/s]
contains

  ! f: aceleracion del paracaidista, dv/dt = f(t, v).
  ! t no aparece en la formula, pero se recibe para mantener la forma general f(t, v).
  function f(t, v) result(acel)
    real(8), intent(in) :: t, v
    real(8) :: acel
    acel = g*(1.0d0 - (v/vt)**2)       ! peso menos arrastre, por unidad de masa
  end function f

  ! paso: avanza un paso h desde (t, v).
  ! metodo = 1 Euler, 2 RK2 (punto medio), 3 RK4
  function paso(metodo, t, v, h) result(v_nuevo)
    integer, intent(in) :: metodo
    real(8), intent(in) :: t, v, h
    real(8) :: v_nuevo
    real(8) :: k1, k2, k3, k4          ! pendientes de cada etapa

    k1 = f(t, v)                       ! pendiente al inicio, comun a los tres

    select case (metodo)
    case (1)                           ! Euler: solo la pendiente inicial
       v_nuevo = v + h*k1
    case (2)                           ! RK2: usa la pendiente del punto medio
       k2 = f(t + h/2, v + h/2*k1)
       v_nuevo = v + h*k2
    case default                       ! RK4: promedio ponderado tipo Simpson
       k2 = f(t + h/2, v + h/2*k1)     ! punto medio estimado con k1
       k3 = f(t + h/2, v + h/2*k2)     ! punto medio estimado con k2
       k4 = f(t + h,   v + h*k3)       ! final del paso estimado con k3
       v_nuevo = v + h/6*(k1 + 2*k2 + 2*k3 + k4)
    end select
  end function paso

  ! resolver: aplica n pasos desde t = 0 con v(0) = v0.
  ! Devuelve los n + 1 instantes y velocidades.
  subroutine resolver(metodo, h, n, v0, t, v)
    integer, intent(in)  :: metodo, n
    real(8), intent(in)  :: h, v0
    real(8), intent(out) :: t(n+1), v(n+1)
    integer :: i

    t(1) = 0.0d0
    v(1) = v0                          ! condicion inicial
    do i = 1, n
       v(i+1) = paso(metodo, t(i), v(i), h)
       t(i+1) = i*h                    ! i*h evita acumular redondeo al sumar h
    end do
  end subroutine resolver

end module edo
