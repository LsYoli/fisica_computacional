! ============================================================
! Módulo:    campo
! Propósito: campo eléctrico E = -grad V a partir del potencial
!            en la malla, y flujo de E por un contorno rectangular
!            (ley de Gauss). Para usar desde Python con F2PY.
! ============================================================
module campo
  use integracion, only: trapecio
  implicit none
contains

  ! gradiente: E = -grad V
  ! Nodos interiores: diferencia central, error O(h^2) (Taller 7).
  ! Borde de la malla: diferencia adelantada o atrasada, O(h).
  ! Entradas: v(nx,ny), potencial; h, paso de la malla
  ! Salidas:  ex(nx,ny), ey(nx,ny), componentes del campo
  subroutine gradiente(nx, ny, v, h, ex, ey)
    integer, intent(in)  :: nx, ny
    real(8), intent(in)  :: v(nx,ny), h
    real(8), intent(out) :: ex(nx,ny), ey(nx,ny)
    ex(2:nx-1,:) = -(v(3:nx,:) - v(1:nx-2,:))/(2.0d0*h)
    ex(1,:)      = -(v(2,:) - v(1,:))/h
    ex(nx,:)     = -(v(nx,:) - v(nx-1,:))/h
    ey(:,2:ny-1) = -(v(:,3:ny) - v(:,1:ny-2))/(2.0d0*h)
    ey(:,1)      = -(v(:,2) - v(:,1))/h
    ey(:,ny)     = -(v(:,ny) - v(:,ny-1))/h
  end subroutine gradiente

  ! flujo_contorno: integral de E.n dl sobre el rectángulo de nodos con
  ! esquinas (i1,j1) abajo a la izquierda e (i2,j2) arriba a la derecha.
  ! n es la normal hacia afuera; cada lado se integra con el trapecio.
  ! La carga encerrada por unidad de longitud es eps0*flujo.
  ! El rectángulo debe quedar dentro de la malla y no pasar por una
  ! placa: allí la diferencia central mezcla el campo de las dos caras.
  subroutine flujo_contorno(nx, ny, v, h, i1, i2, j1, j2, flujo)
    integer, intent(in)  :: nx, ny, i1, i2, j1, j2
    real(8), intent(in)  :: v(nx,ny), h
    real(8), intent(out) :: flujo
    real(8), allocatable :: ex(:,:), ey(:,:)
    real(8) :: s

    allocate(ex(nx,ny), ey(nx,ny))
    call gradiente(nx, ny, v, h, ex, ey)
    flujo = 0.0d0
    call trapecio(i2-i1+1, -ey(i1:i2, j1), h, s)   ! lado inferior, n = -y
    flujo = flujo + s
    call trapecio(i2-i1+1,  ey(i1:i2, j2), h, s)   ! lado superior, n = +y
    flujo = flujo + s
    call trapecio(j2-j1+1, -ex(i1, j1:j2), h, s)   ! lado izquierdo, n = -x
    flujo = flujo + s
    call trapecio(j2-j1+1,  ex(i2, j1:j2), h, s)   ! lado derecho, n = +x
    flujo = flujo + s
    deallocate(ex, ey)
  end subroutine flujo_contorno

end module campo
