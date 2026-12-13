! ============================================================
! Módulo:    relajacion
! Propósito: resolver la ecuación de Laplace en una malla cuadrada
!            (paso h igual en x y en y) por Jacobi, Gauss-Seidel
!            y SOR, para usar desde Python con F2PY.
!
! Entradas comunes:
!   v0(nx,ny)   potencial inicial, con la frontera y los electrodos
!   fijo(nx,ny) 1 si el nodo tiene potencial fijo (placa), 0 si no.
!               El borde de la malla siempre es fijo.
!   tol         se detiene cuando el mayor |V_nuevo - V_viejo| de un
!               barrido es menor que tol
!   maxit       tope de barridos, para no quedar en un ciclo infinito
! Salidas comunes:
!   v           potencial final
!   iter        barridos realizados
!   cambio      mayor cambio del último barrido (si cambio >= tol,
!               no convergió)
! ============================================================
module relajacion
  implicit none
contains

  ! jacobi: cada valor nuevo usa solo valores del barrido anterior,
  ! por eso se guarda una copia del potencial (vieja).
  subroutine jacobi(nx, ny, v0, fijo, tol, maxit, v, iter, cambio)
    integer, intent(in)  :: nx, ny, maxit
    real(8), intent(in)  :: v0(nx,ny), tol
    integer, intent(in)  :: fijo(nx,ny)
    real(8), intent(out) :: v(nx,ny)
    integer, intent(out) :: iter
    real(8), intent(out) :: cambio
    real(8), allocatable :: vieja(:,:)
    integer :: i, j

    allocate(vieja(nx,ny))
    v = v0
    iter = 0
    cambio = huge(1.0d0)
    do while (cambio >= tol .and. iter < maxit)
       vieja = v
       cambio = 0.0d0
       do j = 2, ny-1            ! j por fuera: Fortran guarda los arreglos por columnas
          do i = 2, nx-1
             if (fijo(i,j) == 1) cycle
             v(i,j) = 0.25d0*(vieja(i+1,j) + vieja(i-1,j) + vieja(i,j+1) + vieja(i,j-1))
             cambio = max(cambio, abs(v(i,j) - vieja(i,j)))
          end do
       end do
       iter = iter + 1
    end do
    deallocate(vieja)
  end subroutine jacobi

  ! gauss_seidel: un solo arreglo. Al calcular (i,j), los vecinos
  ! (i-1,j) y (i,j-1) ya tienen el valor de este barrido.
  subroutine gauss_seidel(nx, ny, v0, fijo, tol, maxit, v, iter, cambio)
    integer, intent(in)  :: nx, ny, maxit
    real(8), intent(in)  :: v0(nx,ny), tol
    integer, intent(in)  :: fijo(nx,ny)
    real(8), intent(out) :: v(nx,ny)
    integer, intent(out) :: iter
    real(8), intent(out) :: cambio
    real(8) :: nuevo
    integer :: i, j

    v = v0
    iter = 0
    cambio = huge(1.0d0)
    do while (cambio >= tol .and. iter < maxit)
       cambio = 0.0d0
       do j = 2, ny-1
          do i = 2, nx-1
             if (fijo(i,j) == 1) cycle
             nuevo = 0.25d0*(v(i+1,j) + v(i-1,j) + v(i,j+1) + v(i,j-1))
             cambio = max(cambio, abs(nuevo - v(i,j)))
             v(i,j) = nuevo
          end do
       end do
       iter = iter + 1
    end do
  end subroutine gauss_seidel

  ! sor: como Gauss-Seidel, pero la corrección se multiplica por
  ! omega (1 < omega < 2). Con omega = 1 es Gauss-Seidel.
  subroutine sor(nx, ny, v0, fijo, omega, tol, maxit, v, iter, cambio)
    integer, intent(in)  :: nx, ny, maxit
    real(8), intent(in)  :: v0(nx,ny), omega, tol
    integer, intent(in)  :: fijo(nx,ny)
    real(8), intent(out) :: v(nx,ny)
    integer, intent(out) :: iter
    real(8), intent(out) :: cambio
    real(8) :: gs, delta
    integer :: i, j

    v = v0
    iter = 0
    cambio = huge(1.0d0)
    do while (cambio >= tol .and. iter < maxit)
       cambio = 0.0d0
       do j = 2, ny-1
          do i = 2, nx-1
             if (fijo(i,j) == 1) cycle
             gs = 0.25d0*(v(i+1,j) + v(i-1,j) + v(i,j+1) + v(i,j-1))
             delta = omega*(gs - v(i,j))
             v(i,j) = v(i,j) + delta
             cambio = max(cambio, abs(delta))
          end do
       end do
       iter = iter + 1
    end do
  end subroutine sor

end module relajacion
