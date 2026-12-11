module fourier
    implicit none
    real(8), parameter :: pi = 3.141592653589793d0
contains

    subroutine matriz_dft(n, w)
        ! Matriz de Fourier: W(j,k) = exp(-2 pi i (j-1)(k-1)/n)
        integer, intent(in) :: n
        complex(8), intent(out) :: w(n, n)
        integer :: j, k
        real(8) :: angulo

        do k = 1, n
            do j = 1, n
                ! mod deja el angulo en [0, 2 pi) y evita errores de redondeo grandes
                angulo = -2.0d0*pi*mod((j - 1)*(k - 1), n)/n
                w(j, k) = cmplx(cos(angulo), sin(angulo), kind=8)
            end do
        end do
    end subroutine matriz_dft

    subroutine dft(n, x, xf)
        ! Transformada directa: xf = W x
        integer, intent(in) :: n
        complex(8), intent(in) :: x(n)
        complex(8), intent(out) :: xf(n)
        complex(8), allocatable :: w(:, :)

        allocate(w(n, n))
        call matriz_dft(n, w)
        xf = matmul(w, x)
        deallocate(w)
    end subroutine dft

    subroutine idft(n, xf, x)
        ! Transformada inversa: x = W^H xf / n
        integer, intent(in) :: n
        complex(8), intent(in) :: xf(n)
        complex(8), intent(out) :: x(n)
        complex(8), allocatable :: w(:, :)

        allocate(w(n, n))
        call matriz_dft(n, w)
        x = matmul(conjg(transpose(w)), xf)/real(n, 8)
        deallocate(w)
    end subroutine idft

end module fourier
