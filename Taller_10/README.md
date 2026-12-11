# Taller 10 — Librería de Fourier en Fortran y fenómeno de Gibbs

Física Computacional (106018C) · Semana 10 · Fortran y Python

DFT matricial escrita en Fortran, usada desde Python con F2PY, y aplicada a un filtro pasa-bajos para medir el fenómeno de Gibbs en una función caja.

## Contenido

```
Taller_10/
├── README.md
└── taller_fourier/
    ├── modulo_fourier.f90   # módulo fourier: matriz_dft, dft, idft
    └── Taller10.ipynb       # actividades 1 a 4, respuestas y verificación
```

## Librería (`modulo_fourier.f90`)

| Subrutina | Qué hace |
|---|---|
| `matriz_dft(n)` | Matriz de Fourier $W_{jk}=e^{-2\pi i (j-1)(k-1)/n}$ |
| `dft(x)` | Transformada directa, $X = W x$ |
| `idft(xf)` | Transformada inversa, $x = W^H X / n$ |

- `W` es `allocatable` dentro de `dft` e `idft` (con n = 1024 ocupa 16 MiB).
- El ángulo usa `mod((j-1)*(k-1), n)` para que el error de redondeo no crezca con n.
- Todo en `complex(8)` y `real(8)`.

## Cómo ejecutarlo

1. Abrir `Taller10.ipynb` en Colab y ejecutar la celda de preparación.
2. Ejecutar la celda que crea la carpeta `taller_fourier` y la deja como carpeta de trabajo.
3. Compilar la librería:
   ```
   python -m numpy.f2py -c modulo_fourier.f90 -m fou
   ```
4. Reiniciar el entorno y ejecutar de nuevo la celda de preparación y la de la carpeta.
5. Ejecutar las actividades y, al final, la celda de verificación.

## Resultados

- La DFT coincide con `np.fft.fft` (error ~1e-15) y `W W^H = N I` con error ~1e-14.
- El espectro de la caja (N = 1024, L = 400) coincide con la fórmula analítica, error ~1e-13.
- Filtro pasa-bajos con K = 8, 16, 32 y 64: la reconstrucción es real (parte imaginaria ~1e-16).
- Gibbs: el sobrepaso se mantiene entre 8 % y 9 % al subir K y se acerca al 8.95 % de la serie de Fourier. Lo que cambia es la distancia del máximo al salto, que baja de 64.5 a 8.5 muestras, y el error cuadrático medio, que se divide por ~√2 al duplicar K.
- Verificación: 3 de 3 PASS.
