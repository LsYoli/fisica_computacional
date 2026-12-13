# Proyecto 4 — Potencial electrostático por relajación: del problema ideal al capacitor real

Física Computacional (106018C) · Universidad del Valle · 2026-II · Fortran y Python
Autores: Luis Arenas(2520955) y Angie Nazate (2422480)

Se resuelve la ecuación de Laplace en 2D con Jacobi, Gauss–Seidel y SOR. El núcleo está en Fortran
y se usa desde Python con F2PY,. El código se valida contra la serie
analítica de un problema de prueba y después se aplica a un capacitor de placas finitas dentro de una
caja a tierra: se calcula el campo, la carga por la ley de Gauss y la capacitancia por unidad de
longitud para d/w = 0.05, 0.1, 0.2 y 0.5, que se compara con el valor ideal ε0·w/d.

El proyecto tiene dos versiones con el mismo código y los mismos resultados:

- **Scripts** (esta carpeta): los módulos en `fortran/` y los programas en `Python/`, que se corren
  desde la terminal. Se describe abajo.
- **Notebook** (`notebook/`): todo en un solo archivo, para Colab o Jupyter. Ver `notebook/README.md`.

## Contenido

```
Proyecto_Final/
├── README.md
├── fortran/
│   ├── modulo_integracion.f90   # trapecio y Simpson (Taller 9, sin cambios)
│   ├── modulo_relajacion.f90    # Jacobi, Gauss-Seidel y SOR
│   └── modulo_campo.f90         # E = -grad V y flujo por un contorno (ley de Gauss)
├── Python/
│   ├── funciones.py             # funciones comunes: mallas, serie, omega óptimo, capacitor
│   ├── validacion.py            # actividades 1, 2 y 3 (problema de prueba)
│   ├── capacitor.py             # actividades 4 y 5 (capacitor real)
│   └── verificacion.py          # verificación final PASS/FAIL
├── datos/                       # resultados .dat (precisión completa, encabezado con columnas)
├── figuras/                     # figuras .png
└── notebook/
    ├── proyecto_Final.ipynb     # versión notebook
    └── README.md
```

## Librería `laplace`

Los tres módulos de `fortran/` se compilan juntos como la librería `laplace`:

| Módulo | Subrutina | Qué hace | Responsable |
|---|---|---|---|
| `relajacion` | `jacobi`, `gauss_seidel`, `sor` | Relajación con el mismo criterio de parada: el mayor cambio de un barrido menor que `tol`. Devuelven el potencial, las iteraciones y el último cambio. | Luis |
| `campo` | `gradiente` | E = −∇V con diferencias centrales en el interior (adelantada o atrasada en el borde). | Angie |
| `campo` | `flujo_contorno` | Flujo de E por un rectángulo de nodos (ley de Gauss), cada lado con el trapecio. | Angie |
| `integracion` | `trapecio`, `simpson` | Módulo del Taller 9| Taller 9 |

Desde Python se llaman como `laplace.relajacion.sor(v0, fijo, omega, tol, maxit)`. `v0` trae la
frontera y las placas, y `fijo` vale 1 en los nodos de potencial fijo.

## Cómo ejecutarlo

Requiere `gfortran` y Python 3 con NumPy y Matplotlib. Desde Python 3.12, F2PY compila con `meson`
y `ninja`.

**1. Instalación (una sola vez), desde `Proyecto_Final/`:**

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy matplotlib meson ninja
```

En cada terminal nueva hay que volver a activar el entorno con `source .venv/bin/activate`.

**2. Compilar la librería** (y cada vez que se cambie un `.f90`):

```bash
cd fortran
python -m numpy.f2py -c modulo_integracion.f90 modulo_relajacion.f90 modulo_campo.f90 -m laplace
cd ..
```

El orden importa: `integracion` va antes que `campo`, que la usa. Queda `fortran/laplace.*.so`.

**3. Ejecutar**, desde `Proyecto_Final/`:

```bash
python Python/validacion.py      # actividades 1 a 3
python Python/capacitor.py       # actividades 4 y 5
python Python/verificacion.py    # PASS/FAIL
```

| Programa | Salidas | Tiempo |
|---|---|---|
| `validacion.py` | `convergencia.dat`, `metodos.dat`, `barrido_omega.dat`, `validacion.png`, `barrido_omega.png` | ~25 s |
| `capacitor.py` | `capacitor.dat`, `campo_capacitor.png`, `capacitancia.png` | ~11 s |
| `verificacion.py` | solo pantalla | ~25 s |

Los parámetros (tolerancias, mallas, tamaño de la caja) están al inicio de `funciones.py` y dentro
de cada actividad.

Probado en Ubuntu con gfortran 15.2.0, Python 3.14, NumPy 2.5.5 y Matplotlib 3.11.2.

## Actividades

| Actividad | Qué hace |
|---|---|
| 1 | Firma de `sor` y los tres métodos en una malla de 41 × 21 |
| 2 | Error contra la serie (50 términos, en \|x\| ≤ b − a/4) para h = a/20, a/40, a/80 y a/160, con tol = 1e-11 |
| 3 | Iteraciones de Jacobi, Gauss–Seidel, SOR con ω = 1.9 y con ω óptimo (malla 161 × 81, tol = 1e-8), y barrido de ω |
| 4 | Equipotenciales y líneas de campo para d/w = 0.1 y 0.5 |
| 5 | Capacitancia por la ley de Gauss para los cuatro d/w |

Capacitor: caja cuadrada a tierra de lado 5w, placas de ancho w = 1 cm a ±0.5 V, paso
h = min(d/5, w/80) (mallas de 401 × 401, y 501 × 501 para d/w = 0.05) y SOR con el ω óptimo
(Press et al., sec. 19.5).

## Verificación

`Python/verificacion.py` resuelve cada caso desde cero e imprime PASS/FAIL:

1. Error contra la serie < 1e-4 V en la malla más fina y decreciente como h² (razones entre 3.5 y 4.5).
2. Jacobi, Gauss–Seidel y SOR convergen al mismo potencial (diferencia menor que 2·tol·ρJ/(1−ρJ)).
3. Placas anchas y cercanas: C′/C′ideal baja hacia 1 al reducir d/w de 0.2 a 0.025.
4. La carga no depende del contorno de Gauss (tres contornos distintos).

Resultado: 4 de 4 PASS.
