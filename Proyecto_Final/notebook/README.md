# Proyecto_Final — versión notebook

Física Computacional (106018C) · Universidad del Valle · 2026-II
Autores: Luis Arenas (2520955) y Angie Nazate (2422480)

`proyecto_Final.ipynb` tiene todo el proyecto en un solo archivo:
escribe los módulos de Fortran con `%%writefile`, los compila con F2PY como la librería `laplace`,
ejecuta las cinco actividades y termina con la verificación PASS/FAIL. No necesita ningún otro
archivo del repositorio.

El código y los resultados son los mismos de la versión por scripts (`../fortran` y `../Python`);
la descripción de los métodos, los resultados y la verificación está en el `README.md` de
`Proyecto_Final/`.

## Contenido del notebook

| Sección | Qué tiene |
|---|---|
| Preparación | Bibliotecas, colores e instalación de `meson` y `ninja` |
| A. Enunciado | Modelo, problema de prueba, capacitor y pregunta central |
| B. Parte Fortran | Carpeta de trabajo, los tres módulos (`integracion`, `relajacion`, `campo`) y la compilación |
| C. Parte Python | Funciones comunes y actividades 1 a 5 |
| D. Verificación | Cuatro casos PASS/FAIL |

## Cómo ejecutarlo

Requiere `gfortran` y Python 3 con NumPy, Matplotlib y Jupyter. La primera celda instala `meson` y
`ninja` con `pip`, que F2PY necesita desde Python 3.12.

**En Google Colab:** *Archivo → Subir notebook*, elegir `proyecto_Final.ipynb` y *Entorno de ejecución →
Ejecutar todas*.

**En un computador propio:**

```bash
pip install numpy matplotlib meson ninja notebook
jupyter notebook proyecto_Final.ipynb
```

y ejecutar *Run All*. Tarda alrededor de un minuto.

Al correr, el notebook crea junto a él tres carpetas:

- `fortran/`: los módulos `.f90` y la librería compilada;
- `datos/`: `convergencia.dat`, `metodos.dat`, `barrido_omega.dat` y `capacitor.dat`;
- `figuras/`: `validacion.png`, `barrido_omega.png`, `campo_capacitor.png` y `capacitancia.png`.

Si se cambia un módulo de Fortran, hay que recompilar, reiniciar el entorno y ejecutar de nuevo la
celda de preparación y la de la carpeta de trabajo: Python no recarga una librería ya importada.

La verificación usa las funciones de la Parte C: antes de correrla hay que ejecutar las celdas
anteriores (o todo el notebook).

Probado en Ubuntu (gfortran 15.2.0, Python 3.14, NumPy 2.5.5) y en Colab (gfortran 13.3.0,
NumPy 2.4.6).
