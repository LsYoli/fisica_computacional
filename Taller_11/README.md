# Taller 11: caída con arrastre del aire

Física Computacional (106018C), Semana 11b. Diego Fernando Marín Martínez.

Solución numérica de dv/dt = g (1 - v²/vt²), con v(0) = 0, mediante Euler, RK2 y RK4. Los métodos están en Fortran y se usan desde Python con F2PY.

## Contenido (`taller_edo/`)

| Archivo | Descripción |
|---|---|
| `modulo_edo.f90` | Módulo `edo`: función `f`, función `paso` y subrutina `resolver` |
| `Taller11.ipynb` | Actividades 1 a 4, preguntas de interpretación y verificación |

## Ejecución

Abrir el notebook en Colab y ejecutar las celdas en orden. La librería se compila con:

```
python -m numpy.f2py -c modulo_edo.f90 -m edof
```

## Resultados

| Método | Error en v(10), h = 1 s [m/s] | Orden observado |
|---|---|---|
| Euler | 9.23e-01 | 1 |
| RK2 | 1.11e-01 | 2 |
| RK4 | 9.46e-04 | 4 |

- Tiempo para alcanzar el 99 % de la velocidad terminal (RK4, h = 0.1 s): 13.4897 s (analítico: 13.4896 s).
- Verificación: 3 de 3 PASS.
