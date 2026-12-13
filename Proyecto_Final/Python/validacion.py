# ============================================================
# Programa:  validacion.py
# Propósito: actividades 1, 2 y 3 del Proyecto 4 (problema de prueba).
#            1. Los tres métodos en una malla gruesa.
#            2. Error contra la serie analítica al refinar la malla.
#            3. Iteraciones de cada método y barrido de omega.
# Salida:    datos/convergencia.dat, datos/metodos.dat,
#            datos/barrido_omega.dat, figuras/validacion.png,
#            figuras/barrido_omega.png
# Uso:       python Python/validacion.py
# ============================================================
import os
import time
import numpy as np
import matplotlib.pyplot as plt
from funciones import (laplace, MAXIT, DATOS, AZUL, DORADO, GRIS, malla_prueba, serie_analitica,
                       lejos_esquinas, omega_optimo, guardar)


def actividad1():
    """Firma de la librería y los tres métodos en una malla gruesa."""
    print("=== Actividad 1: métodos de relajación ===")
    print(laplace.relajacion.sor.__doc__)
    x, y, V, fijo = malla_prueba(20)
    tol = 1e-8
    print(f"Malla {len(x)} x {len(y)}, tol = {tol:.0e}")
    print(f"{'método':<14} {'iteraciones':>12} {'último cambio':>15}")
    for nombre, (v, it, cambio) in [
            ("Jacobi",       laplace.relajacion.jacobi(V, fijo, tol, MAXIT)),
            ("Gauss-Seidel", laplace.relajacion.gauss_seidel(V, fijo, tol, MAXIT)),
            ("SOR (1.9)",    laplace.relajacion.sor(V, fijo, 1.9, tol, MAXIT))]:
        print(f"{nombre:<14} {it:12d} {cambio:15.2e}")


def actividad2():
    """Error contra la serie al refinar la malla (SOR con omega óptimo)."""
    print("\n=== Actividad 2: validación contra la serie ===")
    ns = [20, 40, 80, 160]
    tol = 1e-11

    hs, errores, iteraciones = [], [], []
    for n in ns:
        x, y, V, fijo = malla_prueba(n)
        omega = omega_optimo(len(x) - 1, len(y) - 1)
        v, it, cambio = laplace.relajacion.sor(V, fijo, omega, tol, MAXIT)
        err = np.abs(v - serie_analitica(x, y))[lejos_esquinas(x, len(y))]
        hs.append(1.0/n); errores.append(err.max()); iteraciones.append(it)
        if n == 40:
            x40, y40, v40 = x, y, v          # para la figura del potencial

    print(f"{'n':>4} {'h [m]':>9} {'nodos':>7} {'iter':>6} {'error máx [V]':>14} {'razón':>7}")
    for k, n in enumerate(ns):
        r = f"{errores[k-1]/errores[k]:7.3f}" if k > 0 else f"{'—':>7}"
        print(f"{n:4d} {hs[k]:9.5f} {(2*n + 1)*(n + 1):7d} {iteraciones[k]:6d} {errores[k]:14.4e} {r}")

    np.savetxt(os.path.join(DATOS, "convergencia.dat"), np.column_stack([hs, iteraciones, errores]),
               fmt="%.16e", header=f"h[m] iteraciones error_max[V]  (SOR omega optimo, tol={tol})")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
    X, Y = np.meshgrid(x40, y40, indexing="ij")
    m = ax1.contourf(X, Y, v40, levels=21, cmap="Blues")
    ax1.contour(X, Y, v40, levels=np.linspace(0.1, 0.9, 9), colors="k", linewidths=0.5)
    fig.colorbar(m, ax=ax1, label="V [V]")
    ax1.set(xlabel="x [m]", ylabel="y [m]", title="Potencial numérico (h = a/40)", aspect="equal")
    ax1.grid(False)
    h = np.array(hs)
    ax2.loglog(h, errores, "o-", color=AZUL, label="error máximo")
    ax2.loglog(h, errores[0]*(h/h[0])**2, "--", color=GRIS, label="referencia ∝ h²")
    ax2.set_xticks(h, [f"1/{n}" for n in ns]); ax2.minorticks_off()   # marcas solo en las h usadas
    ax2.set(xlabel="h [m]", ylabel="|V_num − V_serie| [V]", title="Error en |x| ≤ b − a/4")
    ax2.legend()
    plt.tight_layout()
    guardar(fig, "validacion")


def actividad3():
    """Iteraciones de cada método en la misma malla y con la misma tolerancia, y barrido de omega."""
    print("\n=== Actividad 3: comparación de métodos ===")
    n, tol = 80, 1e-8
    x, y, V, fijo = malla_prueba(n)
    w_opt = omega_optimo(len(x) - 1, len(y) - 1)
    print(f"Malla {len(x)} x {len(y)}, tol = {tol:.0e}, omega óptimo = {w_opt:.4f}")

    casos = [("Jacobi", 1.0), ("Gauss-Seidel", 1.0), ("SOR", 1.9), ("SOR", w_opt)]
    sols, filas = [], []
    for nombre, w in casos:
        t0 = time.perf_counter()
        if nombre == "Jacobi":
            v, it, cambio = laplace.relajacion.jacobi(V, fijo, tol, MAXIT)
        elif nombre == "Gauss-Seidel":
            v, it, cambio = laplace.relajacion.gauss_seidel(V, fijo, tol, MAXIT)
        else:
            v, it, cambio = laplace.relajacion.sor(V, fijo, w, tol, MAXIT)
        t = time.perf_counter() - t0
        sols.append(v); filas.append((w, it, t))

    print(f"{'método':<14} {'omega':>7} {'iteraciones':>12} {'tiempo [s]':>11} {'máx |V − V_SORopt| [V]':>23}")
    for (nombre, _), (w, it, t), v in zip(casos, filas, sols):
        print(f"{nombre:<14} {w:7.4f} {it:12d} {t:11.4f} {np.abs(v - sols[-1]).max():23.2e}")

    np.savetxt(os.path.join(DATOS, "metodos.dat"), np.array(filas), fmt="%.16e",
               header=f"omega iteraciones tiempo[s]  (Jacobi, Gauss-Seidel, SOR 1.9, SOR opt; "
                      f"malla {len(x)}x{len(y)}, tol={tol})")

    # Barrido de omega
    omegas = np.round(np.arange(1.00, 1.99, 0.02), 2)
    its = np.array([laplace.relajacion.sor(V, fijo, w, tol, MAXIT)[1] for w in omegas])
    print(f"\nBarrido: mínimo de {its.min()} iteraciones en omega = {omegas[np.argmin(its)]:.2f}")
    np.savetxt(os.path.join(DATOS, "barrido_omega.dat"), np.column_stack([omegas, its]), fmt="%.16e",
               header=f"omega iteraciones  (malla {len(x)}x{len(y)}, tol={tol})")

    fig, ax = plt.subplots(figsize=(6, 3.6))
    ax.semilogy(omegas, its, "o-", color=AZUL, ms=3)
    ax.axvline(w_opt, color=DORADO, ls="--", label=f"ω óptimo = {w_opt:.3f}")
    ax.set(xlabel="ω", ylabel="iteraciones", title=f"SOR, malla {len(x)} x {len(y)}, tol = {tol:g} V")
    ax.legend()
    plt.tight_layout()
    guardar(fig, "barrido_omega")


if __name__ == "__main__":
    actividad1()
    actividad2()
    actividad3()
