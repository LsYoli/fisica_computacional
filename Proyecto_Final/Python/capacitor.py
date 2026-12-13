# ============================================================
# Programa:  capacitor.py
# Propósito: actividades 4 y 5 del Proyecto 4 (capacitor real).
#            4. Campo E = -grad V, equipotenciales y líneas de campo.
#            5. Capacitancia por la ley de Gauss para cuatro d/w y
#               respuesta a la pregunta central.
# Salida:    datos/capacitor.dat, figuras/campo_capacitor.png,
#            figuras/capacitancia.png
# Uso:       python Python/capacitor.py
# ============================================================
import os
import time
import numpy as np
import matplotlib.pyplot as plt
from funciones import (laplace, DATOS, AZUL, ROJO, GRIS, W_PLACA, LADO, TOL_CAP,
                       resolver_capacitor, guardar)


def resolver_casos(razones_dw):
    """Resuelve los capacitores y guarda la tabla en datos/capacitor.dat."""
    print("=== Capacitor: resolución de los cuatro casos ===")
    filas, campos = [], {}
    for dw in razones_dw:
        t0 = time.perf_counter()
        v, g, it, C, C_id = resolver_capacitor(dw)
        t = time.perf_counter() - t0
        filas.append((dw, g["m"] + 1, it, C, C_id, C/C_id, (C - C_id)/C))
        campos[dw] = (v, g)
        print(f"d/w = {dw:4.2f}: malla {g['m'] + 1} x {g['m'] + 1}, {g['n_d']} celdas entre placas, "
              f"{it} iteraciones, {t:.1f} s")

    np.savetxt(os.path.join(DATOS, "capacitor.dat"), np.array(filas), fmt="%.16e",
               header=f"d/w nodos_por_lado iteraciones C[F/m] C_ideal[F/m] C/C_ideal error_ideal=(C-C_id)/C"
                      f"  (w={W_PLACA} m, caja={LADO}w, tol={TOL_CAP})")
    return filas, campos


def actividad4(campos):
    """Equipotenciales y líneas de campo para d/w = 0.1 y 0.5."""
    print("\n=== Actividad 4: campo eléctrico ===")
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, dw in zip(axs, [0.1, 0.5]):
        v, g = campos[dw]
        ex, ey = laplace.campo.gradiente(v, g["h"])
        s = np.abs(g["x"]) <= 1.25*g["w"] + 1e-12        # ventana alrededor de las placas
        xs = g["x"][s]*100                                 # en cm
        Vz, EX, EY = v[np.ix_(s, s)], ex[np.ix_(s, s)], ey[np.ix_(s, s)]
        X, Y = np.meshgrid(xs, xs, indexing="ij")
        m = ax.contourf(X, Y, Vz, levels=np.linspace(-0.5, 0.5, 21), cmap="RdBu_r")
        ax.contour(X, Y, Vz, levels=np.linspace(-0.45, 0.45, 10), colors="k", linewidths=0.4)
        # streamplot pide los arreglos con filas en y y columnas en x: se transponen
        ax.streamplot(xs, xs, EX.T, EY.T, color=GRIS, density=1.2, linewidth=0.6, arrowsize=0.6)
        for yp in (g["d"]/2, -g["d"]/2):
            ax.plot([-g["w"]/2*100, g["w"]/2*100], [yp*100, yp*100], color="k", lw=2.5)
        fig.colorbar(m, ax=ax, label="V [V]", ticks=np.linspace(-0.5, 0.5, 5))
        ax.set(xlabel="x [cm]", ylabel="y [cm]", title=f"d/w = {dw}: equipotenciales y líneas de E",
               aspect="equal")
        ax.grid(False)
    plt.tight_layout()
    guardar(fig, "campo_capacitor")


def actividad5(filas):
    """Capacitancia real frente a la ideal (pregunta central)."""
    print("\n=== Actividad 5 y pregunta central ===")
    print(f"{'d/w':>5} {'nodos':>9} {'iter':>6} {'C [pF/m]':>10} {'C_ideal [pF/m]':>15} {'C/C_ideal':>10} "
          f"{'error ideal':>12}  ¿ideal aceptable?")
    for dw, nl, it, C, C_id, r, e in filas:
        print(f"{dw:5.2f} {nl:4d}x{nl:<4d} {it:6d} {C*1e12:10.3f} {C_id*1e12:15.3f} {r:10.4f} {100*e:11.2f}%"
              f"  {'sí (< 10 %)' if e < 0.10 else 'no'}")

    dws = np.array([f[0] for f in filas]); rs = np.array([f[5] for f in filas])
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.plot(dws, rs, "o-", color=AZUL, label="simulación (ley de Gauss)")
    for xi, ri in zip(dws, rs):
        ax.annotate(f"{ri:.3f}", (xi, ri), textcoords="offset points", xytext=(6, -12), fontsize=8)
    ax.axhline(1.0, color=GRIS, label="modelo ideal")
    ax.axhline(1/0.9, color=ROJO, ls="--", label="error del ideal = 10 %")
    ax.set(xlabel="d/w", ylabel="C′ / C′_ideal", title="Capacitancia real frente a ε₀w/d", xlim=(0, 0.55))
    ax.legend(loc="upper left")
    plt.tight_layout()
    guardar(fig, "capacitancia")


if __name__ == "__main__":
    filas, campos = resolver_casos([0.05, 0.1, 0.2, 0.5])
    actividad4(campos)
    actividad5(filas)
