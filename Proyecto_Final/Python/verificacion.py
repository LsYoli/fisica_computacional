# ============================================================
# Programa:  verificacion.py
# Propósito: verificación final del Proyecto 4. Resuelve cada caso
#            desde cero (no lee archivos viejos) e imprime PASS/FAIL.
#            1. Error contra la serie < 1e-4 V y decreciente como h^2.
#            2. Los tres métodos convergen al mismo potencial.
#            3. Placas anchas y cercanas: C'/C'_ideal tiende a 1.
#            4. La carga no depende del contorno de Gauss.
# Uso:       python Python/verificacion.py
# ============================================================
import time
import numpy as np
from funciones import (laplace, MAXIT, ND_MIN, malla_prueba, serie_analitica, lejos_esquinas,
                       omega_optimo, carga, resolver_capacitor)

resultados = []


def caso(nombre, funcion):
    try:
        ok, detalle = funcion()
    except Exception as e:
        ok, detalle = False, f"error: {e}"
    resultados.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {nombre}" + (f"  -> {detalle}" if detalle else ""))


def c1():
    errores = []
    for n in [20, 40, 80, 160]:
        x, y, V, fijo = malla_prueba(n)
        v, _, _ = laplace.relajacion.sor(V, fijo, omega_optimo(len(x) - 1, len(y) - 1), 1e-11, MAXIT)
        errores.append(np.abs(v - serie_analitica(x, y))[lejos_esquinas(x, len(y))].max())
    razones = np.array(errores[:-1])/np.array(errores[1:])
    ok = errores[-1] < 1e-4 and np.all((razones > 3.5) & (razones < 4.5))
    return ok, f"error con h = a/160: {errores[-1]:.2e} V; razones = {np.round(razones, 2)}"


def c2():
    tol = 1e-10
    x, y, V, fijo = malla_prueba(40)
    vj = laplace.relajacion.jacobi(V, fijo, tol, 10**7)[0]
    vg = laplace.relajacion.gauss_seidel(V, fijo, tol, 10**7)[0]
    vs = laplace.relajacion.sor(V, fijo, 1.9, tol, 10**7)[0]
    dif = max(np.abs(vj - vg).max(), np.abs(vj - vs).max(), np.abs(vg - vs).max())
    # Si cada barrido reduce el error en un factor rho, al parar queda a lo sumo
    # tol*rho/(1 - rho). Jacobi es el más lento (rho = rho_J), así que dos soluciones
    # difieren a lo sumo el doble de esa cota.
    rho_j = 0.5*(np.cos(np.pi/(len(x) - 1)) + np.cos(np.pi/(len(y) - 1)))
    cota = 2*tol*rho_j/(1 - rho_j)
    return dif < cota, f"tol = {tol:.0e}; mayor diferencia = {dif:.2e} V; cota 2 tol rho_J/(1-rho_J) = {cota:.2e} V"


def c3():
    dws = [0.2, 0.1, 0.05, 0.025]
    r = []
    for dw in dws:
        _, _, _, C, C_id = resolver_capacitor(dw, lado=4.5, nw=round(ND_MIN/dw))   # 5 celdas entre placas
        r.append(C/C_id)
    r = np.array(r)
    ok = bool(np.all(np.diff(r) < 0)) and r[-1] < 1.1
    texto = ", ".join(f"{dw}: {ri:.4f}" for dw, ri in zip(dws, r))
    return ok, f"C'/C'_ideal (d/w: valor) = {texto}"


def c4():
    v, g, _, C, _ = resolver_capacitor(0.1)
    qs = np.array([carga(v, g, margen) for margen in (0.25, 0.5, 1.0)])
    disp = (qs.max() - qs.min())/abs(qs.mean())
    return disp < 0.01, f"d/w = 0.1: Q' = {np.round(qs*1e12, 4)} pC/m; dispersión relativa = {disp:.1e}"


if __name__ == "__main__":
    t0 = time.perf_counter()
    caso("1. Error contra la serie < 1e-4 V y decreciente como h^2", c1)
    caso("2. Los tres métodos convergen al mismo potencial", c2)
    caso("3. Placas anchas y cercanas: C'/C'_ideal tiende a 1", c3)
    caso("4. La carga no depende del contorno de Gauss", c4)
    print(f"\nResultado: {sum(resultados)} de {len(resultados)} PASS  ({time.perf_counter() - t0:.0f} s)")
