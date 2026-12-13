# ============================================================
# Programa:  funciones.py
# Propósito: funciones comunes del Proyecto 4 (versión por scripts).
#            Las importan validacion.py, capacitor.py y verificacion.py.
#            Es el mismo código de la celda "Funciones comunes" y de
#            la celda del capacitor del notebook.
# ============================================================
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")            # sin ventanas: las figuras solo se guardan
import matplotlib.pyplot as plt

# ---------------- Rutas ----------------
# Este archivo está en Proyecto_Final/Python/; la librería en Proyecto_Final/fortran/
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FORTRAN = os.path.join(BASE, "fortran")
DATOS = os.path.join(BASE, "datos")
FIGURAS = os.path.join(BASE, "figuras")
os.makedirs(DATOS, exist_ok=True)
os.makedirs(FIGURAS, exist_ok=True)

sys.path.insert(0, FORTRAN)          # import laplace busca la librería en fortran/
try:
    import laplace
except ImportError:
    raise SystemExit("No se encontró la librería laplace en fortran/: compile primero (ver README).")

# ---------------- Colores y estilo (los del curso) ----------------
AZUL, DORADO, ROJO, VERDE, GRIS = "#162A54", "#C9972C", "#B02A20", "#2E7D32", "#7F7F7F"
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

MAXIT = 1_000_000     # tope de barridos


# ---------------- Problema de prueba ----------------
def malla_prueba(n, a=1.0, b=1.0, v0=1.0):
    """Malla del problema de prueba con h = a/n.
    Devuelve x, y, el potencial inicial V[i, j] (i en x, j en y) y la máscara de nodos fijos."""
    h = a/n
    x = np.linspace(-b, b, round(2*b/h) + 1)
    y = np.linspace(0.0, a, n + 1)
    V = np.zeros((len(x), len(y)))
    V[0, :] = v0                        # x = -b
    V[-1, :] = v0                       # x = +b
    V[:, 0] = 0.0                       # y = 0 (las esquinas quedan en 0: el esquema no las usa)
    V[:, -1] = 0.0                      # y = a
    fijo = np.zeros(V.shape, dtype=np.int32)   # en Fortran el borde ya es fijo
    return x, y, V, fijo


def serie_analitica(x, y, a=1.0, b=1.0, v0=1.0, nterminos=50):
    """Solución analítica del problema de prueba con los primeros 50 términos impares."""
    X, Y = np.meshgrid(x, y, indexing="ij")
    V = np.zeros_like(X)
    for k in range(nterminos):
        n = 2*k + 1
        V += np.cosh(n*np.pi*X/a)/np.cosh(n*np.pi*b/a)*np.sin(n*np.pi*Y/a)/n
    return 4*v0/np.pi*V


def lejos_esquinas(x, ny, a=1.0, b=1.0):
    """Máscara de los nodos con |x| <= b - a/4, donde se mide el error."""
    return np.repeat((np.abs(x) <= b - a/4 + 1e-12)[:, None], ny, axis=1)


def omega_optimo(mx, my):
    """omega óptimo de SOR para mx x my celdas (Press et al., sec. 19.5)."""
    rho_j = 0.5*(np.cos(np.pi/mx) + np.cos(np.pi/my))
    return 2.0/(1.0 + np.sqrt(1.0 - rho_j**2))


def guardar(fig, nombre):
    """Guarda la figura en PNG dentro de figuras/."""
    ruta = os.path.join(FIGURAS, f"{nombre}.png")
    fig.savefig(ruta, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("figura:", ruta)


# ---------------- Capacitor ----------------
EPS0 = 8.8541878128e-12   # permitividad del vacío [F/m]
W_PLACA = 0.01            # ancho de las placas [m]
V0_CAP = 1.0              # diferencia de potencial entre placas [V]
LADO = 5.0                # lado de la caja, en unidades de w
NW = 80                   # celdas mínimas a lo ancho de una placa
ND_MIN = 5                # celdas mínimas entre placas
TOL_CAP = 1e-9            # tolerancia de SOR [V]


def malla_capacitor(dw, lado=LADO, nw=NW, w=W_PLACA, v0=V0_CAP):
    """Caja cuadrada a tierra con dos placas de ancho w separadas d = dw*w.
    Devuelve V inicial, la máscara de fijos y un diccionario con la geometría."""
    n_w = max(nw, round(ND_MIN/dw))     # celdas a lo ancho: h = w/n_w, con al menos 5 entre placas
    n_d = round(dw*n_w)                 # celdas entre placas
    h = w/n_w
    m = round(lado*n_w)                 # celdas por lado de la caja
    i1 = (m - n_w)//2; i2 = i1 + n_w    # columnas de las placas (base 0)
    j_inf = (m - n_d)//2                # fila de la placa negativa
    j_sup = j_inf + n_d                 # fila de la placa positiva
    V = np.zeros((m + 1, m + 1))
    fijo = np.zeros((m + 1, m + 1), dtype=np.int32)
    V[i1:i2 + 1, j_sup] = +v0/2;  fijo[i1:i2 + 1, j_sup] = 1
    V[i1:i2 + 1, j_inf] = -v0/2;  fijo[i1:i2 + 1, j_inf] = 1
    x = (np.arange(m + 1) - m/2)*h      # el centro de la caja en x = y = 0
    g = dict(h=h, w=n_w*h, d=n_d*h, n_w=n_w, n_d=n_d, m=m, i1=i1, i2=i2, j_inf=j_inf, j_sup=j_sup, x=x)
    return V, fijo, g


def carga(v, g, margen=0.25):
    """Carga por unidad de longitud de la placa positiva [C/m] por la ley de Gauss.
    Lado inferior en la fila de en medio entre placas; los otros a margen*w de la placa."""
    k = max(2, round(margen*g["n_w"]))
    i1, i2 = g["i1"] - k, g["i2"] + k
    j1, j2 = g["j_inf"] + g["n_d"]//2, g["j_sup"] + k
    # Fortran cuenta desde 1: se suma 1 a los índices de Python
    return EPS0*laplace.campo.flujo_contorno(v, g["h"], i1 + 1, i2 + 1, j1 + 1, j2 + 1)


def resolver_capacitor(dw, lado=LADO, nw=NW):
    """Resuelve el capacitor con SOR (omega óptimo) y devuelve v, g, iteraciones, C' y C'_ideal."""
    V, fijo, g = malla_capacitor(dw, lado, nw)
    omega = omega_optimo(g["m"], g["m"])
    v, it, cambio = laplace.relajacion.sor(V, fijo, omega, TOL_CAP, MAXIT)
    C = carga(v, g)/V0_CAP
    C_id = EPS0*g["w"]/g["d"]
    return v, g, it, C, C_id
