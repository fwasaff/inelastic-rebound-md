"""
comun.py — estilo y lectura de datos compartidos por las figuras del borrador v4.

Estilo PRE: una columna = 3.4 in (8.6 cm), dos columnas = 7.0 in; tipografía Latin Modern
(la misma del texto, vía usetex), 8 pt; PDF vectorial. Texto con LaTeX (usetex, Latin Modern, Type 1). Paleta por canal (Okabe-Ito, validada con el
validador de dataviz: pasa; la pareja más cercana en deuteranopía queda en 7.6, por eso cada
canal lleva además su propio marcador y etiqueta directa). Rampa secuencial (un solo tono)
para magnitudes ordenadas: velocidad, tamaño de losa, N.

Las figuras se escriben en docs/manuscritos/investigacion/figuras/.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/outputs/activo"
S24 = DATA / "recalculo_superficie"
FINA = DATA / "fuerza_fina"
SWN = DATA / "sweepN_S24"
FIGDIR = ROOT / "docs/manuscritos/investigacion/figuras"
G = 0.026
HS = ["11.03", "18.64", "28.15", "41.47", "58.6", "79.53"]
COL1, COL2 = 3.4, 7.0

# canal -> (color, marcador, etiqueta)
CANAL = {
    "a_CM": ("#0072B2", "o", r"$\alpha_{\rm CM}$"),
    "a_TB": ("#D55E00", "s", r"$\alpha_{T_B}$"),
    "a_dVB": ("#CC79A7", "D", r"$\alpha_{\Delta V_B}$"),
    "a_surf": ("#009E73", "^", r"$\alpha_{\rm surf}$"),
}
TINTA, TINTA2 = "#191919", "#666666"

# D-016/D-017: conjunto de orientaciones y las tres orientaciones típicas de la fuerza fina
ORI = DATA / "orientaciones_S24"
D17 = DATA / "D017"
# orientación -> (color, marcador, etiqueta). Paleta validada (dataviz): CVD peor 19.3; el
# contraste bajo con el fondo se compensa con marcador propio y etiqueta en cada panel.
ORIENT = {
    "O11": ("#56B4E9", "^", r"O11 ($\alpha_{\rm surf}$ bajo)"),
    "O20": ("#E69F00", "D", r"O20 (mediano)"),
    "O09": ("#CC79A7", "v", r"O09 (alto)"),
}


def rampa(n, lo=0.45, hi=0.95):
    """n tonos de un solo matiz (azules), de claro a oscuro."""
    return [plt.cm.Blues(x) for x in np.linspace(lo, hi, n)]


def estilo():
    plt.rcParams.update({
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage[T1]{fontenc}\usepackage{lmodern}",
        "font.family": "serif",
        "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.6, "lines.linewidth": 1.0, "lines.markersize": 4,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.visible": True, "ytick.minor.visible": True,
        "legend.frameon": False, "axes.unicode_minus": True,
        "axes.formatter.use_mathtext": True,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    })


def rotulo(ax, s, x=0.03, y=0.95):
    ax.text(x, y, s, transform=ax.transAxes, va="top", ha="left", fontsize=8)


def guardar(fig, nombre):
    FIGDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGDIR / f"{nombre}.pdf")
    fig.savefig(FIGDIR / f"{nombre}.png", dpi=200)
    print("escrita", FIGDIR / f"{nombre}.pdf")


def cargar(path):
    d = np.loadtxt(path, comments="#")
    _, u = np.unique(d[:, 0], return_index=True)
    return d[u]


def particion(path, N=79):
    """Misma convención que scripts/tabla_articulo_S24.py (primer apogeo)."""
    d = cargar(path)
    t, Z, vz, KB, TB, VB, Uc, UF, KB3d, KS, PE = d.T
    mins, _ = find_peaks(-Z, prominence=0.5, distance=50)
    maxs, _ = find_peaks(Z, prominence=0.5, distance=50)
    z0 = Z[mins].mean()
    h0 = Z[0] - z0
    E0 = N * G * h0
    i = maxs[0]
    a = dict(v=np.sqrt(2 * G * h0), E0=E0, z0=z0, i_apo=i, d=d,
             a_CM=N * G * (Z[i] - z0) / E0, a_TB=TB[i] / E0, a_dVB=(VB[i] - VB[0]) / E0,
             a_lat=(KB3d[i] - KB[i]) / E0,
             a_surf=((KS[i] + PE[i]) - (KS[0] + PE[0])) / E0)
    a["a_ball"] = 1 - a["a_CM"] - a["a_surf"]
    a["f"] = a["a_ball"] / (a["a_ball"] + a["a_surf"])
    a["Nc"] = (3 * N - 3) * (1 - a["f"]) / (3 * a["f"])
    return a


def separar(ys, gap):
    """Posiciones de etiquetas sin solaparse: orden por y, separación mínima gap."""
    o = np.argsort(ys)
    out = np.array(ys, float)
    for a, b in zip(o[:-1], o[1:]):
        if out[b] - out[a] < gap:
            out[b] = out[a] + gap
    # recentrar el grupo para que el desplazamiento medio sea nulo
    return out - (out - np.array(ys)).mean() * 0.5
