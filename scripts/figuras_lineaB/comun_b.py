"""
comun_b.py — estilo, rutas y lectores compartidos por las figuras del borrador de la línea B
(docs/manuscritos/superficie/borrador_superficie_v1.tex).

Usa el estilo PRE de scripts/figuras_v4/comun.py (una columna 3.4 in, dos 7.0 in, Latin Modern
vía usetex, 8 pt, PDF vectorial). Paleta: dirección [100] = azul Okabe-Ito, [110] = bermellón,
frente de energía = verde azulado (la misma terna validada en comun.py); cada serie lleva además
su marcador. Rampa de un solo tono (azules) para la velocidad de impacto.

Fuentes: resultados/superficie/kw_superficie.log (K1), dispersion_red_superficie_001.log
(dinámica de red), kw_cresta_100_exploratorio.log, y los datos de data/outputs/activo/.
Salida: docs/manuscritos/superficie/figuras/figB*.pdf (+ .png).
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/figuras_v4"))
sys.path.insert(0, str(ROOT / "scripts"))

from comun import estilo, rotulo, rampa, COL1, COL2, TINTA, TINTA2  # noqa: E402,F401

FIGDIR = ROOT / "docs/manuscritos/superficie/figuras"
ACT = ROOT / "data/outputs/activo"
RES = ROOT / "resultados/superficie"
ALT = ["10", "17", "28.15", "56.93", "79.03", "109", "140"]
CORR = ["h" + h for h in ALT]

AZUL, BERM, VERDE, GRIS = "#0072B2", "#D55E00", "#009E73", "#7f7f7f"
DIRC = {"100": (AZUL, "o", "[100]"), "110": (BERM, "s", "[110]")}
FRENTE = (VERDE, "^")
CR = {"100": 5.258, "110": 5.876}          # Rayleigh del continuo (D-010)
CR_RED = {"100": 5.105, "110": 5.745}      # dinámica de red, ajuste en los k de K1
CT, CL = {"100": 7.194, "110": 7.194}, {"100": 9.534, "110": 11.094}
CSH = 4.424
FRENTE_U015 = dict(zip(CORR, [5.90, 5.80, 5.66, 5.83, 6.04, 6.08, 6.18]))


def guardar(fig, nombre):
    FIGDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGDIR / f"{nombre}.pdf")
    fig.savefig(FIGDIR / f"{nombre}.png", dpi=200)
    print("escrita", FIGDIR / f"{nombre}.pdf")


def leer_k1():
    """Tabla de K1 por dirección y el reparto por rama (R4)."""
    txt = (RES / "kw_superficie.log").read_text()
    out, ramas = {}, {}
    for d in ("100", "110"):
        bl = txt.split(f"=== Dirección [{d}]")[1].split("===")[0]
        filas = re.findall(r"^ (h[\d.]+)\s+([\d.]+)\s+\d+\s+([\d.]+)±([\d.]+)\s+([\d.]+)±([\d.]+)\s+(ok|NO)", bl, re.M)
        out[d] = {f[0]: dict(v=float(f[1]), c8=float(f[2]), s8=float(f[3]), c6=float(f[4]),
                             s6=float(f[5]), k1c=f[6] == "ok") for f in filas}
        for f in out[d].values():
            f["c"], f["s"] = (f["c8"], f["s8"]) if f["k1c"] else (f["c6"], f["s6"])
        r4 = txt.split(f" [{d}]  corrida")[1]
        fr = re.findall(r"^\s+(h[\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", r4, re.M)[:7]
        ramas[d] = {f[0]: tuple(float(x) for x in f[1:]) for f in fr}
    return out, ramas


def leer_red():
    """c(k) de la dinámica de red para [100] y [110] y el barrido angular a k = 0.4."""
    txt = (RES / "dispersion_red_superficie_001.log").read_text()
    ck = {}
    for d in ("100", "110"):
        bl = txt.split(f"[{d}]: k,")[1].split("\n\n")[0]
        f = re.findall(r"^\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", bl, re.M)
        ck[d] = [(float(a[0]), float(a[2]), float(a[5])) for a in f]
    ang = re.findall(r"θ=\s*(\d+)°\s+SAW con más u_z: c=([\d.]+) \(peso ([\d.]+)\)\s+modo más bajo c=([\d.]+)", txt)
    ang = [(float(a[0]), float(a[1]), float(a[2]), float(a[3])) for a in ang]
    return ck, ang


def leer_cresta_temprana():
    """c[100] y c[110] con la ventana t < t_imp + 10 (exploratorio, caso A): run → (c, s, c110, s110)."""
    txt = (RES / "kw_cresta_100_exploratorio.log").read_text()
    out = {}
    for m in re.finditer(r"^(h[\d.]+)\s+A: .*?\[100\] c=([\d.]+)±([\d.]+)\s+\[110\] c=([\d.]+)±([\d.]+)", txt, re.M):
        out[m.group(1)] = tuple(float(m.group(i)) for i in range(2, 6))
    return out
