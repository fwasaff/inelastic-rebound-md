"""
Compara la particion de energia N=79 entre superficies de distinto tamano (D-012, Parte B).

  (8,8,6)    : corridas antiguas del sweep  data/outputs/terminado/cluster_N79/h0_*/bounce.dat
  (16,16,10) : data/outputs/activo/recalculo_superficie/S16_h*/  (+ B2 de verificacion_B para
               h0 = 18.64 y 79.53 si la etapa 1 aun no corrio)
  (24,24,14) : data/outputs/activo/recalculo_superficie/S24_h*/

Metodo de la particion = el de analizar_cluster_sweep.py (primer maximo de Zcm; z0 = media
de minimos). Ademas de los alpha da
    f_ball = a_ball/(a_ball + a_surf)   y   Nc_ef = (3N-3)(1-f)/(3 f)
(de f_ball = (3N-3)/(3N-3+3 Nc_ef), CLAUDE.md), porque Nc_ef ~ 25 +- 8 es la cantidad
publicada que mas depende de a_surf. Los tamanos que faltan se omiten.

Uso: python3 scripts/analizar_recalculo_superficie.py
Salida: stdout + resultados/superficie/recalculo_superficie.log
"""
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parent.parent
OLD = ROOT / "data/outputs/terminado/cluster_N79"
ACT = ROOT / "data/outputs/activo"
LOG = ROOT / "resultados/superficie/recalculo_superficie.log"
G, N = 0.026, 79
HS = ["11.03", "18.64", "28.15", "41.47", "58.6", "79.53"]
KEYS = ["e1", "a_CM", "a_TB", "a_surf", "a_ball", "f_ball", "Nc_ef"]
lines = []


def out(s=""):
    print(s); lines.append(s)


def particion(path):
    d = np.loadtxt(path, comments="#")
    Z, TB, KS, PE = d[:, 1], d[:, 4], d[:, 9], d[:, 10]
    mins, _ = find_peaks(-Z, prominence=0.5, distance=50)
    maxs, _ = find_peaks(Z, prominence=0.5, distance=50)
    if not len(mins) or not len(maxs):
        return None
    z0 = Z[mins].mean(); h0 = Z[0] - z0; E0 = N * G * h0
    i = maxs[0]; h1 = Z[i] - z0
    a_CM = N * G * h1 / E0
    a_surf = ((KS[i] + PE[i]) - (KS[0] + PE[0])) / E0
    a_ball = 1 - a_CM - a_surf
    f = a_ball / (a_ball + a_surf)
    A = 3 * N - 3
    return dict(v=np.sqrt(2 * G * h0), e1=np.sqrt(max(0, h1 / h0)), a_CM=a_CM,
                a_TB=TB[i] / E0, a_surf=a_surf, a_ball=a_ball, f_ball=f,
                Nc_ef=A * (1 - f) / (3 * f))


def ruta(tam, h):
    if tam == "8x8x6":
        return OLD / f"h0_{h}/bounce.dat"
    if tam == "16x16x10":
        p = ACT / f"recalculo_superficie/S16_h{h}/bounce.dat"
        q = ACT / f"verificacion_B/B2_16x16x10_h{h}/bounce.dat"
        return p if p.exists() else q
    return ACT / f"recalculo_superficie/S24_h{h}/bounce.dat"


def cargar(tam, h):
    p = ruta(tam, h)
    return particion(p) if p.exists() else None


TAMS = ["8x8x6", "16x16x10", "24x24x14"]
out(f"Recalculo de la particion N={N} vs tamano de superficie (dt=0.005, c_ps=0, T_ball=0)")
out("(8,8,6) = sweep antiguo; (16,16,10) y (24,24,14) = corridas nuevas.\n")
R = {(t, h): cargar(t, h) for t in TAMS for h in HS}
out(f"{'h0':>6} {'v':>6} {'superficie':>10} " + " ".join(f"{k:>8}" for k in KEYS))
for h in HS:
    for t in TAMS:
        r = R[(t, h)]
        if r is None:
            continue
        out(f"{h:>6} {r['v']:6.3f} {t:>10} " + " ".join(f"{r[k]:8.3f}" for k in KEYS))
    out()

out("Cambio de a_surf con el tamano (8->16, 16->24) y de Nc_ef:")
for h in HS:
    a, b, c = (R[(t, h)] for t in TAMS)
    s = f"  h0={h:>6}: "
    if a and b:
        s += f"a_surf {a['a_surf']:.3f}->{b['a_surf']:.3f} ({b['a_surf']-a['a_surf']:+.3f}); "
        s += f"Nc_ef {a['Nc_ef']:.1f}->{b['Nc_ef']:.1f}"
    if b and c:
        s += f" | 16->24: a_surf {c['a_surf']-b['a_surf']:+.3f} (criterio < 0.01), Nc_ef {c['Nc_ef']:.1f}"
    out(s)

pares = [(R[("8x8x6", h)], R[("16x16x10", h)]) for h in HS
         if R[("8x8x6", h)] and R[("16x16x10", h)] and R[("8x8x6", h)]["v"] > 0.9]
if pares:
    out(f"\nMedia sobre las MISMAS alturas con v>0.9 (n={len(pares)}): Nc_ef (8,8,6) = "
        f"{np.mean([a['Nc_ef'] for a, b in pares]):.1f}; (16,16,10) = "
        f"{np.mean([b['Nc_ef'] for a, b in pares]):.1f}. Publicado: 25 +- 8.")
LOG.parent.mkdir(parents=True, exist_ok=True)
LOG.write_text("\n".join(lines) + "\n")
print(f"\n[log] {LOG}")
