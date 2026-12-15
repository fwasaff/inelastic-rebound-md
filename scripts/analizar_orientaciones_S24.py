"""
analizar_orientaciones_S24.py — análisis del conjunto de orientaciones (D-016), exactamente
según docs/protocolo/2026-12-14_orientaciones_S24_declaracion_previa.md.

Corridas: data/outputs/activo/orientaciones_S24/O{kk}_h{h0} (N=79, losa 24×24×14).
Convención de la partición: la de scripts/tabla_articulo_S24.py (vía figuras_v4/comun.py).
Controles C8 (cierre < 1e-3) y C9 (primer apogeo). Análisis Q1, P6, P7, P8.
Salida: resultados/superficie/orientaciones_S24.log
"""
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

sys.path.insert(0, str(Path(__file__).resolve().parent / "figuras_v4"))
from comun import DATA, HS, S24, ROOT, cargar, particion  # noqa: E402

N = 79
ORI = DATA / "orientaciones_S24"
LOG = ROOT / "resultados/superficie/orientaciones_S24.log"
CAMPOS = ["e1", "a_CM", "a_TB", "a_dVB", "a_surf", "a_ball", "f", "Nc"]
D012 = {"a_CM": 0.03, "a_TB": 0.03, "a_dVB": 0.03, "a_surf": 0.004}
lineas = []


def out(s=""):
    print(s)
    lineas.append(s)


def medir(path):
    """Devuelve (dict, motivo_exclusión)."""
    d = cargar(path)
    Z = d[:, 1]
    if len(find_peaks(Z, prominence=0.5, distance=50)[0]) == 0:
        return None, "C9: sin primer apogeo"
    a = particion(path, N)
    a["e1"] = np.sqrt(a["a_CM"])
    a["cierre"] = 1 - (a["a_CM"] + a["a_TB"] + a["a_dVB"] + a["a_surf"] + a["a_lat"])
    if abs(a["cierre"]) >= 1e-3:
        return a, f"C8: cierre {a['cierre']:+.2e}"
    return a, None


def ajuste(x, y, sem):
    w = 1 / sem**2
    A = np.vstack([x, np.ones_like(x)]).T
    W = np.diag(w)
    cov = np.linalg.inv(A.T @ W @ A)
    b, c = cov @ A.T @ W @ y
    return b, np.sqrt(cov[0, 0])


def veredicto(b, se, rango):
    if abs(b) < 2 * se and abs(b) * rango < 0.03:
        return "MESETA"
    if b > 2 * se:
        return "CRECE"
    if b < -2 * se:
        return "DECRECE"
    return "NO DETERMINADO"


# --- orientaciones completas en las 6 alturas
ks = sorted({p.name.split("_")[0] for p in ORI.glob("O*_h*")})
completas = [k for k in ks if all((ORI / f"{k}_h{h}" / "DONE").exists() for h in HS)]
out(f"Orientaciones completas en las 6 alturas: {len(completas)} de {len(ks)}")
if len(completas) < 10:
    sys.exit("menos de 10 orientaciones completas: no se analiza (declaración)")

# --- controles y tabla por corrida
res = {h: [] for h in HS}
excl = []
maxcierre = 0.0
for h in HS:
    for k in completas:
        a, mot = medir(ORI / f"{k}_h{h}" / "bounce.dat")
        if mot:
            excl.append(f"{k}_h{h}: {mot}")
            continue
        maxcierre = max(maxcierre, abs(a["cierre"]))
        res[h].append(a)
out(f"C8/C9: excluidas {len(excl)}; max |cierre| = {maxcierre:.2e} E0 -> "
    f"{'PASA' if not excl else 'con exclusiones'}")
for e in excl:
    out("   " + e)

# --- canónica (S24_h*)
can = {h: particion(S24 / f"S24_h{h}" / "bounce.dat", N) for h in HS}
for h in HS:
    can[h]["e1"] = np.sqrt(can[h]["a_CM"])

# --- estadística por altura
est = {}
out()
out("Media ± sd (n) por altura; SEM = sd/sqrt(n)")
out(f"{'h0':>6} {'v':>6} {'n':>3} " + " ".join(f"{c:>15}" for c in CAMPOS))
for h in HS:
    n = len(res[h])
    est[h] = {"n": n, "v": np.mean([a["v"] for a in res[h]])}
    fila = []
    for c in CAMPOS:
        x = np.array([a[c] for a in res[h]])
        m, s = x.mean(), x.std(ddof=1)
        est[h][c] = (m, s, s / np.sqrt(n))
        fila.append(f"{m:8.3f}±{s:6.3f}" if c != "Nc" else f"{m:8.1f}±{s:6.1f}")
    out(f"{h:>6} {est[h]['v']:6.3f} {n:3d} " + " ".join(f"{x:>15}" for x in fila))

# --- Q1
out()
out("Q1. sd por altura frente a D-012 (±0.03 en α_CM, α_TB, α_ΔVB; ±0.004 en α_surf)")
out(f"{'h0':>6} " + " ".join(f"{c:>8}" for c in D012))
for h in HS:
    out(f"{h:>6} " + " ".join(f"{est[h][c][1]:8.4f}" for c in D012))
for c, ref in D012.items():
    s = np.array([est[h][c][1] for h in HS])
    out(f"   {c:>6}: sd media {s.mean():.4f}, máx {s.max():.4f} (D-012: {ref}); "
        f"{(s > ref).sum()} de 6 alturas sobre D-012")

# --- P6
out()
for nombre, hs in [("principal (18.64–58.6)", HS[1:5]), ("secundario (18.64–41.47)", HS[1:4])]:
    x = np.array([est[h]["v"] for h in hs])
    y = np.array([est[h]["a_TB"][0] for h in hs])
    sem = np.array([est[h]["a_TB"][2] for h in hs])
    b, se = ajuste(x, y, sem)
    rango = 0.79 if hs == HS[1:5] else 0.79
    out(f"P6 {nombre}: b = {b:+.4f} ± {se:.4f} (σ/τ)^-1; |b|·0.79 = {abs(b)*0.79:.4f}; "
        f"<α_TB> = {y.mean():.3f} (rango {y.min():.3f}–{y.max():.3f}) -> «{veredicto(b, se, rango)}»")

# --- P7
out()
out("P7. z = (S24 − media)/sd de la orientación canónica")
cz = ["a_CM", "a_TB", "a_dVB", "a_surf", "f"]
out(f"{'h0':>6} " + " ".join(f"{c:>7}" for c in cz))
nz = 0
for h in HS:
    zs = [(can[h][c] - est[h][c][0]) / est[h][c][1] for c in cz]
    nz += sum(abs(z) > 2 for z in zs)
    out(f"{h:>6} " + " ".join(f"{z:+7.2f}" for z in zs))
out(f"   |z| > 2: {nz} de {6*len(cz)}")

# --- P8
out()
out("P8. <N_c^ef> ± SEM por altura")
for h in HS:
    m, s, e = est[h]["Nc"]
    out(f"   h0 = {h:>6} v = {est[h]['v']:.3f}: {m:6.1f} ± {e:5.1f} (sd {s:.1f}); canónica {can[h]['Nc']:.1f}")
reg = np.concatenate([[a["Nc"] for a in res[h]] for h in HS[1:5]])
out(f"   régimen II (4 alturas, {len(reg)} corridas): {reg.mean():.1f} ± {reg.std(ddof=1)/np.sqrt(len(reg)):.1f} "
    f"(sd {reg.std(ddof=1):.1f}); D-015 (canónica): 24.9 ± 1.7")
mh = np.array([est[h]["Nc"][0] for h in HS[1:5]])
out(f"   media de las 4 medias por altura: {mh.mean():.1f} ± {mh.std(ddof=1)/2:.1f}")

LOG.parent.mkdir(parents=True, exist_ok=True)
LOG.write_text("\n".join(lineas) + "\n")
print("escrito", LOG)
