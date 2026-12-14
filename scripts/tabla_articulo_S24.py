"""
tabla_articulo_S24.py — Numeros del articulo de investigacion (borrador v4) con la losa 24x24x14.

Corridas: data/outputs/activo/recalculo_superficie/S24_h*/bounce.dat (N=79, c_ps=0, dt=0.005, T_ball=0).
Particion en el primer apogeo (misma convencion que analizar_recalculo_superficie.py), mas:
  - alpha_dVB medido directamente (VB(i)-VB(0))/E0 y alpha_lat (KE lateral del CM), para
    reportar el cierre independiente 1 - (a_CM + a_TB + a_dVB + a_surf + a_lat);
  - duracion de contacto: FWHM de F_rec = M dVcmz/dt + Mg, y bloque Uc>0;
  - ajuste tipo Hertz tau ~ v^p (Hertz: p = -1/5);
  - f_ball y Nc_ef.
Uso: python3 scripts/tabla_articulo_S24.py   -> resultados/superficie/tabla_articulo_S24.log
"""
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parent.parent
BASE = ROOT / "data/outputs/activo/recalculo_superficie"
LOG = ROOT / "resultados/superficie/tabla_articulo_S24.log"
G, N = 0.026, 79
M = float(N)
HS = ["11.03", "18.64", "28.15", "41.47", "58.6", "79.53"]
lines = []


def out(s=""):
    print(s)
    lines.append(s)


def fwhm(t, F):
    k = int(np.argmax(F))
    h = F[k] / 2
    i = k
    while i > 0 and F[i - 1] > h:
        i -= 1
    j = k
    while j < len(F) - 1 and F[j + 1] > h:
        j += 1
    return t[j] - t[i]


rows = []
for h in HS:
    d = np.loadtxt(BASE / f"S24_h{h}/bounce.dat", comments="#")
    _, u = np.unique(d[:, 0], return_index=True)
    d = d[u]
    t, Z, vz, KB, TB, VB, Uc, UF, KB3d, KS, PE = d.T
    mins, _ = find_peaks(-Z, prominence=0.5, distance=50)
    maxs, _ = find_peaks(Z, prominence=0.5, distance=50)
    z0 = Z[mins].mean()
    h0 = Z[0] - z0
    E0 = N * G * h0
    i = maxs[0]
    h1 = Z[i] - z0
    a_CM = N * G * h1 / E0
    a_TB = TB[i] / E0
    a_dVB = (VB[i] - VB[0]) / E0
    a_lat = (KB3d[i] - KB[i]) / E0
    a_surf = ((KS[i] + PE[i]) - (KS[0] + PE[0])) / E0
    a_ball = 1 - a_CM - a_surf
    cierre = 1 - (a_CM + a_TB + a_dVB + a_surf + a_lat)
    f = a_ball / (a_ball + a_surf)
    Nc = (3 * N - 3) * (1 - f) / (3 * f)
    F = M * np.gradient(vz, t) + M * G
    k = int(np.argmin(Z[:i]))
    w = (t > t[k] - 8) & (t < t[k] + 8)
    on = np.where((Uc > 0) & w)[0]
    rows.append(dict(h=h, v=np.sqrt(2 * G * h0), e1=np.sqrt(h1 / h0), a_CM=a_CM, a_TB=a_TB,
                     a_dVB=a_dVB, a_lat=a_lat, a_surf=a_surf, a_ball=a_ball, cierre=cierre,
                     f=f, Nc=Nc, fwhm=fwhm(t[w], F[w]), tUc=t[on[-1]] - t[on[0]],
                     Fmax=F[w].max(), E0=E0, v_ms=np.sqrt(2 * G * h0) * 158.0))

out("Particion N=79, losa 24x24x14 (S24_*), primer apogeo. v en sigma/tau y en m/s (argon: 158 m/s)")
out(f"{'h0':>6} {'v':>6} {'m/s':>5} {'e1':>6} {'a_CM':>6} {'a_TB':>6} {'a_dVB':>6} {'a_lat':>6} "
    f"{'a_surf':>6} {'a_ball':>6} {'cierre':>7} {'f_ball':>6} {'Nc_ef':>6} {'FWHM':>5} {'t_Uc':>5} {'Fmax':>6}")
for r in rows:
    out(f"{r['h']:>6} {r['v']:6.3f} {r['v_ms']:5.0f} {r['e1']:6.3f} {r['a_CM']:6.3f} {r['a_TB']:6.3f} "
        f"{r['a_dVB']:6.3f} {r['a_lat']:6.4f} {r['a_surf']:6.3f} {r['a_ball']:6.3f} {r['cierre']:+7.4f} "
        f"{r['f']:6.3f} {r['Nc']:6.1f} {r['fwhm']:5.2f} {r['tUc']:5.2f} {r['Fmax']:6.1f}")

v = np.array([r["v"] for r in rows])
for key in ["fwhm", "Fmax"]:
    y = np.array([r[key] for r in rows])
    X = np.vstack([np.ones_like(v), np.log(v)]).T
    c, *_ = np.linalg.lstsq(X, np.log(y), rcond=None)
    res = np.log(y) - X @ c
    se = np.sqrt(res @ res / (len(v) - 2) * np.linalg.inv(X.T @ X)[1, 1])
    ref = {"fwhm": "-0.20 (Hertz)", "Fmax": "+1.20 (Hertz)"}[key]
    out(f"Ajuste {key} ~ v^p: p = {c[1]:+.3f} +- {se:.3f}   [{ref}]")
sol = [r for r in rows if r["v"] > 0.9 and r["v"] < 1.75]
out(f"Media 0.9 < v < 1.75 (n={len(sol)}): a_TB = {np.mean([r['a_TB'] for r in sol]):.3f} "
    f"(rango {min(r['a_TB'] for r in sol):.3f}-{max(r['a_TB'] for r in sol):.3f}); "
    f"f_ball = {np.mean([r['f'] for r in sol]):.3f}; Nc_ef = {np.mean([r['Nc'] for r in sol]):.1f} "
    f"(rango {min(r['Nc'] for r in sol):.1f}-{max(r['Nc'] for r in sol):.1f})")
out(f"max |cierre| = {max(abs(r['cierre']) for r in rows):.4f} E0")
LOG.parent.mkdir(parents=True, exist_ok=True)
LOG.write_text("\n".join(lines) + "\n")
