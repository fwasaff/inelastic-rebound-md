"""
analizar_fuerza_fina.py — D-014: Hunter con la fuerza de contacto directa muestreada cada paso.

Declaracion previa: docs/protocolo/2026-12-14_fuerza_fina_declaracion_previa.md (sha256 b347c403d496...).
Corridas: data/outputs/activo/fuerza_fina/S24f_h*/{bounce.dat, fuerza_fina.dat}  (24x24x14).
Controles: C4 (muestreo 1 vs 2 pasos, < 2 %), C5 (alpha_surf vs S24_* original, |d| < 0.005),
           C2' (FFT vs Parseval, < 1 %).
Estimadores: W_full (todo el espectro) y W_low (w <= c_L/a = 4.77). Regla P1' de la declaracion.

Uso: python3 scripts/analizar_fuerza_fina.py
Salida: stdout + resultados/superficie/fuerza_fina.log
"""
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parent.parent
BASE = ROOT / "data/outputs/activo/fuerza_fina"
ORIG = ROOT / "data/outputs/activo/recalculo_superficie"
LOG = ROOT / "resultados/superficie/fuerza_fina.log"
G, N = 0.026, 79
M = float(N)
CL, A_CONT = 9.534, 2.0
WC = CL / A_CONT
# medio isotropo de Voigt (D-013): nu = 1/4, beta = 0.5374
C11, C12, C44, RHO = 97.72, 55.63, 55.63, 1.075
_K = (C11 + 2 * C12) / 3
_mu = (C11 - C12 + 3 * C44) / 5
E_V = 9 * _K * _mu / (3 * _K + _mu)
C0 = np.sqrt(E_V / RHO)
KFAC = 8 * 0.5374 * 1.25 * np.sqrt((1 - 0.0625) / 0.5) / (RHO * C0 ** 3)
# frecuencia maxima aproximada de la red (resortes centrales a primeros vecinos, fcc: w = sqrt(8k/m))
_r = 1.5496 / np.sqrt(2)
_k = 4 * (156 / _r ** 14 - 42 / _r ** 8)
W_RED = np.sqrt(8 * _k)
HS = ["11.03", "18.64", "28.15", "41.47", "58.6", "79.53"]

lines = []


def out(s=""):
    print(s)
    lines.append(s)


def cargar(path):
    d = np.loadtxt(path, comments="#")
    _, i = np.unique(d[:, 0], return_index=True)
    return d[i]


def particion(d):
    Z, KS, PE = d[:, 1], d[:, 9], d[:, 10]
    mins, _ = find_peaks(-Z, prominence=0.5, distance=50)
    maxs, _ = find_peaks(Z, prominence=0.5, distance=50)
    z0 = Z[mins].mean()
    h0 = Z[0] - z0
    E0 = N * G * h0
    i = maxs[0]
    return dict(v=np.sqrt(2 * G * h0), E0=E0,
                a_surf=((KS[i] + PE[i]) - (KS[0] + PE[0])) / E0)


def espectro(t, F, pad=8):
    dt = t[1] - t[0]
    n = len(F) * pad
    sp = np.fft.rfft(F, n=n) * dt / (2 * np.pi)
    w = 2 * np.pi * np.fft.rfftfreq(n, dt)
    return w, w ** 2 * np.abs(sp) ** 2


def integ(w, d, wmax=np.inf):
    m = w <= wmax
    return np.trapezoid(d[m], w[m])


def ajuste(v, R):
    x, y = np.log(v), np.log(R)
    X = np.vstack([np.ones_like(x), x]).T
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ c
    s2 = r @ r / (len(x) - 2)
    return c[1], np.sqrt((s2 * np.linalg.inv(X.T @ X))[1, 1])


def veredicto(s, se):
    if abs(s) < 2 * se and abs(s) < 0.2:
        return "LINEAL"
    if s > 0 and s > 2 * se:
        return "EXCESO QUE CRECE CON v"
    if s < 0 and abs(s) > 2 * se:
        return "DEFICIT QUE CRECE CON v"
    return "NO DETERMINADO"


out("D-014: Hunter con fuerza directa cada paso (24x24x14). Declaracion sha256 b347c403d496...")
out(f"Voigt: E={E_V:.2f} C0={C0:.3f} K={KFAC:.4e}; w_c = c_L/a = {WC:.2f}; "
    f"w_max red (aprox. 1os vecinos) = {W_RED:.1f} 1/tau\n")

R = {}
for h in HS:
    d = BASE / f"S24f_h{h}"
    if not (d / "DONE").exists():
        out(f"  h0={h}: falta (sin DONE)")
        continue
    b = cargar(d / "bounce.dat")
    f = cargar(d / "fuerza_fina.dat")
    p = particion(b)
    po = particion(cargar(ORIG / f"S24_h{h}/bounce.dat"))
    t, F = f[:, 0], f[:, 6]
    w, dens = espectro(t, F)
    Wf = KFAC * integ(w, dens)
    Wl = KFAC * integ(w, dens, WC)
    dF = np.gradient(F, t)
    Wp = KFAC * np.trapezoid(dF ** 2, t) / (4 * np.pi)
    w2, dens2 = espectro(t[::2], F[::2])
    Wf2 = KFAC * integ(w2, dens2)
    tot = integ(w, dens)
    R[h] = dict(v=p["v"], E0=p["E0"], a=p["a_surf"], a_orig=po["a_surf"], Wf=Wf, Wl=Wl,
                c2=Wf / Wp - 1, c4=Wf2 / Wf - 1,
                f_wc=1 - integ(w, dens, WC) / tot, f_20=1 - integ(w, dens, 20) / tot,
                f_red=1 - integ(w, dens, W_RED) / tot, Fmax=F.max())

if not R:
    raise SystemExit("sin corridas completas")

c4 = max(abs(r["c4"]) for r in R.values())
c5 = max(abs(r["a"] - r["a_orig"]) for r in R.values())
c2 = max(abs(r["c2"]) for r in R.values())
out(f"[C4] muestreo 1 vs 2 pasos: max |dW|/W = {c4:.2e} (< 2e-2): {'PASA' if c4 < 2e-2 else 'FALLA'}")
out(f"[C5] alpha_surf vs S24 original: max |d| = {c5:.4f} (< 0.005): {'PASA' if c5 < 5e-3 else 'FALLA'}")
out(f"[C2'] FFT vs Parseval: max = {c2:.2e} (< 1e-2): {'PASA' if c2 < 1e-2 else 'FALLA'}")

out(f"\n{'h0':>6} {'v':>6} {'a_surf':>7} {'a_orig':>7} {'Wfull/E0':>8} {'Wlow/E0':>8} {'R_full':>6} "
    f"{'R_low':>6} {'f>w_c':>6} {'f>20':>6} {'f>w_red':>7} {'F_max':>6}")
for h, r in R.items():
    out(f"{h:>6} {r['v']:6.3f} {r['a']:7.3f} {r['a_orig']:7.3f} {r['Wf']/r['E0']:8.4f} "
        f"{r['Wl']/r['E0']:8.4f} {r['a']/(r['Wf']/r['E0']):6.2f} {r['a']/(r['Wl']/r['E0']):6.2f} "
        f"{r['f_wc']:6.3f} {r['f_20']:6.3f} {r['f_red']:7.3f} {r['Fmax']:6.1f}")

if len(R) == 6:
    out("\nP1'. log R = a + s log v")
    res = {}
    for etiqueta, vmax in [("6 alturas (principal)", 9), ("bola solida v<=1.72", 1.72)]:
        rr = [r for r in R.values() if r["v"] <= vmax + 1e-3]
        v = np.array([r["v"] for r in rr])
        for key, W in [("R_full", "Wf"), ("R_low", "Wl")]:
            Rv = np.array([r["a"] / (r[W] / r["E0"]) for r in rr])
            s, se = ajuste(v, Rv)
            res[(etiqueta, key)] = veredicto(s, se)
            out(f"  {etiqueta:22s} {key:6s} n={len(rr)} s = {s:+.3f} +- {se:.3f} -> {res[(etiqueta, key)]}")
        a, b = res[(etiqueta, "R_full")], res[(etiqueta, "R_low")]
        out(f"  => {etiqueta}: " + (a if a == b else "DEPENDE DE LA BANDA DE FRECUENCIAS (no se elige)"))

LOG.parent.mkdir(parents=True, exist_ok=True)
LOG.write_text("\n".join(lines) + "\n")
print(f"\n[log] {LOG}")
