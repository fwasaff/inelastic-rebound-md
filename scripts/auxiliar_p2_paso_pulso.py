"""
auxiliar_p2_paso_pulso.py — SCRIPT AUXILIAR de P2 (2026-10-15). EXPLORATORIO (post hoc:
se decidió tras ver la tabla [3] de auxiliar_p2_analisis_real.py).

¿La caída de ξ coincide con la salida del pulso del anillo? Para cada corrida y anillo
fijo (ancho 10, V0), compara:
  t_KE  = primera edad, tras el máximo de KE del anillo, con KE < 0.3·KE_max
  t_ξ1  = primera edad (≥ 0) con ξ₁ en el piso (≤ 1.13)
  t_ξI  = primera edad (≥ 0) con ξ_int < 0.5
Solo frames sin saturar (edad de producción). Además, la sensibilidad a la fracción
0.3 (0.2 y 0.5).

Uso: python3 scripts/auxiliar_p2_paso_pulso.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ajustar_tau_th_7v_int import xi_integral
from ajustar_tau_th_robusto import R_SAT_TOL
from auxiliar_p2_extraer_campos import funciones_produccion

_, xi_de = funciones_produccion()
ALT = ["10", "17", "28.15", "56.93", "79.03", "109", "140"]
DIR = "data/outputs/activo/p2_observables"
BASE = "data/outputs/activo/ondas_N79_profunda_h{h}_zfull"


def primera(E, m):
    k = np.where(m)[0]
    return E[k[0]] if k.size else np.nan


filas = []
print(f"{'h0':>6} {'anillo':>7} {'t_KE(0.2)':>9} {'t_KE(0.3)':>9} {'t_KE(0.5)':>9} {'t_ξ1':>6} {'t_ξI':>6}")
for h in ALT:
    c = np.load(f"{DIR}/campos_h{h}.npz"); p = np.load(f"{BASE.format(h=h)}/fig_coherencia_Cd.npz")
    idx = np.array([int(np.argmin(np.abs(c["t"] - t))) for t in p["t"]])
    t, r_f = p["t"], p["r_f"]
    sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f) - R_SAT_TOL)
    pend, inter = np.polyfit(t[~sat], r_f[~sat], 1)
    for q, rq in enumerate(c["R_EXT"]):
        E = t - (rq - inter) / pend
        ok = ~sat
        E, s2 = E[ok], c["s2"][idx][ok, q, 1]
        C = c["C"][idx][ok, q, 1, 0]
        x1 = np.array([xi_de(x) for x in C]); xI = np.array([xi_integral(x, c["d_mid"]) for x in C])
        kmax = int(np.nanargmax(s2))
        post = np.arange(E.size) > kmax
        tk = [primera(E, post & (s2 < f * s2[kmax])) for f in (0.2, 0.3, 0.5)]
        t1 = primera(E, (E >= 0) & (x1 <= 1.13)); tI = primera(E, (E >= 0) & (xI < 0.5))
        filas.append((h, rq, *tk, t1, tI))
        print(f"{h:>6} {rq:7.0f} {tk[0]:9.2f} {tk[1]:9.2f} {tk[2]:9.2f} {t1:6.2f} {tI:6.2f}")
F = np.array([f[2:] for f in filas], float)
for j, nom in ((3, "t_ξ1"), (4, "t_ξI")):
    for i, fr in ((0, 0.2), (1, 0.3), (2, 0.5)):
        ok = np.isfinite(F[:, i]) & np.isfinite(F[:, j])
        d = F[ok, j] - F[ok, i]
        print(f"{nom} − t_KE({fr}): n={ok.sum():2d}  media {d.mean():+.2f}  sd {d.std(ddof=1):.2f}  "
              f"r = {np.corrcoef(F[ok, i], F[ok, j])[0, 1]:+.2f}")
