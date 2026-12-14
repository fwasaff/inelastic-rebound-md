"""
auxiliar_p2_campo_tardio.py — SCRIPT AUXILIAR de P2 (2026-10-15). EXPLORATORIO: responde
la objeción O1 de la revisión adversarial (§7 del informe P2).

¿El campo que queda tras el paso del pulso (edad >= 4 τ) es estadísticamente
indistinguible del ruido blanco? Para cada corrida y anillo (ancho 10, V0) con
frames a edad >= 4 τ sin saturar, z(d) = C_MD(d) / sd_B3(d), donde sd_B3 es la
desviación entre realizaciones de C(d) en ruido blanco (sinteticos_estatico.npz).
Criterio (de la revisión): todos |z| < 3 ⇒ compatible con ruido; |z| > 5 en la
mayoría de corridas ⇒ campo estructurado.
Uso: python3 scripts/auxiliar_p2_campo_tardio.py
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ajustar_tau_th_robusto import R_SAT_TOL

DIR = "data/outputs/activo/p2_observables"
BASE = "data/outputs/activo/ondas_N79_profunda_h{h}_zfull"
S = np.load(f"{DIR}/sinteticos_estatico.npz")
sd = S["B3_ruido__Csd"]                      # (3 anillos, ND)
for h in ["10", "17", "28.15", "56.93", "79.03", "109", "140"]:
    c = np.load(f"{DIR}/campos_h{h}.npz"); p = np.load(f"{BASE.format(h=h)}/fig_coherencia_Cd.npz")
    idx = np.array([int(np.argmin(np.abs(c["t"] - t))) for t in p["t"]])
    t, r_f = p["t"], p["r_f"]
    sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f) - R_SAT_TOL)
    pend, inter = np.polyfit(t[~sat], r_f[~sat], 1)
    d = c["d_mid"]
    for q, rq in enumerate(c["R_EXT"]):
        E = t - (rq - inter) / pend
        ok = ~sat & (E >= 4.0)
        if ok.sum() == 0:
            continue
        Z = c["C"][idx][ok, q, 1, 0, :] / sd[q]
        zmax = np.nanmax(np.abs(Z), axis=1)
        Cm = np.nanmean(c["C"][idx][ok, q, 1, 0, :], axis=0)
        k = np.nanargmax(np.abs(Cm))
        print(f"h{h:<6} anillo {rq:.0f}: frames {ok.sum():2d}  max|z| por frame: mediana {np.median(zmax):5.1f} "
              f"mín {zmax.min():5.1f}  frac(|z|>5) {np.mean(zmax>5):.2f}   |C| medio máx {Cm[k]:+.2f} en d={d[k]:.2f}")
