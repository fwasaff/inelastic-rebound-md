"""
auxiliar_p2_1_sectores.py — SCRIPT AUXILIAR de P2.1 (2026-10-15). POST HOC: prueba
declarada en la adenda 2 de docs/protocolo/2026-10-15_p2_1_declaracion_previa.md
(objeciones O1/O2 de la revisión adversarial), escrita antes de ejecutar esto.

Calibra el ruido de muestreo del residuo de forma R(t) (cono {K_pk, K̄_L}) por remuestreo
de 8 sectores azimutales del anillo [15, 25], sin usar los frames tardíos como ruido.
  U95(t) = p95 de [‖K*_t − K_t‖² + α̂²‖K*_pk − K_pk‖² + β̂²‖K̄*_L − K̄_L‖²] / ‖K_t‖²
Un frame «excede» si R_obs(t) > U95(t). Primero la compuerta sintética (B, B′, C′; 10
realizaciones con las semillas de P2.1), después la MD.

Uso:  python3 scripts/auxiliar_p2_1_sectores.py [--nboot 500]
"""
import argparse
import os
import sys

import numpy as np
from scipy.optimize import nnls

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from auxiliar_p2_extraer_campos import ND
from auxiliar_p2_1_sinteticos import Geo, serie
import auxiliar_p2_sinteticos as sint
from auxiliar_p2_1_md import base_local, ALT, BASE, DIR
from ajustar_tau_th_robusto import R_SAT_TOL

NS = 8


def sector_stats(geo, P, V, cx, cy):
    """num y cnt por (sector, bin), con el sector del punto medio del par."""
    mx = 0.5 * (P[geo.I, 0] + P[geo.J, 0]) - cx
    my = 0.5 * (P[geo.I, 1] + P[geo.J, 1]) - cy
    s = ((np.arctan2(my, mx) + np.pi) / (2 * np.pi) * NS).astype(int) % NS
    idx = s * ND + geo.K
    num = np.bincount(idx, weights=np.einsum("ij,ij->i", V[geo.I], V[geo.J]),
                      minlength=NS * ND).reshape(NS, ND)
    cnt = np.bincount(idx, minlength=NS * ND).reshape(NS, ND)
    return num, cnt


def k_de(num, cnt, ok, pick=None):
    if pick is not None:
        num, cnt = num[pick].sum(0), cnt[pick].sum(0)
    else:
        num, cnt = num.sum(0), cnt.sum(0)
    return np.where(ok, num / np.maximum(cnt, 1), np.nan)


def ajuste(K, Kpk, KL, ok):
    A = np.vstack([Kpk[ok], KL[ok]]).T
    coef, r = nnls(A, K[ok])
    return r ** 2 / np.sum(K[ok] ** 2), coef


def prueba(frames, k_pk, L, trans, ok, rng, nboot):
    """frames[i] = (num, cnt). Devuelve lista (R_obs, U95) por frame de transición."""
    K = {i: k_de(*frames[i], ok) for i in frames}
    Kpk = K[k_pk]; KL = np.nanmean([K[l] for l in L], axis=0)
    out = []
    for t in trans:
        R, (a, b) = ajuste(K[t], Kpk, KL, ok)
        nrm = np.sum(K[t][ok] ** 2)
        D = np.empty(nboot)
        for j in range(nboot):
            pk = lambda: rng.integers(0, NS, NS)
            Kt = k_de(*frames[t], ok, pk()); Kp = k_de(*frames[k_pk], ok, pk())
            KLs = np.nanmean([k_de(*frames[l], ok, pk()) for l in L], axis=0)
            D[j] = (np.sum((Kt - K[t])[ok] ** 2) + a * a * np.sum((Kp - Kpk)[ok] ** 2)
                    + b * b * np.sum((KLs - KL)[ok] ** 2)) / nrm
        out.append((R, np.percentile(D, 95)))
    return np.array(out)


def veredicto(tab):
    exc = tab[:, 0] > tab[:, 1]
    return "rechazada" if exc.mean() > 0.5 else "compatible", exc.mean()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=500)
    ap.add_argument("--nreal", type=int, default=10)
    ap.add_argument("--semilla", type=int, default=20261015)
    a = ap.parse_args()
    rng = np.random.default_rng([a.semilla, 99])

    # ---------------- compuerta sintética (mismas semillas que auxiliar_p2_1_sinteticos)
    Pall, _ = sint.capa_superior()
    cx = cy = 62.31
    rall = np.hypot(Pall[:, 0] - cx, Pall[:, 1] - cy)
    m = (rall >= 15.0) & (rall <= 25.0)
    P, r = Pall[m], rall[m]
    geo = Geo(P)
    print("COMPUERTA SINTÉTICA (adenda 2)")
    res = {}
    for ic, caso in ((3, "B"), (4, "Bp"), (7, "Cp")):
        rs = np.random.default_rng([a.semilla, ic])
        vs = []
        for i in range(a.nreal):
            ts, Vs = serie(caso, P, r, rs)
            Pt = np.array([np.mean(np.sum(V * V, 1)) for V in Vs])
            k_pk = int(np.argmax(Pt)); L = [k for k in range(len(ts)) if ts[k] >= 7.0]
            trans = list(range(k_pk + 1, L[0]))
            fr = {k: sector_stats(geo, P, Vs[k], cx, cy) for k in [k_pk] + L + trans}
            tab = prueba(fr, k_pk, L, trans, geo.ok, rng, a.nboot)
            vs.append(veredicto(tab))
        cl = [v[0] for v in vs]
        res[caso] = cl
        print(f"  {caso:<3} compatible {cl.count('compatible')/len(cl):.2f}  rechazada "
              f"{cl.count('rechazada')/len(cl):.2f}   fracción de frames que exceden: "
              + " ".join(f"{v[1]:.2f}" for v in vs), flush=True)
    pasa = (res["B"].count("compatible") >= 0.7 * a.nreal and res["Bp"].count("compatible") >= 0.7 * a.nreal
            and res["Cp"].count("rechazada") >= 0.7 * a.nreal)
    print(f"  ⇒ compuerta {'PASA' if pasa else 'NO PASA (MD solo descriptiva)'}")

    # ---------------- MD
    print("\nMD, anillo [15,25]")
    cuenta = {}
    for h in ALT:
        c = np.load(f"{DIR}/capa_h{h}.npz", allow_pickle=True)
        p = np.load(f"{BASE.format(h=h)}/fig_coherencia_Cd.npz")
        tc, X, cxm, cym = c["t"], c["X"], float(c["cx"]), float(c["cy"])
        idx = np.array([int(np.argmin(np.abs(tc - t))) for t in p["t"]])
        t, r_f = p["t"], p["r_f"]
        sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f) - R_SAT_TOL)
        pend, inter = np.polyfit(t[~sat], r_f[~sat], 1)
        edad = t - (25.0 - inter) / pend
        usar = np.where(~sat & (edad >= -1.0))[0]
        LV = {i: base_local(X[idx[i]], cxm, cym) for i in usar}
        dentro6 = edad[usar] <= 6.0
        Pt = {i: None for i in usar}
        fr, oks = {}, None
        for i in usar:
            Pp, rr, V = LV[i]
            mm = (rr >= 15.0) & (rr <= 25.0)
            g = Geo(Pp[mm])
            fr[i] = sector_stats(g, Pp[mm], V[mm], cxm, cym)
            Pt[i] = float(np.mean(np.sum(V[mm] ** 2, 1)))
            oks = g.ok if oks is None else (oks & g.ok)
        cand = usar[dentro6]
        k_pk = cand[int(np.argmax([Pt[i] for i in cand]))]
        L = [i for i in usar if edad[i] >= 4.0]
        trans = [i for i in usar if k_pk < i < L[0]]
        tab = prueba(fr, k_pk, L, trans, oks, rng, a.nboot)
        v = veredicto(tab)
        cuenta[v[0]] = cuenta.get(v[0], 0) + 1
        print(f"  h{h:<6} n={len(trans):2d}  frames que exceden {v[1]:.2f} ⇒ {v[0]}   "
              f"R_obs mediana {np.median(tab[:,0]):.3f}  U95 mediana {np.median(tab[:,1]):.3f}", flush=True)
    print("  REGLA (≥ 5/7):", cuenta,
          "⇒", "B (formas fijas) RECHAZADA con ruido calibrado" if cuenta.get("rechazada", 0) >= 5
          else "forma compatible con fija" if cuenta.get("compatible", 0) >= 5 else "NO CONCLUYENTE",
          "" if pasa else "(solo descriptivo: la compuerta no pasó)")


if __name__ == "__main__":
    main()
