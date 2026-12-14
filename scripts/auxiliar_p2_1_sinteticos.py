"""
auxiliar_p2_1_sinteticos.py — SCRIPT AUXILIAR de P2.1 (2026-10-15). No forma parte de la
cadena del proyecto. Diseño, predicciones y compuerta declarados ANTES en
docs/protocolo/2026-10-15_p2_1_declaracion_previa.md (§2, §4).

Series temporales sintéticas en el anillo [15, 25] (posiciones reales de la capa
superior, 40 frames cada 0.25 τ, 20 realizaciones por caso) para los mecanismos
A, A2, E, B, B′, C, D y C′ (adenda 1). A cada serie se le aplica:
  - ξ₁ de producción (correlacion/xi_de extraídas por AST; vía rápida validada en P2);
  - el procedimiento del subrogado de mezcla (§3 de la declaración), idéntico al
    que se usará en la MD (funciones subrogado() y clasificar(), importadas por
    auxiliar_p2_1_md.py);
  - los diagnósticos R(t) (cono de dos formas, NNLS), w_eff (ocupación radial) y, en
    E, la correlación temporal ⟨V(t)·V(0)⟩/√(P(t)P(0)).

Uso:  python3 scripts/auxiliar_p2_1_sinteticos.py [--nreal 20]
Salida: data/outputs/activo/p2_1_dilucion/sinteticos.npz y resumen por stdout.
"""
import argparse
import os
import sys

import numpy as np
from scipy.optimize import nnls

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from auxiliar_p2_extraer_campos import funciones_produccion, pares, d_mid, ND, MIN_PARES
import auxiliar_p2_sinteticos as sint

_, xi_de = funciones_produccion()
PISO = 1.125


# ------------------------------------------------------------- estadísticos por anillo
class Geo:
    """Pares precalculados de un conjunto de posiciones fijas."""
    def __init__(self, P):
        self.P = P
        self.I, self.J, self.K = pares(P)
        self.cnt = np.bincount(self.K, minlength=ND)
        self.ok = self.cnt >= MIN_PARES

    def stats(self, V):
        """(C_amp, K, P): C de producción, K(d) = ⟨V_i·V_j⟩ por bin, P = ⟨|V|²⟩."""
        num = np.bincount(self.K, weights=np.einsum("ij,ij->i", V[self.I], V[self.J]),
                          minlength=ND)
        w = np.linalg.norm(V, axis=1)
        den = np.bincount(self.K, weights=w[self.I] * w[self.J], minlength=ND)
        with np.errstate(invalid="ignore", divide="ignore"):
            C = np.where(self.ok, num / np.maximum(den, 1e-30), np.nan)
            K = np.where(self.ok, num / np.maximum(self.cnt, 1), np.nan)
        return C, K, float(np.mean(np.sum(V * V, axis=1)))


def subrogado(geo_de, V_de, P_de, k_pk, L, trans):
    """Procedimiento declarado (§3). geo_de(t) -> Geo del frame t; V_de(k, t) -> campo del
    frame k en los átomos del anillo del frame t; P_de(k, t) -> potencia de ese campo.
    Devuelve, por frame de transición, (ξ₁ medido, mín, mediana, máx de ξ₁_sur)."""
    out = []
    ks = [k for k in (k_pk - 1, k_pk, k_pk + 1) if k not in L and 0 <= k]
    for t in trans:
        g = geo_de(t)
        Ct, _, Pt = g.stats(V_de(t, t))
        x_med = xi_de(Ct)
        xs = []
        for k in ks:
            for l in L:
                Pk, Pl = P_de(k, t), P_de(l, t)
                w = np.clip((Pt - Pl) / (Pk - Pl), 0, 1) if Pk != Pl else 1.0
                Vs = np.sqrt(w) * V_de(k, t) + np.sqrt(1 - w) * V_de(l, t)
                xs.append(xi_de(g.stats(Vs)[0]))
        xs = np.array(xs, float)
        out.append((x_med, np.nanmin(xs), np.nanmedian(xs), np.nanmax(xs)))
    return np.array(out, float)


def clasificar(tab):
    """'dentro' / 'más rápido' / 'más lento' / 'mixto' / 'sin datos' (regla §3)."""
    if tab.size == 0:
        return "sin datos", 0, 0, 0, 0
    x, lo, med, hi = tab.T
    piso = np.isclose(x, PISO) & np.isclose(lo, PISO) & np.isclose(hi, PISO)
    x, lo, hi = x[~piso], lo[~piso], hi[~piso]
    n = x.size
    if n == 0:
        return "sin datos", 0, 0, 0, 0
    dentro = np.sum((x >= lo) & (x <= hi)); abajo = np.sum(x < lo); arriba = np.sum(x > hi)
    if dentro >= 0.7 * n:
        c = "dentro"
    elif abajo > n / 2:
        c = "más rápido"
    elif arriba > n / 2:
        c = "más lento"
    else:
        c = "mixto"
    return c, n, int(dentro), int(abajo), int(arriba)


def residuo_cono(K, Kpk, KL):
    ok = np.isfinite(K) & np.isfinite(Kpk) & np.isfinite(KL)
    A = np.vstack([Kpk[ok], KL[ok]]).T
    _, r = nnls(A, K[ok])
    return r ** 2 / max(np.sum(K[ok] ** 2), 1e-300)


def ocupacion(r, V):
    rb = np.floor(r).astype(int)
    Pr = np.bincount(rb - rb.min(), weights=np.sum(V * V, axis=1))
    return Pr.sum() ** 2 / max(np.sum(Pr ** 2), 1e-300)


# ------------------------------------------------------------- campos
class RFF:
    """Campo gaussiano congelado: k0 ~ N(0, I) escalado por 1/ℓ (fases fijas)."""
    def __init__(self, rng, M=2000, anillo_lam=None):
        self.k0 = [rng.normal(size=(M, 2)) for _ in range(3)]
        if anillo_lam is not None:
            for c in range(3):
                th = rng.uniform(0, 2 * np.pi, M)
                self.k0[c] = (2 * np.pi / anillo_lam) * np.stack([np.cos(th), np.sin(th)], 1)
        self.ph = [rng.uniform(0, 2 * np.pi, M) for _ in range(3)]
        self.M = M
        self.isotropo = anillo_lam is not None

    def __call__(self, P, ell=1.0):
        k = (lambda c: self.k0[c]) if self.isotropo else (lambda c: self.k0[c] / ell)
        return np.stack([np.sqrt(2 / self.M) * np.cos(P @ k(c).T + self.ph[c]).sum(1)
                         for c in range(3)], axis=1)


def serie(caso, P, r, rng, nt=40, dt=0.25):
    ts = np.arange(nt) * dt
    sig = lambda t, t0=4.0, w=0.6: 1 / (1 + np.exp((t - t0) / w))
    if caso == "A":
        S = RFF(rng)(P, 3.0)
        return ts, [np.exp(-t / 1.5) * S for t in ts]
    if caso == "A2":
        Ss = [RFF(rng)(P, 3.0) for _ in range(5)]
        out = []
        for t in ts:
            c = rng.normal(size=5); c /= np.linalg.norm(c)
            out.append(sum(ci * Si for ci, Si in zip(c, Ss)))
        return ts, out
    if caso == "E":
        S1, S2 = RFF(rng)(P, 3.0), RFF(rng)(P, 3.0)
        th = (np.pi / 2) * (1 - sig(ts))
        return ts, [np.cos(a) * S1 + np.sin(a) * S2 for a in th]
    fc = 0.05 + 0.85 * sig(ts)
    amp = np.sqrt(fc / (1 - fc))          # adenda 1: potencia de N fija (= potencia de S)
    if caso in ("B", "Bp"):
        S = RFF(rng)(P, 3.0)
        out = []
        for a_ in amp:
            N = rng.normal(size=S.shape) if caso == "B" else RFF(rng, anillo_lam=4.0)(P)
            out.append(a_ * S + N)
        return ts, out
    if caso == "Cp":                      # adenda 1: cambio de escala con la potencia de B
        F = RFF(rng)
        ell = 3.0 - 2.0 * (1 - sig(ts))
        return ts, [a_ * F(P, l) + rng.normal(size=(P.shape[0], 3)) for a_, l in zip(amp, ell)]
    if caso == "C":
        F = RFF(rng)
        ell = 3.0 - 2.0 * (1 - sig(ts))
        return ts, [np.sqrt(0.9) * F(P, l) + np.sqrt(0.1) * rng.normal(size=(P.shape[0], 3))
                    for l in ell]
    if caso == "D":
        S = RFF(rng)(P, 3.0)
        out = []
        for t in ts:
            env = np.exp(-0.5 * ((r - (5.0 + 6.0 * t)) / 4.0) ** 2)
            out.append(env[:, None] * S + np.sqrt(0.1) * rng.normal(size=S.shape))
        return ts, out
    raise ValueError(caso)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nreal", type=int, default=20)
    ap.add_argument("--semilla", type=int, default=20261015)
    ap.add_argument("--out", default="data/outputs/activo/p2_1_dilucion")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    Pall, _ = sint.capa_superior()
    cx = cy = 62.31
    rall = np.hypot(Pall[:, 0] - cx, Pall[:, 1] - cy)
    m = (rall >= 15.0) & (rall <= 25.0)
    P, r = Pall[m], rall[m]
    geo = Geo(P)
    print(f"anillo [15,25]: {P.shape[0]} átomos")
    guard = {}
    for ic, caso in enumerate(("A", "A2", "E", "B", "Bp", "C", "D", "Cp")):
        rng = np.random.default_rng([a.semilla, ic])          # semilla fija por caso
        clases, X1, RR, WE, TC, RA = [], [], [], [], [], []
        for i in range(a.nreal):
            ts, Vs = serie(caso, P, r, rng)
            St = [geo.stats(V) for V in Vs]
            Pt = np.array([s[2] for s in St])
            x1 = np.array([xi_de(s[0]) for s in St])
            k_pk = int(np.argmax(Pt))
            L = [k for k in range(len(ts)) if ts[k] >= 7.0]
            trans = [k for k in range(k_pk + 1, L[0])]
            tab = subrogado(lambda t: geo, lambda k, t: Vs[k], lambda k, t: Pt[k], k_pk, L, trans)
            clases.append(clasificar(tab))
            KL = np.nanmean([St[l][1] for l in L], axis=0)
            R = np.array([residuo_cono(s[1], St[k_pk][1], KL) for s in St])
            RL = R[L]
            X1.append(x1); RR.append(R / max(np.median(RL), 1e-12)); RA.append(R)
            WE.append([ocupacion(r, V) for V in Vs])
            V0 = Vs[0]
            TC.append([np.mean(np.sum(V * V0, 1)) / np.sqrt(np.mean(np.sum(V * V, 1)) *
                                                           np.mean(np.sum(V0 * V0, 1))) for V in Vs])
        cl = [c[0] for c in clases]
        frec = {k: cl.count(k) / len(cl) for k in ("dentro", "más rápido", "más lento", "mixto", "sin datos")}
        X1 = np.array(X1); RR = np.array(RR); RA = np.array(RA); WE = np.array(WE); TC = np.array(TC)
        print(f"\n[{caso}] clasificación del subrogado ({a.nreal} realizaciones): "
              + ", ".join(f"{k} {v:.2f}" for k, v in frec.items() if v > 0))
        print(f"   n frames de transición evaluables (mediana) = {np.median([c[1] for c in clases]):.0f}")
        sel = [0, 8, 12, 16, 20, 24, 28, 39]
        print("   t      " + " ".join(f"{ts[k]:6.2f}" for k in sel))
        print("   ξ₁     " + " ".join(f"{np.nanmean(X1[:, k]):6.2f}" for k in sel))
        print("   sd ξ₁  " + " ".join(f"{np.nanstd(X1[:, k]):6.2f}" for k in sel))
        print("   R/R_L  " + " ".join(f"{np.nanmedian(RR[:, k]):6.1f}" for k in sel))
        print("   R      " + " ".join(f"{np.nanmedian(RA[:, k]):6.3f}" for k in sel))
        print("   w_eff  " + " ".join(f"{np.nanmean(WE[:, k]):6.1f}" for k in sel))
        if caso == "E":
            print("   corr_t " + " ".join(f"{np.nanmean(TC[:, k]):6.2f}" for k in sel))
        guard[caso] = dict(X1=X1, RR=RR, RA=RA, WE=WE, TC=TC, ts=ts,
                           clases=np.array([c[0] for c in clases]),
                           conteos=np.array([c[1:] for c in clases]))
    plano = {f"{c}__{k}": v for c, d in guard.items() for k, v in d.items()}
    np.savez(f"{a.out}/sinteticos.npz", **plano)
    ok_B = all(np.mean(guard[c]["clases"] == "dentro") >= 0.7 for c in ("B", "Bp"))
    ok_C = np.mean(guard["Cp"]["clases"] == "más rápido") >= 0.7
    print(f"\nCOMPUERTA (§4 + adenda 1): B y B′ 'dentro' ≥ 70 %: {ok_B};  C′ 'más rápido' ≥ 70 %: {ok_C}"
          f"  ⇒ contraste con la MD {'PERMITIDO' if ok_B and ok_C else 'NO PERMITIDO (solo descriptivo)'}")


if __name__ == "__main__":
    main()
