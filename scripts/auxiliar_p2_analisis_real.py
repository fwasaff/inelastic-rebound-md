"""
auxiliar_p2_analisis_real.py — SCRIPT AUXILIAR de la etapa P2 (2026-10-15).
No forma parte de la cadena de análisis del proyecto. Declaración previa:
docs/protocolo/2026-10-15_p2_declaracion_previa.md (§3 y §4).

Lee data/outputs/activo/p2_observables/campos_h*.npz (de
auxiliar_p2_extraer_campos.py) y los .npz de producción, y calcula:
  [1] validación: V0 frente a C_X de fig_coherencia_Cd.npz; r_f(15 %) frente a r_f
  [2] τ_th con el Tobit existente para cada variante (V0–V4), ancho de anillo
      (5/10/15σ) y dmax (6/10/15σ), con la MISMA edad y los mismos frames que
      producción; exponentes b (frente a ε) y b′ (de τ/τ_c), solo descriptivos
  [3] descriptivo: f_mean, f_axi y KE del anillo frente a la edad
  [4] Bochner: S(k) de la covarianza normalizada (V2), anillo [15, 25]
  [5] frente de energía: umbrales del 10, 15, 20 y 30 %; ventana; modelos M1/M2/M3;
      máximo de KE fuera del cráter; τ_th con la edad de cada umbral y de la recta común

Uso:  python3 scripts/auxiliar_p2_analisis_real.py [--nboot 100] [--fig docs/auditoria/fig_p2_real.png]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ajustar_tau_th_censurado as cen
from ajustar_tau_th_7v_int import xi_integral
from ajustar_tau_th_robusto import R_SAT_TOL, v_impacto
from auxiliar_p2_extraer_campos import funciones_produccion, ND, MIN_PARES

ALTURAS = ["10", "17", "28.15", "56.93", "79.03", "109", "140"]
SOLIDO = {"10", "17", "28.15", "56.93"}
BASE = "data/outputs/activo/ondas_N79_profunda_h{h}_zfull"
DIR = "data/outputs/activo/p2_observables"
M_BOLA, G = 79, 0.026
UMBRALES = (0.10, 0.15, 0.20, 0.30)
_, xi_de = funciones_produccion()


# ------------------------------------------------------------ τ_c (como en P1)
def tau_c(h):
    """τ_eff(F_rec) con la ventana del 1 % (definición principal de P1, D-003)."""
    d = np.loadtxt(f"{BASE.format(h=h)}/bounce.dat", comments="#")
    t, vz = d[:, 0], d[:, 2]
    F = M_BOLA * np.gradient(vz, t) + M_BOLA * G
    k = int(np.argmax(F)); u = 0.01 * F[k]
    i = k
    while i > 0 and F[i - 1] > u:
        i -= 1
    j = k
    while j < len(F) - 1 and F[j + 1] > u:
        j += 1
    f = F[i:j + 1]; dt = t[1] - t[0]
    return (f.sum() * dt) ** 2 / (np.sum(f ** 2) * dt)


# ------------------------------------------------------------ utilidades
def frente(perfil, r_mid, u):
    r_f = np.full(perfil.shape[0], np.nan)
    for i, p in enumerate(perfil):
        if np.all(np.isnan(p)):
            continue
        s = np.where(p >= u * np.nanmax(p))[0]
        if s.size:
            r_f[i] = r_mid[s[-1]]
    return r_f


def recta(t, r_f, valido):
    sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f[valido]) - R_SAT_TOL)
    b = valido & ~sat
    pend, inter = np.polyfit(t[b], r_f[b], 1)
    return pend, inter, sat


def ajustar_tau(edad, xi, estimador, nboot, rng, L=1.125, piso_cruce=1.0957326681266741):
    if estimador == "cruce":
        cen.L_CENSURA = L
        piso = piso_cruce
    else:
        cen.L_CENSURA = -1e9
        piso = float(np.median(xi[edad >= 4.0])) if np.any(edad >= 4.0) else 0.0
    ok = np.isfinite(xi)
    if ok.sum() < 6:
        return dict(tau=np.nan, tau_err=np.nan, xi0=np.nan, n=0)
    if nboot:
        r = cen.tobit_boot(edad[ok], xi[ok], piso, nboot, rng)
    else:
        r = cen.tobit(edad[ok], xi[ok], piso)
        if r is not None:
            r["tau_err"] = np.nan
    cen.L_CENSURA = 1.125
    return r if r is not None else dict(tau=np.nan, tau_err=np.nan, xi0=np.nan, n=0)


def ajuste_pot(x, y, sy):
    """y = c + m x ponderado; devuelve (m, σ_m)."""
    ok = np.isfinite(y) & np.isfinite(sy) & (sy > 0)
    x, y, sy = x[ok], y[ok], sy[ok]
    if x.size < 3:
        return np.nan, np.nan
    w = 1 / sy ** 2
    X = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    m, c = cov @ X.T @ (w * y)
    return m, np.sqrt(cov[0, 0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=100)
    ap.add_argument("--semilla", type=int, default=20261015)
    ap.add_argument("--fig", default="docs/auditoria/fig_p2_real.png")
    a = ap.parse_args()
    rng = np.random.default_rng(a.semilla)

    R = {}
    for h in ALTURAS:
        c = dict(np.load(f"{DIR}/campos_h{h}.npz"))
        p = dict(np.load(f"{BASE.format(h=h)}/fig_coherencia_Cd.npz"))
        c["v"] = v_impacto(f"{BASE.format(h=h)}/bounce.dat", float(c["t_imp"]))
        c["tau_c"] = tau_c(h)
        c["prod"] = p
        R[h] = c
    d_mid = R[ALTURAS[0]]["d_mid"]
    L_CENS = float(d_mid[4])                      # 1.125 = primer bin válido

    # ---------------------------------------------------------------- [1]
    print("=" * 90)
    print("[1] Validación de la extracción frente a producción (fig_coherencia_Cd.npz)")
    print("=" * 90)
    for h in ALTURAS:
        c, p = R[h], R[h]["prod"]
        idx = [int(np.argmin(np.abs(c["t"] - t))) for t in p["t"]]
        assert np.allclose(c["t"][idx], p["t"])
        dC = np.nanmax(np.abs(c["C"][idx][:, :, 1, 0, :].transpose(1, 0, 2) - p["C_X"]))
        rf = frente(c["perfil"][idx], c["r_mid"], 0.15)
        print(f"  h{h:<6} v={c['v']:.3f} τ_c={c['tau_c']:.3f}  frames={len(idx)}  "
              f"max|ΔC| V0={dC:.1e}  max|Δr_f|={np.nanmax(np.abs(rf - p['r_f'])):.1e}")
        c["idx"] = np.array(idx)

    # ---------------------------------------------------------------- edad de producción
    def edades(h, u=0.15, linea=None):
        """Edad por anillo con los frames de producción; recta del umbral u."""
        c = R[h]; idx = c["idx"]; t = c["t"][idx]
        r_f15 = R[h]["prod"]["r_f"]
        sat15 = np.isfinite(r_f15) & (r_f15 >= np.nanmax(r_f15) - R_SAT_TOL)
        if linea is None:
            r_fu = frente(c["perfil"], c["r_mid"], u)
            val = np.isfinite(r_fu) & (r_fu - 10.0 > 5.0)
            pend, inter, _ = recta(c["t"], r_fu, val)
        else:
            pend, inter = linea
        return [t - (rq - inter) / pend for rq in c["R_EXT"]], sat15, (pend, inter)

    def serie(h, w, var, est, dmax=15.0):
        c = R[h]
        C = c["C"][c["idx"]][:, :, w, var, :]          # (frames, anillos, ND)
        if dmax < 15:
            C = np.where(d_mid <= dmax, C, np.nan)
        f = xi_de if est == "cruce" else (lambda x: xi_integral(x, d_mid))
        return np.array([[f(C[i, q]) for i in range(C.shape[0])] for q in range(3)])

    def tau_de(h, w, var, est, dmax=15.0, u=0.15, linea=None, nboot=0, edad_max=6.0):
        E, sat, _ = edades(h, u, linea)
        X = serie(h, w, var, est, dmax)
        ee, xx = [], []
        for q in range(3):
            ok = np.isfinite(X[q]) & (E[q] >= 0) & ~sat & (E[q] <= edad_max)
            ee.append(E[q][ok]); xx.append(X[q][ok])
        return ajustar_tau(np.concatenate(ee), np.concatenate(xx), est, nboot, rng, L=L_CENS)

    v = np.array([R[h]["v"] for h in ALTURAS])
    tc = np.array([R[h]["tau_c"] for h in ALTURAS])
    eps = v ** 2

    def exps(taus, errs, sel=None):
        sel = np.ones(len(ALTURAS), bool) if sel is None else sel
        y = np.log(taus); sy = errs / taus
        b, be = ajuste_pot(np.log(eps[sel]), y[sel], sy[sel])
        bp, bpe = ajuste_pot(np.log(eps[sel]), (y - np.log(tc))[sel], sy[sel])
        return -b, be, -bp, bpe

    # ---------------------------------------------------------------- [2]
    print("\n" + "=" * 90)
    print(f"[2] τ_th por variante (Tobit existente; bootstrap {a.nboot}); edad ≤ 6 τ; "
          "misma edad y frames que producción")
    print("=" * 90)
    VN = ["V0 prod", "V1 −media", "V2 cov", "V3 v_z", "V4 −axisim"]
    W = {0: "5", 1: "10", 2: "15"}
    filas = []
    casos = [(1, k, e, 15.0) for k in range(5) for e in ("cruce", "integral")]
    casos += [(w, 0, e, 15.0) for w in (0, 2) for e in ("cruce", "integral")]
    casos += [(1, 0, "integral", dm) for dm in (6.0, 10.0)]
    casos += [(1, 1, "integral", dm) for dm in (6.0, 10.0)]
    for (w, var, est, dm) in casos:
        res = [tau_de(h, w, var, est, dm, nboot=a.nboot) for h in ALTURAS]
        tau = np.array([r["tau"] for r in res]); te = np.array([r["tau_err"] for r in res])
        xi0 = np.array([r["xi0"] for r in res])
        b, be, bp, bpe = exps(tau, te)
        bs, bse, bps, bpse = exps(tau, te, np.array([h in SOLIDO for h in ALTURAS]))
        filas.append((w, var, est, dm, tau, te, xi0, b, be, bp, bpe, bps, bpse))
        print(f"\n  {VN[var]:<11} ancho {W[w]:>2} {est:<8} dmax {dm:4.1f}")
        print("    τ   : " + "  ".join(f"{x:5.2f}±{e:4.2f}" for x, e in zip(tau, te)))
        print("    ξ0  : " + "  ".join(f"{x:5.2f}" for x in xi0))
        print("    τ/τc: " + "  ".join(f"{x:5.2f}" for x in tau / tc)
              + f"   CV {np.nanstd(tau/tc)/np.nanmean(tau/tc):.2f} (τ solo: {np.nanstd(tau)/np.nanmean(tau):.2f})")
        print(f"    b  = {b:+.3f} ± {be:.3f} ({b/be:+.1f}σ)   b′ = {bp:+.3f} ± {bpe:.3f} "
              f"({bp/bpe:+.1f}σ)   b′ sólido4 = {bps:+.3f} ± {bpse:.3f}")

    # ---------------------------------------------------------------- [3]
    print("\n" + "=" * 90)
    print("[3] Descriptivo por anillo (ancho 10): edad, ξ₁ y ξ_int (V0, V1), f_mean, f_axi, KE/KE_max")
    print("=" * 90)
    desc = {}
    for h in ("10", "28.15", "140"):
        c = R[h]; E, sat, _ = edades(h)
        idx = c["idx"]
        X1 = serie(h, 1, 0, "cruce"); XI = serie(h, 1, 0, "integral")
        X1m = serie(h, 1, 1, "cruce"); XIm = serie(h, 1, 1, "integral")
        desc[h] = dict(E=E, sat=sat, X1=X1, XI=XI, X1m=X1m, XIm=XIm,
                       fm=c["f_mean"][idx][:, :, 1], fa=c["f_axi"][idx][:, :, 1],
                       s2=c["s2"][idx][:, :, 1])
        for q, rq in enumerate(c["R_EXT"]):
            s2 = c["s2"][idx][:, q, 1]
            print(f"\n  h{h} anillo [{rq-10:.0f},{rq:.0f}]   (KE_max en edad "
                  f"{E[q][np.nanargmax(s2)]:.2f})")
            print(f"    {'edad':>6} {'ξ1':>5} {'ξint':>6} {'ξ1−m':>5} {'ξint−m':>6} "
                  f"{'f_mean':>6} {'f_axi':>6} {'KE/max':>6}")
            for i in range(len(idx)):
                if sat[i] or E[q][i] < -1 or E[q][i] > 6.5:
                    continue
                print(f"    {E[q][i]:6.2f} {X1[q][i]:5.2f} {XI[q][i]:6.2f} {X1m[q][i]:5.2f} "
                      f"{XIm[q][i]:6.2f} {c['f_mean'][idx][i, q, 1]:6.3f} "
                      f"{c['f_axi'][idx][i, q, 1]:6.3f} {s2[i]/np.nanmax(s2):6.3f}")

    # ---------------------------------------------------------------- [4]
    print("\n" + "=" * 90)
    print("[4] Bochner: S(k) = 1 + (2/N) Σ_b C_b n_b J0(k d_b), V2, anillo [15,25]")
    print("=" * 90)
    from scipy.special import j0
    import auxiliar_p2_sinteticos as sint            # solo para n_b de la red (posiciones fijas)
    P, _ = sint.capa_superior()
    kk = np.linspace(0.05, np.pi / 1.0957, 200)
    for h in ("10", "140"):
        c = R[h]; E, sat, _ = edades(h)
        r = np.hypot(P[:, 0] - c["cx"], P[:, 1] - c["cy"])
        an = sint.Anillo(P, r, 25.0, 10.0)
        for i in range(len(c["idx"])):
            if sat[i] or not (0 <= E[0][i] <= 5.0) or (i % 3):
                continue
            C = np.nan_to_num(c["C"][c["idx"][i], 0, 1, 2])
            S = 1 + (2.0 / an.idx.size) * (C * an.cnt) @ j0(np.outer(d_mid, kk))
            print(f"  h{h} edad {E[0][i]:5.2f}: min S/max S = {S.min()/S.max():+.3f}  "
                  f"(k del mínimo {kk[np.argmin(S)]:.2f})")

    # ---------------------------------------------------------------- [5]
    print("\n" + "=" * 90)
    print("[5] Frente de energía: umbral u; frames con r_f − 10 > 5 y sin saturar")
    print("=" * 90)
    FR = {}
    for u in UMBRALES:
        print(f"\n  umbral {u:.2f}")
        T, Rf, Hh = [], [], []
        for h in ALTURAS:
            c = R[h]
            r_f = frente(c["perfil"], c["r_mid"], u)
            val = np.isfinite(r_f) & (r_f - 10.0 > 5.0)
            pend, inter, sat = recta(c["t"], r_f, val)
            b = val & ~sat
            t_sat = c["t"][sat & val][0] if np.any(sat & val) else np.nan
            tb, rb = c["t"][b], r_f[b]
            res = rb - (pend * tb + inter)
            se = np.sqrt(np.sum(res ** 2) / (tb.size - 2) / np.sum((tb - tb.mean()) ** 2))
            mitad = tb <= np.median(tb)
            p1 = np.polyfit(tb[mitad], rb[mitad], 1)[0]
            p2 = np.polyfit(tb[~mitad], rb[~mitad], 1)[0]
            # máximo de KE fuera del cráter (r > 10)
            fuera = c["r_mid"] > 10.0
            rpk = np.array([c["r_mid"][fuera][np.nanargmax(p[fuera])] for p in c["perfil"]])
            bp = b & (rpk < c["r_mid"][-2])
            pk = np.polyfit(c["t"][bp], rpk[bp], 1)[0] if bp.sum() > 3 else np.nan
            FR[(u, h)] = (pend, inter, se, tb.size, t_sat)
            T.append(tb); Rf.append(rb); Hh.append(np.full(tb.size, ALTURAS.index(h)))
            print(f"    h{h:<6} c = {pend:5.2f} ± {se:4.2f}  r0 = {inter:5.2f}  n = {tb.size:2d}  "
                  f"t ∈ [{tb.min():4.2f}, {tb.max():4.2f}]  t_sat = {t_sat:5.2f}  "
                  f"c(1ª mitad) = {p1:5.2f}  c(2ª) = {p2:5.2f}  c(máx KE) = {pk:5.2f}")
        T = np.concatenate(T); Rf = np.concatenate(Rf); Hh = np.concatenate(Hh).astype(int)
        n = T.size; nh = len(ALTURAS)
        X1 = np.zeros((n, 2 * nh)); X1[np.arange(n), Hh] = T; X1[np.arange(n), nh + Hh] = 1
        X2 = np.zeros((n, 1 + nh)); X2[:, 0] = T; X2[np.arange(n), 1 + Hh] = 1
        X3 = np.vstack([T, np.ones(n)]).T
        rss = {}
        for nom, X in (("M1", X1), ("M2", X2), ("M3", X3)):
            beta, *_ = np.linalg.lstsq(X, Rf, rcond=None)
            rss[nom] = (np.sum((Rf - X @ beta) ** 2), X.shape[1], beta)
        aic = {k: n * np.log(v_[0] / n) + 2 * v_[1] for k, v_ in rss.items()}
        Fst = ((rss["M2"][0] - rss["M1"][0]) / (rss["M1"][1] - rss["M2"][1])) / (rss["M1"][0] / (n - rss["M1"][1]))
        from scipy.stats import f as fdist
        pval = fdist.sf(Fst, rss["M1"][1] - rss["M2"][1], n - rss["M1"][1])
        cs = np.array([FR[(u, h)][0] for h in ALTURAS]); ces = np.array([FR[(u, h)][2] for h in ALTURAS])
        m, me = ajuste_pot(v, cs, ces)
        print(f"    AIC: M1 {aic['M1']:.1f}  M2 {aic['M2']:.1f}  M3 {aic['M3']:.1f}   "
              f"F(M2 vs M1) = {Fst:.1f}, p = {pval:.1e} (residuos autocorrelados: p optimista)")
        print(f"    c común (M2) = {rss['M2'][2][0]:.3f};  M3: c = {rss['M3'][2][0]:.3f}, "
              f"r0 = {rss['M3'][2][1]:.2f};  dc/dv (M1) = {m:+.3f} ± {me:.3f}")
        FR[(u, "M2")] = rss["M2"][2]; FR[(u, "M3")] = rss["M3"][2]

    print("\n  τ_th (V0) con la edad de cada umbral y de las rectas comunes (mismos frames de ξ)")
    for u in UMBRALES:
        for modo in ("propia", "M2", "M3"):
            if modo == "propia":
                lin = {h: None for h in ALTURAS}
            elif modo == "M2":
                b_ = FR[(u, "M2")]
                lin = {h: (b_[0], b_[1 + i]) for i, h in enumerate(ALTURAS)}
            else:
                b_ = FR[(u, "M3")]
                lin = {h: (b_[0], b_[1]) for h in ALTURAS}
            for est in ("cruce", "integral"):
                res = [tau_de(h, 1, 0, est, u=u, linea=lin[h], nboot=a.nboot) for h in ALTURAS]
                tau = np.array([r["tau"] for r in res]); te = np.array([r["tau_err"] for r in res])
                b, be, bp, bpe = exps(tau, te)
                print(f"    u={u:.2f} {modo:<6} {est:<8} τ = " + " ".join(f"{x:4.2f}" for x in tau)
                      + f"   b = {b:+.3f}±{be:.3f}  b′ = {bp:+.3f}±{bpe:.3f} ({bp/bpe:+.1f}σ)")

    np.savez(f"{DIR}/analisis_real.npz", v=v, tau_c=tc,
             filas=np.array([(f[0], f[1], 0 if f[2] == "cruce" else 1, f[3]) for f in filas]),
             taus=np.array([f[4] for f in filas]), terr=np.array([f[5] for f in filas]))
    if a.fig:
        figura(a.fig, R, desc, FR, d_mid)


def figura(path, R, desc, FR, d_mid):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 3, figsize=(15, 8.5))
    cols = {"10": "#1565C0", "28.15": "#2E7D32", "140": "#B71C1C"}
    for h, col in cols.items():
        D = desc[h]
        for q, ls in zip(range(3), ("-", "--", ":")):
            ok = ~D["sat"] & (D["E"][q] >= -1) & (D["E"][q] <= 6.5)
            lab = f"h{h}" if q == 0 else None
            axs[0, 0].plot(D["E"][q][ok], D["XI"][q][ok], ls, color=col, label=lab)
            axs[0, 1].plot(D["E"][q][ok], D["XIm"][q][ok], ls, color=col, label=lab)
            axs[0, 2].plot(D["E"][q][ok], D["s2"][ok, q] / np.nanmax(D["s2"][:, q]), ls,
                           color=col, label=lab)
            axs[1, 0].plot(D["E"][q][ok], D["fa"][ok, q], ls, color=col, label=lab)
            axs[1, 1].plot(D["E"][q][ok], D["X1"][q][ok], ls, color=col, label=lab)
    axs[0, 0].set_title("ξ_int producción (V0) — línea: anillo 25/40/50")
    axs[0, 1].set_title("ξ_int con la media del anillo restada (V1)")
    axs[0, 2].set_title("KE del anillo / máx")
    axs[1, 0].set_title("f_axi: fracción de KE en el campo axisimétrico")
    axs[1, 1].set_title("ξ₁ producción (V0)")
    for ax in axs.flat[:5]:
        ax.set_xlabel("edad [τ]"); ax.axvline(0, color="0.6", lw=0.8)
    axs[0, 0].legend(fontsize=8)
    ax = axs[1, 2]
    for u, mk in zip(UMBRALES, ("o", "s", "^", "v")):
        cs = [FR[(u, h)][0] for h in ALTURAS]; es = [FR[(u, h)][2] for h in ALTURAS]
        ax.errorbar([R[h]["v"] for h in ALTURAS], cs, es, fmt=mk + "-", ms=4, label=f"u = {u:.2f}")
    ax.set_xlabel("v [σ/τ]"); ax.set_ylabel("pendiente del frente [σ/τ]")
    ax.set_title("Velocidad del frente por umbral (σ formal, optimista)")
    ax.legend(fontsize=8)
    fig.suptitle("P2 — datos reales: variantes de ξ, energía del anillo y frente (auxiliar, 2026-10-15)")
    fig.tight_layout()
    fig.savefig(path, dpi=130, facecolor="white")
    print(f"figura: {path}")


if __name__ == "__main__":
    main()
