"""
auxiliar_p2_sinteticos.py — SCRIPT AUXILIAR de la etapa P2 (2026-10-15).
No forma parte de la cadena de análisis del proyecto. Diseño y resultados esperados
declarados ANTES de correrlo en docs/protocolo/2026-10-15_p2_declaracion_previa.md.

Aplica la implementación EXISTENTE del observable a campos sintéticos con
propiedades conocidas, sobre las posiciones reales de la capa superior:
  - correlacion() y xi_de(): extraídas literalmente de
    scripts/medir_coherencia_frente_estela.py (por AST, sin modificar el archivo);
  - xi_integral(): importada de scripts/ajustar_tau_th_7v_int.py;
  - tobit(): importada de scripts/ajustar_tau_th_censurado.py (B6).
Como las posiciones son fijas, C(d) se calcula por una vía rápida (pares
precalculados + bincount). Se comprueba que coincide con correlacion() (sección [0]).

Referencias independientes (no usan el código bajo prueba):
  R1  la ρ(d) analítica del campo;
  R2  la C_amp esperada de un campo gaussiano con correlación ρ por componente,
      R2 = 3ρ / E[|v1||v2|], con E[|v1||v2|] por Monte Carlo directo sobre pares de
      vectores gaussianos (sin red, sin bins, sin anillo).

Campos: suma de M ondas planas por componente (random Fourier features), varianza
unidad por componente, generados directamente en la base local (v_ρ, v_φ, v_z).

Uso:
  python3 scripts/auxiliar_p2_sinteticos.py --out data/outputs/activo/p2_observables
Salida: <out>/sinteticos.npz y un resumen por stdout.
"""
import argparse
import io
import os
import sys
import time
from itertools import islice

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import leer_dump as ld
import ajustar_tau_th_censurado as cen
from ajustar_tau_th_7v_int import xi_integral
from auxiliar_p2_extraer_campos import (funciones_produccion, pares, d_mid, ND,
                                        MIN_PARES, NBINS_R)

TRAJ = "data/outputs/activo/ondas_N79_profunda_h{h}_zfull/traj.lammpstrj"
A_RED = 1.5496 / np.sqrt(2)
R_EXT = (25.0, 40.0, 50.0)
M_ONDAS = 2000
correlacion, xi_de = funciones_produccion()


# ---------------------------------------------------------------- geometría
def capa_superior(h="28.15"):
    """Posiciones (x, y) de la capa superior en el primer frame del dump."""
    with open(TRAJ.format(h=h)) as f:
        f.readline(); f.readline(); f.readline(); n = int(f.readline())
        f.readline()
        xlo, xhi = (float(v) for v in f.readline().split()[:2])
        ylo, yhi = (float(v) for v in f.readline().split()[:2])
        f.readline(); f.readline()
        d = pd.read_csv(io.StringIO("".join(islice(f, n))), sep=" ", header=None,
                        usecols=[1, 2, 3, 4], engine="c").to_numpy().astype(np.float32)
    typ, z = d[:, 0], d[:, 3]
    z_top = z[typ == 1].max()
    m = (typ == 1) & (z > z_top - 0.5)
    return d[m][:, 1:3].astype(np.float64), min(xhi - xlo, yhi - ylo) / 2


class Anillo:
    def __init__(self, P, r, r_ext, ancho):
        self.idx = np.where((r >= r_ext - ancho) & (r <= r_ext))[0]
        self.P = P[self.idx]
        self.I, self.J, self.K = pares(self.P)
        self.cnt = np.bincount(self.K, minlength=ND)
        self.valido = self.cnt >= MIN_PARES

    def C(self, V, modo="amp"):
        V = V[self.idx]
        if modo == "media":
            V = V - V.mean(axis=0)
        num = np.bincount(self.K, weights=np.einsum("ij,ij->i", V[self.I], V[self.J]),
                          minlength=ND)
        w = np.linalg.norm(V, axis=1)
        den = np.bincount(self.K, weights=w[self.I] * w[self.J], minlength=ND)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(self.valido, num / np.maximum(den, 1e-30), np.nan)


def xi_int_dmax(C, dmax):
    C = np.where(d_mid <= dmax, C, np.nan)
    return xi_integral(C, d_mid)


# ---------------------------------------------------------------- campos
def campo_rff(P, rng, kdist, ncomp=3):
    """Suma de M ondas planas por componente; varianza 1; ρ(d) = E_k[cos k·d]."""
    out = np.empty((P.shape[0], ncomp))
    for c in range(ncomp):
        k = kdist(rng, M_ONDAS)
        ph = rng.uniform(0, 2 * np.pi, M_ONDAS)
        out[:, c] = np.sqrt(2.0 / M_ONDAS) * np.cos(P @ k.T + ph).sum(axis=1)
    return out


def k_gauss(ell):
    return lambda rng, M: rng.normal(0, 1 / ell, (M, 2))


def k_anillo(lam):
    k0 = 2 * np.pi / lam
    def f(rng, M):
        th = rng.uniform(0, 2 * np.pi, M)
        return k0 * np.stack([np.cos(th), np.sin(th)], axis=1)
    return f


# ---------------------------------------------------------------- referencias
def mapa_R2(rng, n=400_000):
    """R2(ρ) = 3ρ / E[|v1||v2|] para vectores gaussianos 3D con corr. ρ por componente."""
    rhos = np.linspace(-1, 1, 201)
    g = np.empty_like(rhos)
    z1 = rng.normal(size=(n, 3)); z2 = rng.normal(size=(n, 3))
    for i, p in enumerate(rhos):
        v2 = p * z1 + np.sqrt(max(1 - p * p, 0)) * z2
        g[i] = np.mean(np.linalg.norm(z1, axis=1) * np.linalg.norm(v2, axis=1))
    return lambda rho: np.interp(rho, rhos, 3 * rhos / g)


def cruce(d, c, nivel=1 / np.e):
    k = np.where(c < nivel)[0]
    if k.size == 0:
        return np.nan
    k = k[0]
    if k == 0:
        return d[0]
    return d[k - 1] + (d[k] - d[k - 1]) * (c[k - 1] - nivel) / (c[k - 1] - c[k])


def resumen(nombre, x, ref=None):
    x = np.asarray(x, float)
    fin = np.isfinite(x)
    med = np.nanmean(x) if fin.any() else np.nan
    sd = np.nanstd(x, ddof=1) if fin.sum() > 1 else np.nan
    s = f"{nombre:<34} media {med:7.3f}  sd {sd:6.3f}  NaN {np.sum(~fin):2d}/{x.size}"
    if ref is not None and np.isfinite(ref):
        s += f"   ref {ref:7.3f}  sesgo {100*(med-ref)/ref:+6.1f} %"
    print(s)
    return med, sd


# ---------------------------------------------------------------- B6: pulso
def pulso(Pl, rl, ani, rng, T, sb, dts, c=6.0, r0=20.0, tmax=20.0, r_edges=None,
          r_mid=None, edad_real=False, modos=("amp",), ell_fino=None):
    """Pulso radial determinista + fondo blanco estacionario; pipeline de producción."""
    s0 = T / (2 * np.sqrt(np.pi))          # gaussiana con (∫g)²/∫g² = T
    A = np.sqrt(r0 / np.maximum(rl, 5.0))
    ts = np.arange(0, tmax + 1e-9, dts)
    # B6b (adenda 1): patrón fino coherente congelado que viaja con la envolvente
    Gf = campo_rff(Pl, rng, k_gauss(ell_fino)) if ell_fino else None
    reg = dict(t=[], r_f=[])
    for m in modos:
        reg[m] = dict(x1=[], xi=[])
    for t in ts:
        s = (t - rl / c) / s0
        g = np.exp(-0.5 * s * s)
        V = np.zeros((rl.size, 3))
        V[:, 2] = A * g
        V[:, 0] = 0.5 * A * (-s) * g
        if Gf is not None:
            V += (A * g)[:, None] * Gf
        V += sb * rng.normal(size=V.shape)
        perfil = ld.media_por_bin(rl, 0.5 * np.sum(V * V, axis=1), r_edges)
        sobre = np.where(perfil >= 0.15 * np.nanmax(perfil))[0]
        r_f = r_mid[sobre[-1]]
        if r_f - 10.0 <= 5.0:
            continue
        reg["t"].append(t); reg["r_f"].append(r_f)
        for m in modos:
            Cs = [a.C(V, m) for a in ani]
            reg[m]["x1"].append([xi_de(Cq) for Cq in Cs])
            reg[m]["xi"].append([xi_integral(Cq, d_mid) for Cq in Cs])
    t = np.array(reg["t"]); r_f = np.array(reg["r_f"])
    sat = r_f >= r_f.max() - 0.05
    pend, inter = np.polyfit(t[~sat], r_f[~sat], 1)
    res = dict(pend=pend, inter=inter)
    for m in modos:
        X1 = np.array(reg[m]["x1"]).T; XI = np.array(reg[m]["xi"]).T
        E, x1, xi = [], [], []
        for q, rq in enumerate(R_EXT):
            tc = rq / c if edad_real else (rq - inter) / pend
            edad = t - tc
            ok = (edad >= 0) & ~sat & (edad <= 6.0)
            E.append(edad[ok]); x1.append(X1[q][ok]); xi.append(XI[q][ok])
        E = np.concatenate(E); x1 = np.concatenate(x1); xi = np.concatenate(xi)
        cen.L_CENSURA = 1.125
        f1 = cen.tobit(E, x1, A_RED)
        cen.L_CENSURA = -1e9
        okx = np.isfinite(xi)
        piso = float(np.median(xi[okx & (E >= 4.0)])) if np.any(okx & (E >= 4.0)) else 0.0
        fi = cen.tobit(E[okx], xi[okx], piso)
        res[m] = dict(tau1=f1["tau"] if f1 else np.nan, taui=fi["tau"] if fi else np.nan,
                      xi0_1=f1["xi0"] if f1 else np.nan, E=E, x1=x1, xi=xi)
    cen.L_CENSURA = 1.125
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/outputs/activo/p2_observables")
    ap.add_argument("--nreal", type=int, default=40)
    ap.add_argument("--nreal-pulso", type=int, default=10)
    ap.add_argument("--semilla", type=int, default=20261015)
    ap.add_argument("--parte", choices=("estatico", "pulso", "pulso_extra"), required=True,
                    help="estatico = [0], B1–B5 y Bochner; pulso = B6 principal; "
                         "pulso_extra = B6 con edad real, muestreo 0.05 τ y anchos 5/15")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng([a.semilla, ("estatico", "pulso", "pulso_extra").index(a.parte)])
    t0 = time.time()

    P, r_max = capa_superior()
    cx, cy = 62.31, 62.31               # centro de impacto de producción (log, 2 decimales)
    r = np.hypot(P[:, 0] - cx, P[:, 1] - cy)
    r_edges = r_max * np.sqrt(np.linspace(0, 1, NBINS_R + 1))
    r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
    ani = {w: [Anillo(P, r, re_, w) for re_ in R_EXT] for w in (5.0, 10.0, 15.0)}
    A10 = ani[10.0]
    print(f"capa superior: {P.shape[0]} átomos; anillos (ancho 10): "
          f"{[x.idx.size for x in A10]} átomos; primer bin válido: "
          f"{[float(d_mid[x.valido][0]) for x in A10]} σ")
    R2 = mapa_R2(rng)
    dfino = np.linspace(0.0, 15.0, 3001)
    G = {}

    if a.parte != "estatico":
        return pulsos(a, P, r, ani, A10, r_edges, r_mid, rng, t0)

    # [0] equivalencia de la vía rápida con correlacion() de producción
    print("\n[0] Vía rápida frente a correlacion() de producción")
    V = campo_rff(P, rng, k_gauss(3.0))
    for x in A10:
        dif = np.nanmax(np.abs(x.C(V) - correlacion(x.P, V[x.idx])))
        print(f"    anillo {x.idx.size} átomos: max|ΔC| = {dif:.2e}")

    def bateria(nombre, gen, ref_rho=None, ref_R2=None, extra=""):
        """gen(rng) -> V. Devuelve dict con xi1, xiint (por anillo) y C media."""
        X1 = np.full((a.nreal, 3), np.nan); XI = np.full_like(X1, np.nan)
        X1m = np.full_like(X1, np.nan); XIm = np.full_like(X1, np.nan)
        XI6 = np.full_like(X1, np.nan); XI10 = np.full_like(X1, np.nan)
        Cs = np.full((a.nreal, 3, ND), np.nan); Csm = np.full_like(Cs, np.nan)
        for i in range(a.nreal):
            V = gen(rng)
            for q, x in enumerate(A10):
                C = x.C(V); Cm = x.C(V, "media")
                Cs[i, q] = C; Csm[i, q] = Cm
                X1[i, q] = xi_de(C); XI[i, q] = xi_integral(C, d_mid)
                XI6[i, q] = xi_int_dmax(C, 6.0); XI10[i, q] = xi_int_dmax(C, 10.0)
                X1m[i, q] = xi_de(Cm); XIm[i, q] = xi_integral(Cm, d_mid)
        G[nombre] = dict(X1=X1, XI=XI, X1m=X1m, XIm=XIm, XI6=XI6, XI10=XI10,
                         C=np.nanmean(Cs, axis=0), Cm=np.nanmean(Csm, axis=0),
                         Csd=np.nanstd(Cs, axis=0))
        print(f"\n--- {nombre} {extra}")
        refs = {}
        if ref_rho is not None:
            rho = ref_rho(dfino)
            refs["xi_R1"] = cruce(dfino, rho)
            c2 = R2(rho) if ref_R2 is None else ref_R2(dfino)
            refs["xi_R2"] = cruce(dfino, c2)
            for q, x in enumerate(A10):
                dm = d_mid[x.valido]
                c2b = R2(ref_rho(dm)) if ref_R2 is None else ref_R2(dm)
                refs[f"int_R2_{q}"] = float(np.trapezoid(c2b, dm))
            refs["int_R2_0a15"] = float(np.trapezoid(c2, dfino))
            print(f"    R1: cruce 1/e de ρ = {refs['xi_R1']:.3f};  R2: cruce de C_amp esperada"
                  f" = {refs['xi_R2']:.3f};  ∫R2 en bins válidos (anillo 25) = "
                  f"{refs['int_R2_0']:.3f}; ∫₀^15 R2 = {refs['int_R2_0a15']:.3f}")
        for q, rq in enumerate(R_EXT):
            print(f"  anillo [{rq-10:.0f},{rq:.0f}]")
            resumen("    xi1 (producción)", X1[:, q], refs.get("xi_R2"))
            resumen("    xi_int (producción, dmax 15)", XI[:, q], refs.get(f"int_R2_{q}"))
            resumen("    xi_int dmax 10", XI10[:, q])
            resumen("    xi_int dmax 6", XI6[:, q])
            resumen("    xi1 media restada", X1m[:, q])
            resumen("    xi_int media restada", XIm[:, q])
            print(f"    fracción ξ₁ censurado (= primer bin): "
                  f"{np.mean(np.isclose(X1[:, q], d_mid[A10[q].valido][0])):.2f}")
        G[nombre]["refs"] = refs

    gauss = lambda ell: (lambda d: np.exp(-d * d / (2 * ell * ell)))
    print("\n[B1] Campo gaussiano coherente, escala conocida")
    for ell in (1.0, 2.0, 3.0, 5.0):
        bateria(f"B1_ell{ell:g}", lambda g, ell=ell: campo_rff(P, g, k_gauss(ell)),
                gauss(ell), extra=f"(ℓ = {ell}; √2ℓ = {np.sqrt(2)*ell:.3f})")

    print("\n[B2] ℓ = 3 + ruido blanco, fracción de potencia f_n")
    for fn in (0.0, 0.1, 0.3, 0.5, 0.7, 0.9):
        gen = lambda g, fn=fn: (np.sqrt(1 - fn) * campo_rff(P, g, k_gauss(3.0))
                                + np.sqrt(fn) * g.normal(size=(P.shape[0], 3)))
        bateria(f"B2_fn{fn:g}", gen, lambda d, fn=fn: (1 - fn) * np.exp(-d * d / 18.0),
                extra=f"(f_n = {fn})")

    print("\n[B3] Ruido blanco puro")
    bateria("B3_ruido", lambda g: g.normal(size=(P.shape[0], 3)), lambda d: 0 * d)

    print("\n[B4] Media no nula en la base local (pistón v_z + respiración v_ρ uniformes)")
    for fm in (0.05, 0.2, 0.5):
        def gen(g, fm=fm, coh=False):
            u = g.normal(size=3); u[1] = 0.0
            u *= np.sqrt(3 * fm) / np.linalg.norm(u)
            base = campo_rff(P, g, k_gauss(3.0)) if coh else g.normal(size=(P.shape[0], 3))
            return np.sqrt(1 - fm) * base + u[None, :]
        bateria(f"B4a_fm{fm:g}", gen, extra=f"(ruido + media, f_m = {fm})")
        bateria(f"B4b_fm{fm:g}", lambda g, fm=fm: gen(g, fm, True),
                lambda d, fm=fm: (1 - fm) * np.exp(-d * d / 18.0) + fm,
                ref_R2=None, extra=f"(ℓ = 3 + media, f_m = {fm}; R1/R2 incluyen la meseta f_m)")

    print("\n[B5] Ondas isótropas de número de onda fijo (ρ = J0(kd))")
    from scipy.special import j0
    for lam in (6.0, 10.0, 17.0):
        k0 = 2 * np.pi / lam
        bateria(f"B5_lam{lam:g}", lambda g, lam=lam: campo_rff(P, g, k_anillo(lam)),
                lambda d, k0=k0: j0(k0 * d),
                extra=f"(λ = {lam}; 0.28λ = {0.28*lam:.2f}; λ/2 = {lam/2:.1f})")

    # Bochner: transformada de Hankel discreta con el término propio
    # S(k) = 1 + (2/N) Σ_bins C_b · n_pares_b · J0(k d_b)   (covarianza normalizada)
    print("\n[Bochner] S(k) = 1 + (2/N) Σ_b C_b n_b J0(k d_b), con C de media restada")
    kk = np.linspace(0.05, np.pi / A_RED, 200)
    for nombre in ("B1_ell1", "B1_ell3", "B1_ell5", "B5_lam6", "B5_lam17", "B3_ruido"):
        x = A10[0]
        C = np.nan_to_num(G[nombre]["Cm"][0])
        S = 1 + (2.0 / x.idx.size) * (C * x.cnt) @ j0(np.outer(d_mid, kk))
        G[nombre]["S_k"] = S
        print(f"    {nombre:<10} anillo 25: min S/max S = {S.min()/S.max():+.3f}")
    G["bochner_k"] = kk

    plano = {}
    for k, v in G.items():
        if isinstance(v, dict):
            for kk_, vv in v.items():
                if kk_ != "refs":
                    plano[f"{k}__{kk_}"] = vv
            for kk_, vv in v.get("refs", {}).items():
                plano[f"{k}__ref_{kk_}"] = vv
        else:
            plano[k] = v
    np.savez(f"{a.out}/sinteticos_estatico.npz", d_mid=d_mid, **plano)
    print(f"\nguardado {a.out}/sinteticos_estatico.npz  [{time.time()-t0:.0f}s]")


def pendiente(tab, clave, modo="amp"):
    """β de ln τ_app = α + β ln T, ponderado por el error de la media entre realizaciones."""
    x, y, s = [], [], []
    for T in sorted(tab):
        v = np.array([f[modo][clave] for f in tab[T]], float)
        v = v[np.isfinite(v) & (v > 0)]
        if v.size >= 3:
            x.append(np.log(T)); y.append(np.mean(np.log(v)))
            s.append(np.std(np.log(v), ddof=1) / np.sqrt(v.size))
    if len(x) < 3:
        return np.nan, np.nan
    w = 1 / np.maximum(np.array(s), 1e-3) ** 2
    X = np.vstack([x, np.ones(len(x))]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    beta = cov @ X.T @ (w * np.array(y))
    return beta[0], np.sqrt(cov[0, 0])


def pulsos(a, P, r, ani, A10, r_edges, r_mid, rng, t0):
    Ts = (1.78, 2.23, 2.61, 3.20, 3.58)
    B6 = {}
    plano = {}
    if a.parte == "pulso_extra":
        return pulsos_extra(a, P, r, ani, A10, r_edges, r_mid, rng, t0, Ts)
    print("\n[B6] Pulso radial determinista (sin decoherencia) + fondo blanco")
    Ts = (1.78, 2.23, 2.61, 3.20, 3.58)
    B6 = {}
    for sb in (0.03, 0.1, 0.3):
        for T in Ts:
            filas = [pulso(P, r, A10, rng, T, sb, 0.25, r_edges=r_edges, r_mid=r_mid,
                           modos=("amp", "media"))
                     for _ in range(a.nreal_pulso)]
            B6[(sb, T)] = filas
            t1 = [f["amp"]["tau1"] for f in filas]; ti = [f["amp"]["taui"] for f in filas]
            t1m = [f["media"]["tau1"] for f in filas]; tim = [f["media"]["taui"] for f in filas]
            print(f"  σ_b={sb:<5} T={T:4.2f}  τ1 = {np.nanmean(t1):5.2f}±{np.nanstd(t1):4.2f}"
                  f"  τint = {np.nanmean(ti):5.2f}±{np.nanstd(ti):4.2f}"
                  f"  | media restada: τ1 = {np.nanmean(t1m):5.2f}  τint = {np.nanmean(tim):5.2f}"
                  f"  | c_frente = {np.mean([f['pend'] for f in filas]):.2f}"
                  f"  xi0_1 = {np.nanmean([f['amp']['xi0_1'] for f in filas]):.2f}"
                  f"  [{time.time()-t0:.0f}s]", flush=True)

    print("\n[B6b] (adenda 1, exploratorio) pulso + patrón fino coherente ℓ = 2")
    for sb in (0.03, 0.1):
        for T in Ts:
            filas = [pulso(P, r, A10, rng, T, sb, 0.25, r_edges=r_edges, r_mid=r_mid,
                           modos=("amp", "media"), ell_fino=2.0)
                     for _ in range(a.nreal_pulso)]
            B6[("b", sb, T)] = filas
            print(f"  σ_b={sb:<5} T={T:4.2f}  τ1 = {np.nanmean([f['amp']['tau1'] for f in filas]):5.2f}"
                  f"±{np.nanstd([f['amp']['tau1'] for f in filas]):4.2f}"
                  f"  τint = {np.nanmean([f['amp']['taui'] for f in filas]):5.2f}"
                  f"±{np.nanstd([f['amp']['taui'] for f in filas]):4.2f}"
                  f"  | media restada: τ1 = {np.nanmean([f['media']['tau1'] for f in filas]):5.2f}"
                  f"  τint = {np.nanmean([f['media']['taui'] for f in filas]):5.2f}"
                  f"  xi0_1 = {np.nanmean([f['amp']['xi0_1'] for f in filas]):.2f}"
                  f"  NaN ξ1 en pulso: {np.mean([np.mean(~np.isfinite(f['amp']['x1'])) for f in filas]):.2f}"
                  f"  [{time.time()-t0:.0f}s]", flush=True)
        tab = {T: B6[("b", sb, T)] for T in Ts}
        for m in ("amp", "media"):
            for cl in ("tau1", "taui"):
                plano[f"B6b_sb{sb}_{m}_{cl}"] = np.array([[f[m][cl] for f in tab[T]] for T in Ts])
                b, be = pendiente(tab, cl, m)
                print(f"    B6b σ_b={sb:<5} {cl:<5} {m:<6} β = {b:+.2f} ± {be:.2f}")

    print("\n  Pendiente d ln τ_app / d ln T  (H3 predice ≈ 1 si τ_app ∝ T)")
    for sb in (0.03, 0.1, 0.3):
        tab = {T: B6[(sb, T)] for T in Ts}
        for m in ("amp", "media"):
            for cl in ("tau1", "taui"):
                plano[f"B6_sb{sb}_{m}_{cl}"] = np.array([[f[m][cl] for f in B6[(sb, T)]] for T in Ts])
        for clave, et in (("tau1", "primer cruce"), ("taui", "integral")):
            for modo in ("amp", "media"):
                b, be = pendiente(tab, clave, modo)
                print(f"    σ_b={sb:<5} {et:<13} {modo:<6} β = {b:+.2f} ± {be:.2f}")

    for sb in (0.03, 0.1, 0.3):
        for T in Ts:
            f0 = B6[(sb, T)][0]["amp"]
            plano[f"B6_sb{sb}_T{T}_nan_x1"] = [np.mean(~np.isfinite(f["amp"]["x1"])) for f in B6[(sb, T)]]
            if ("b", sb, T) in B6:
                fb = B6[("b", sb, T)][0]["amp"]
                plano[f"B6b_sb{sb}_T{T}_ej_E"] = fb["E"]
                plano[f"B6b_sb{sb}_T{T}_ej_x1"] = fb["x1"]
                plano[f"B6b_sb{sb}_T{T}_ej_xi"] = fb["xi"]
            plano[f"B6_sb{sb}_T{T}_ej_E"] = f0["E"]
            plano[f"B6_sb{sb}_T{T}_ej_x1"] = f0["x1"]
            plano[f"B6_sb{sb}_T{T}_ej_xi"] = f0["xi"]
    np.savez(f"{a.out}/sinteticos_pulso.npz", Ts=np.array(Ts), **plano)
    print(f"\nguardado {a.out}/sinteticos_pulso.npz  [{time.time()-t0:.0f}s]")


def pulsos_extra(a, P, r, ani, A10, r_edges, r_mid, rng, t0, Ts):
    B6 = {}
    print("\n  Edad con la llegada REAL del pico (r/c) en lugar del frente detectado (σ_b = 0.1)")
    tab = {}
    for T in Ts:
        tab[T] = [pulso(P, r, A10, rng, T, 0.1, 0.25, r_edges=r_edges, r_mid=r_mid,
                        edad_real=True) for _ in range(5)]
        print(f"    T={T:4.2f}  τ1 = {np.nanmean([f['amp']['tau1'] for f in tab[T]]):5.2f}"
              f"  τint = {np.nanmean([f['amp']['taui'] for f in tab[T]]):5.2f}", flush=True)
    for clave in ("tau1", "taui"):
        b, be = pendiente(tab, clave)
        print(f"    {clave}: β = {b:+.2f} ± {be:.2f}")
    B6["edad_real"] = tab

    print("\n  Muestreo temporal 0.05 τ frente a 0.25 τ (σ_b = 0.1)")
    tab = {}
    for T in Ts:
        tab[T] = [pulso(P, r, A10, rng, T, 0.1, 0.05, r_edges=r_edges, r_mid=r_mid)
                  for _ in range(4)]
        print(f"    T={T:4.2f}  τ1 = {np.nanmean([f['amp']['tau1'] for f in tab[T]]):5.2f}"
              f"  τint = {np.nanmean([f['amp']['taui'] for f in tab[T]]):5.2f}"
              f"  [{time.time()-t0:.0f}s]", flush=True)
    for clave in ("tau1", "taui"):
        b, be = pendiente(tab, clave)
        print(f"    {clave}: β = {b:+.2f} ± {be:.2f}")
    B6["dt005"] = tab

    print("\n  Ancho de anillo 5 y 15σ (σ_b = 0.1)")
    for w in (5.0, 15.0):
        tab = {}
        for T in Ts:
            tab[T] = [pulso(P, r, ani[w], rng, T, 0.1, 0.25, r_edges=r_edges, r_mid=r_mid)
                      for _ in range(4)]
        line = "  ".join(f"T={T}: τ1 {np.nanmean([f['amp']['tau1'] for f in tab[T]]):.2f}"
                         f" τint {np.nanmean([f['amp']['taui'] for f in tab[T]]):.2f}" for T in Ts)
        print(f"    ancho {w:g}: {line}")
        for clave in ("tau1", "taui"):
            b, be = pendiente(tab, clave)
            print(f"      {clave}: β = {b:+.2f} ± {be:.2f}")
        B6[f"ancho{w:g}"] = tab

    plano = {}
    for clave_, tab in B6.items():
        for cl in ("tau1", "taui"):
            plano[f"{clave_}_{cl}"] = np.array([[f["amp"][cl] for f in tab[T]] for T in Ts])
    np.savez(f"{a.out}/sinteticos_pulso_extra.npz", Ts=np.array(Ts), **plano)
    print(f"\nguardado {a.out}/sinteticos_pulso_extra.npz  [{time.time()-t0:.0f}s]")


if __name__ == "__main__":
    main()
