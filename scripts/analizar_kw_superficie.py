#!/usr/bin/env python3
"""K1 (D-018): dispersión k–ω de la superficie en las losas profundas (línea B).

Implementa la declaración previa
docs/protocolo/2026-12-15_kw_superficie_declaracion_previa.md (sha256 fed0fc5e…).

Uso:
  python3 scripts/analizar_kw_superficie.py extraer h10        # caché de capas (una corrida)
  python3 scripts/analizar_kw_superficie.py k1a                # control sintético (sin datos)
  python3 scripts/analizar_kw_superficie.py analizar           # K1b, K1c, R1–R4, figura

Lectura de la declaración donde no fija un detalle (se informa en el log):
  * Se pliega ±ω: P(k,|ω|) = P(k,ω) + P(k,−ω). La onda que sale hacia +k y la que sale hacia −k
    caen en signos de ω opuestos; la cresta «en ω > 0.3» se busca en |ω|.
  * R1(b): fase de V_∥·V_z* en el signo de ω con más P_z, en el bin de la cresta; se promedia |fase|
    sobre los k (±90° se aceptan por igual, así que no se dejan cancelar).
  * R1(c): «potencia de la cresta» = P_z(k, ω_c) en la capa a profundidad ≈ λ frente a la capa 0.
"""
import sys
import io
import glob
from itertools import islice
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "data/outputs/activo"
CORRIDAS = ["h10", "h17", "h28.15", "h56.93", "h79.03", "h109", "h140"]
A0 = 1.5496
L = 123.97
DK = 2 * np.pi / (80 * A0)
ID_MAX_LOSA = 1036840
N_CAPAS = 21                 # capa 0 … 20 (profundidad hasta 15.5 σ ≥ λ(k=0.5) = 12.6 σ)
DT_DUMP = 0.25
KMIN, KMAX = 0.15, 0.8
WMIN = 0.3
PAD = 8

VEL = {  # declaración, tabla de velocidades teóricas
    "100": {"R": 5.258, "T": 7.194, "L": 9.534},
    "110": {"R": 5.876, "T": 7.194, "L": 11.094, "SH": 4.424},
}
FRENTE_U015 = dict(zip(CORRIDAS, [5.90, 5.80, 5.66, 5.83, 6.04, 6.08, 6.18]))  # auditoría p2 §6.1

LOG = []


def log(s=""):
    print(s)
    LOG.append(s)


def ruta(run):
    return BASE / f"ondas_N79_profunda_{run}_zfull"


# --------------------------------------------------------------------------- lectura
def cuadros(path):
    """Genera (paso, DataFrame id x y z vx vy vz) por cuadro, ordenado por id."""
    with open(path, "rb") as f:
        while True:
            h = f.readline()
            if not h:
                return
            paso = int(f.readline())
            f.readline()
            n = int(f.readline())
            for _ in range(5):
                f.readline()
            blob = b"".join(islice(f, n))
            df = pd.read_csv(io.BytesIO(blob), sep=" ", header=None,
                             usecols=[0, 2, 3, 4, 5, 6, 7],
                             names=["id", "x", "y", "z", "vx", "vy", "vz"],
                             dtype={"id": np.int64})
            yield paso, df.sort_values("id", kind="stable").reset_index(drop=True)


def extraer(run):
    """Guarda en la carpeta de la corrida las velocidades de las N_CAPAS capas superiores."""
    path = ruta(run) / "traj.lammpstrj"
    out = ruta(run) / "kw_capas.npz"
    pasos, vel = [], []
    sel = None
    for i, (paso, df) in enumerate(cuadros(path)):
        if sel is None:
            losa = df[df.id <= ID_MAX_LOSA]
            z = losa.z.to_numpy()
            ztop = np.median(z[z > z.max() - 0.4])
            capa = np.rint((ztop - z) / (A0 / 2)).astype(int)
            m = (capa >= 0) & (capa < N_CAPAS)
            sel = losa.index.to_numpy()[m]
            ids = losa.id.to_numpy()[m]
            xy = losa[["x", "y"]].to_numpy()[m]
            capas = capa[m]
        assert np.array_equal(df.id.to_numpy()[sel], ids)
        pasos.append(paso)
        vel.append(df[["vx", "vy", "vz"]].to_numpy()[sel].astype(np.float32))
        if i % 10 == 0:
            print(run, i, paso, flush=True)
    np.savez(out, pasos=np.array(pasos), ids=ids, xy=xy, capa=capas,
             v=np.stack(vel), ztop=ztop)
    print("guardado", out, np.stack(vel).shape)


# --------------------------------------------------------------------------- estimador
def ks_corte(dirc):
    if dirc == "100":
        n = np.arange(1, int(KMAX / DK) + 1)
        return np.c_[n * DK, 0 * n], np.array([1.0, 0.0])
    n = np.arange(1, int(KMAX / (np.sqrt(2) * DK)) + 1)
    return np.c_[n * DK, n * DK], np.array([1.0, 1.0]) / np.sqrt(2)


def transformada(xy, v, dirc):
    """V_α(k,t) para el corte; v: (T, n, 3). Devuelve kmod, V (nk, T, 3) en (∥, ⊥, z)."""
    kv, kh = ks_corte(dirc)
    E = np.exp(-1j * (xy @ kv.T)).T                       # (nk, n)
    V = np.einsum("kn,tnc->ktc", E, v.astype(np.float64))
    par = V[..., 0] * kh[0] + V[..., 1] * kh[1]
    perp = -V[..., 0] * kh[1] + V[..., 1] * kh[0]
    return np.linalg.norm(kv, axis=1), np.stack([par, perp, V[..., 2]], axis=-1)


def espectro(V):
    """V (nk, T, 3) → frecuencias ω>0 plegadas, P plegada (nk, nω, 3) y espectro complejo."""
    T = V.shape[1]
    X = V - V.mean(axis=1, keepdims=True)
    X = X * np.hanning(T)[None, :, None]
    F = np.fft.fft(X, n=PAD * T, axis=1)
    w = 2 * np.pi * np.fft.fftfreq(PAD * T, DT_DUMP)
    pos = w > 0
    wp = w[pos]
    neg_idx = np.array([np.argmin(np.abs(w + x)) for x in wp])
    P = np.abs(F) ** 2
    return wp, P[:, pos] + P[:, neg_idx], F, np.where(pos)[0], neg_idx


def cresta(kmod, wp, Pz, kmax=KMAX):
    ok = (kmod >= KMIN) & (kmod <= kmax + 1e-9)
    ks, wc, ib = [], [], []
    msk = wp > WMIN
    idx0 = np.where(msk)[0][0]
    for i in np.where(ok)[0]:
        p = Pz[i, msk]
        j = int(np.argmax(p))
        if 0 < j < len(p) - 1:
            a, b, c = p[j - 1], p[j], p[j + 1]
            d = 0.5 * (a - c) / (a - 2 * b + c)
        else:
            d = 0.0
        dw = wp[1] - wp[0]
        ks.append(kmod[i]); wc.append(wp[msk][j] + d * dw); ib.append(idx0 + j)
    return np.array(ks), np.array(wc), np.array(ib), np.where(ok)[0]


def ajuste_c(ks, wc, semilla=11, nb=2000):
    c = np.sum(ks * wc) / np.sum(ks ** 2)
    rng = np.random.default_rng(semilla)
    bs = []
    for _ in range(nb):
        i = rng.integers(0, len(ks), len(ks))
        bs.append(np.sum(ks[i] * wc[i]) / np.sum(ks[i] ** 2))
    return c, float(np.std(bs))


# --------------------------------------------------------------------------- controles
def k1a():
    d = np.load(ruta("h10") / "kw_capas.npz")
    xy = d["xy"][d["capa"] == 0]
    T = len(d["pasos"])
    t = (d["pasos"] - d["pasos"][0]) * 0.005
    rng = np.random.default_rng(5)
    c0 = 5.5
    v = np.zeros((T, len(xy), 3))
    for dirc in ("100", "110"):
        kv, _ = ks_corte(dirc)
        for k in kv:
            km = np.linalg.norm(k)
            ph = rng.uniform(0, 2 * np.pi)
            v[:, :, 2] += np.cos((xy @ k)[None, :] - c0 * km * t[:, None] + ph)
    rms = v[:, :, 2].std()
    v[:, :, 2] += rng.normal(0, 0.2 * rms, v[:, :, 2].shape)
    log("K1a (onda plana sintética c0 = 5.5 en ambos cortes, ruido 20 %, posiciones y tiempos de h10):")
    ok = True
    for dirc in ("100", "110"):
        kmod, V = transformada(xy, v, dirc)
        wp, P, *_ = espectro(V)
        ks, wc, _, _ = cresta(kmod, wp, P[..., 2])
        c, se = ajuste_c(ks, wc)
        err = c / c0 - 1
        ok &= abs(err) < 0.02
        log(f"  [{dirc}] c = {c:.3f} ± {se:.3f}  (error {100*err:+.2f} %)  → {'PASA' if abs(err) < 0.02 else 'FALLA'}")
    log(f"  K1a: {'PASA' if ok else 'FALLA'}")
    return ok


def k1b(run="h10"):
    d = np.load(ruta(run) / "kw_capas.npz")
    m = d["capa"] == 0
    xy, v = d["xy"][m], d["v"][:, m].astype(np.float64)
    T, n = v.shape[:2]
    nx, ny = np.meshgrid(np.arange(160), np.arange(80), indexing="ij")
    kv = np.c_[nx.ravel(), ny.ravel()] * DK                 # 12 800 k: dominio fundamental
    w = np.hanning(T)
    vc = (v - v.mean(axis=0)) * w[:, None, None]
    ref = n * PAD * T * np.sum(np.abs(vc) ** 2)
    tot = 0.0
    vv = vc.transpose(1, 0, 2).reshape(n, -1)
    for i in range(0, len(kv), 1600):
        E = np.exp(-1j * (kv[i:i + 1600] @ xy.T))
        Vk = (E @ vv).reshape(-1, T, 3)
        tot += np.sum(np.abs(np.fft.fft(Vk, n=PAD * T, axis=1)) ** 2)
    r = tot / ref
    log(f"K1b (Parseval, capa 0 de {run}, {len(kv)} k de la malla periódica supuesta, N_capa = {n}: losa NO periódica (borde s s f)): Σ P / (N_capa·E_cin) = {r:.4f}"
        f"  → {'PASA' if abs(r-1) < 0.05 else 'FALLA'}")
    return abs(r - 1) < 0.05


# --------------------------------------------------------------------------- análisis
def v_imp(run):
    b = np.loadtxt(ruta(run) / "bounce.dat")
    i = np.argmax(b[:, 6] > 0)
    return float(np.max(np.abs(b[:i, 2])))


def veredicto(c, dirc, fase, ratio):
    cand = VEL[dirc]
    near = min(cand, key=lambda x: abs(c - cand[x]))
    ok_a = abs(c / cand[near] - 1) < 0.10
    if not ok_a:
        return "NO IDENTIFICADA", near
    if near == "R":
        ok_b = abs(fase - 90) < 25
        ok_c = ratio < 0.3
        return ("RAYLEIGH" if ok_b and ok_c else "NO IDENTIFICADA"), near
    return {"T": "VOLUMEN T", "L": "VOLUMEN L", "SH": "SH"}[near], near


def analizar_corrida(run):
    d = np.load(ruta(run) / "kw_capas.npz")
    res = {"run": run, "v": v_imp(run), "T": len(d["pasos"])}
    for dirc in ("100", "110"):
        Vcap = []
        for cp in range(N_CAPAS):
            m = d["capa"] == cp
            kmod, V = transformada(d["xy"][m], d["v"][:, m], dirc)
            Vcap.append(V)
        wp, P0, F0, ipos, ineg = espectro(Vcap[0])
        ks, wc, ib, ik = cresta(kmod, wp, P0[..., 2])
        c, se = ajuste_c(ks, wc)
        ks6, wc6, _, _ = cresta(kmod, wp, P0[..., 2], kmax=0.6)
        c6, se6 = ajuste_c(ks6, wc6)
        # R1(b) fase en el bin de la cresta, en el signo de ω con más P_z
        fases = []
        for i, j in zip(ik, ib):
            jp, jn = ipos[j], ineg[j]
            jj = jp if abs(F0[i, jp, 2]) >= abs(F0[i, jn, 2]) else jn
            fases.append(np.degrees(np.angle(F0[i, jj, 0] * np.conj(F0[i, jj, 2]))))
        fase = float(np.mean(np.abs(fases)))
        # R1(c) localización a k ≈ 0.5
        i5 = int(np.argmin(np.abs(kmod - 0.5)))
        lam = 2 * np.pi / kmod[i5]
        cd = int(np.rint(lam / (A0 / 2)))
        _, Pd, *_ = espectro(Vcap[cd])
        j5 = ib[list(ik).index(i5)]
        ratio = float(Pd[i5, j5, 2] / P0[i5, j5, 2])
        k1c_ok = abs(c6 / c - 1) < 0.03
        # Declaración, K1c: si falla, «se informa el resultado con k ≤ 0.6» → el veredicto usa c6.
        ver, near = veredicto(c if k1c_ok else c6, dirc, fase, ratio)
        # R4 sectores
        cv = VEL[dirc]
        ok = (kmod >= KMIN) & (kmod <= KMAX)
        Ptot = P0[ok].sum(axis=-1)
        cph = wp[None, :] / kmod[ok][:, None]
        bR = (0.9 * cv["R"], (cv["R"] + cv["T"]) / 2)
        bT = (bR[1], (cv["T"] + cv["L"]) / 2)
        bL = (bT[1], 1.1 * cv["L"])
        fr = {s: float(Ptot[(cph >= a) & (cph < b)].sum() / Ptot.sum())
              for s, (a, b) in zip("RTL", (bR, bT, bL))}
        fr["otro"] = 1 - fr["R"] - fr["T"] - fr["L"]
        res[dirc] = dict(k1c_ok=k1c_ok, c=c, se=se, c6=c6, se6=se6, fase=fase, ratio=ratio, capa_d=cd, lam=lam,
                         k5=kmod[i5], ver=ver, near=near, fr=fr, ks=ks, wc=wc, kmod=kmod, wp=wp,
                         Pz=P0[..., 2])
    return res


def tendencia(v, f):
    v, f = np.asarray(v), np.asarray(f)
    A = np.c_[np.ones_like(v), v]
    coef, *_ = np.linalg.lstsq(A, f, rcond=None)
    r = f - A @ coef
    s2 = r @ r / (len(v) - 2)
    se = np.sqrt(s2 * np.linalg.inv(A.T @ A)[1, 1])
    b = coef[1]
    return b, se, ("BAJA CON v" if b < -2 * se else "SUBE" if b > 2 * se else "SIN TENDENCIA")


def analizar():
    log("K1 (D-018) — dispersión k–ω de la superficie, losas profundas 80×80×40")
    log("Declaración: docs/protocolo/2026-12-15_kw_superficie_declaracion_previa.md")
    log("")
    ok_a = k1a()
    if not ok_a:
        log("K1a FALLA: no se miran datos.")
        return
    k1b()
    log("")
    R = [analizar_corrida(r) for r in CORRIDAS]
    for dirc in ("100", "110"):
        log(f"=== Dirección [{dirc}]  (c_R, c_T, c_L) = {VEL[dirc]}")
        log(" corrida   v_imp   T   c(k≤0.8)        c(k≤0.6)     K1c    c/c_R  fase|V∥Vz*|  P(λ)/P(0) [capa]  veredicto")
        for r in R:
            x = r[dirc]
            dk = abs(x["c6"] / x["c"] - 1)
            log(f" {r['run']:7s} {r['v']:6.3f} {r['T']:3d}  {x['c']:6.3f}±{x['se']:.3f}  {x['c6']:6.3f}±{x['se6']:.3f}"
                f"  {'ok' if dk < 0.03 else 'NO'}({100*dk:.1f}%)  {(x['c'] if x['k1c_ok'] else x['c6'])/VEL[dirc]['R']:.3f}"
                f"  {x['fase']:6.1f}°   {x['ratio']:.3f} [{x['capa_d']}]   {x['ver']}")
        vs = [r[dirc]["ver"] for r in R]
        maj = max(set(vs), key=vs.count)
        log(f" Veredicto global [{dirc}]: {maj} ({vs.count(maj)} de {len(vs)})")
        log(" (c/c_R y el veredicto usan c(k≤0.6) donde K1c falla, como fija la declaración)")
        k1c_fallas = sum(abs(r[dirc]["c6"] / r[dirc]["c"] - 1) >= 0.03 for r in R)
        log(f" K1c: {len(R)-k1c_fallas} de {len(R)} corridas con |Δc|/c < 3 %")
        log("")
    log("=== R3: ¿explica la cresta más rápida el frente (u = 0.15)?")
    for r in R:
        cm = max(r["100"]["c"], r["110"]["c"])
        q = FRENTE_U015[r["run"]] / cm - 1
        log(f" {r['run']:7s} frente {FRENTE_U015[r['run']]:.2f}  max(c100, c110) = {cm:.3f}  "
            f"({100*q:+.1f} %) → {'EXPLICADA' if abs(q) < 0.05 else 'NO EXPLICADA'}")
    log("")
    log("=== R4: reparto por rama (fracción de P_∥+P_⊥+P_z en k ∈ [0.15, 0.8])")
    for dirc in ("100", "110"):
        log(f" [{dirc}]  corrida  v      f_R    f_T    f_L    otro")
        for r in R:
            f = r[dirc]["fr"]
            log(f"        {r['run']:7s} {r['v']:.3f}  {f['R']:.3f}  {f['T']:.3f}  {f['L']:.3f}  {f['otro']:.3f}")
        v = [r["v"] for r in R]
        fR = [r[dirc]["fr"]["R"] for r in R]
        b, se, txt = tendencia(v, fR)
        log(f"  f_R vs v (7):  b = {b:+.4f} ± {se:.4f}  → {txt}")
        sol = [i for i, r in enumerate(R) if r["v"] <= 1.67 + 1e-3]
        b, se, txt = tendencia([v[i] for i in sol], [fR[i] for i in sol])
        log(f"  f_R vs v (bola sólida, v ≤ 1.67, n = {len(sol)}):  b = {b:+.4f} ± {se:.4f}  → {txt}")
    log("")
    log("Notas de lectura de la declaración: ±ω plegados; fase = media de |fase| sobre k; R1(c) con P_z.")
    log("La declaración dice «5 corridas de bola sólida (v ≤ 1.67)»; con v ≤ 1.67 son las que se listan.")
    out = ROOT / "resultados/superficie/kw_superficie.log"
    out.write_text("\n".join(LOG) + "\n")
    figura(R)


def figura(R):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(10, 8), sharey=True, constrained_layout=True)
    estilos = {"R": ("#1f5fa8", "-"), "T": ("#c0392b", "--"), "L": ("#555555", ":"), "SH": ("#8e5ea2", "-.")}
    for fila, r in enumerate([R[0], R[-1]]):
        for col, dirc in enumerate(("100", "110")):
            ax = axs[fila, col]
            x = r[dirc]
            P = np.log10(x["Pz"] / x["Pz"].max() + 1e-8)
            ax.pcolormesh(x["kmod"], x["wp"], P.T, cmap="Greys", vmin=-4, vmax=0, shading="nearest")
            kk = np.linspace(0, 0.85, 10)
            for s, cv in VEL[dirc].items():
                col_, ls = estilos[s]
                ax.plot(kk, cv * kk, color=col_, ls=ls, lw=1.5)
                ax.text(0.83, min(cv * 0.83, 7.8), s, color="black", fontsize=9, ha="right", va="bottom")
            ax.plot(x["ks"], x["wc"], "o", ms=5, mfc="none", mec="#e67e22", mew=1.5)
            ax.set_xlim(0, 0.85); ax.set_ylim(0, 8)
            ax.set_title(f"{r['run']} (v = {r['v']:.2f})  [{dirc}]   c = {x['c']:.2f}", fontsize=10)
            ax.set_xlabel("|k| [σ⁻¹]")
            if col == 0:
                ax.set_ylabel("ω [τ⁻¹]")
    fig.suptitle("P_z(k, ω) en la capa superior (log, normalizada); círculos: cresta; rectas: c_R, c_T, c_L, c_SH")
    fig.savefig(ROOT / "resultados/superficie/fig_kw_superficie.png", dpi=130)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "extraer":
        for r in sys.argv[2:]:
            extraer(r)
    elif cmd == "k1a":
        k1a()
    elif cmd == "analizar":
        analizar()
