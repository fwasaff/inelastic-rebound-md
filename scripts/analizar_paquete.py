#!/usr/bin/env python3
"""F1 de la línea B (D-020): energía por modo de un paquete de onda superficial plano.

Implementa la declaración previa docs/protocolo/2026-12-16_F1_paquete_onda_declaracion_previa.md.

Uso:
  python3 scripts/analizar_paquete.py proyectar <dir_corrida> [t_max]   # → modos.npz en la corrida
  python3 scripts/analizar_paquete.py v3 <dir1> <dir2>                  # puerta V3
  python3 scripts/analizar_paquete.py analizar                          # R1–R4 → resultados/superficie/F1_paquete.log

Base: la de K2 (analizar_energia_modos.py: vecinos(), matrices(), 5 capas fijas, 75 móviles), sobre
la rejilla periódica exacta de la caja (M = 2N medias celdas; sin costura). Campo: u = x − x_relajada
(mínima imagen en x, y), v. E_λ = ½|Q̇|² + ½ω²|Q|² por clase k (media malla, pesos de K2).
  E0     = energía del modo inicial (λ₀, k₀)
  E_arm  = energía en todas las ramas de los k múltiplos de k₀ (k ∈ {m k₀}; incluye armónicos
           coherentes y λ₀)
  f_inc  = 1 − E_arm/E_tot  (energía fuera de la familia coherente de k₀: el «calor»)
"""
import io
import json
import sys
from itertools import islice
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analizar_energia_modos as K  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "data/outputs/activo/paquete_F1"
H = K.H


def preparar_malla(N):
    K.M = 2 * N
    K.DK = 2 * np.pi / (K.M * H)
    return K.malla_k()


def leer_relax(path):
    lines = Path(path).read_text().splitlines()
    box = {}
    for ln in lines[:30]:
        p = ln.split()
        if len(p) >= 4 and p[2] in ("xlo", "ylo", "zlo"):
            box[p[2][0]] = (float(p[0]), float(p[1]))
    i = next(j for j, ln in enumerate(lines) if ln.strip().startswith("Atoms"))
    rows = []
    for ln in lines[i + 2:]:
        if not ln.strip():
            if rows:
                break
            continue
        rows.append(ln.split()[:5])
    a = np.array(rows, float)
    return a[np.argsort(a[:, 0])], box


def cuadros(path, tmax_paso=None):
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
            if tmax_paso is not None and paso > tmax_paso:
                return
            df = pd.read_csv(io.BytesIO(blob), sep=" ", header=None,
                             names=["id", "x", "y", "z", "vx", "vy", "vz"], dtype={"id": np.int64})
            yield paso, df.sort_values("id", kind="stable").to_numpy()


def familia(idx, n0, M):
    """Máscara de clases k que son múltiplos enteros de k₀ = n0 (en unidades de malla)."""
    S = set()
    for m in range(M):
        p, q = (m * n0[0]) % M, (m * n0[1]) % M
        for dp, dq in ((0, 0), (M // 2, M // 2)):
            S.add(((p + dp) % M, (q + dq) % M))
    return np.array([(int(a) % M, int(b) % M) in S for a, b in idx])


def proyectar(d, tmax=None):
    d = Path(d)
    meta = json.loads((d / "paquete.json").read_text())
    rel, box = leer_relax(d / "relax.data")
    L = box["x"][1] - box["x"][0]
    N = int(round(L / K.A0))
    idx, kv, peso = preparar_malla(N)
    M = K.M
    ztop = rel[:, 4].max()
    capa_all = np.rint((ztop - rel[:, 4]) / H).astype(int)
    mov = capa_all < K.NMOV
    ref = rel[mov]
    capa = capa_all[mov]
    mm = np.rint((ref[:, 2] - box["x"][0]) / H).astype(int) % M
    nn = np.rint((ref[:, 3] - box["y"][0]) / H).astype(int) % M
    vec = K.vecinos()
    # base (una vez)
    W = np.zeros((len(kv), K.NDOF))
    EC = []
    for i, w2, e in K.base_por_bloques(kv):
        W[i:i + len(w2)] = np.sqrt(np.clip(w2, 0, None))
        EC.append(np.conj(e).astype(np.complex64))
    EC = np.concatenate(EC)
    n0 = np.rint(np.array(meta["k"]) / K.DK).astype(int)
    fam = familia(idx, n0, M)
    i0 = np.where(((idx[:, 0] == n0[0] % M) & (idx[:, 1] == n0[1] % M)) |
                  ((idx[:, 0] == -n0[0] % M) & (idx[:, 1] == -n0[1] % M)))[0]
    assert len(i0) == 1, i0
    i0 = int(i0[0])
    lam0 = int(np.argmin(np.abs(W[i0] - meta["omega"])))
    paso_max = None if tmax is None else int(round(tmax / 0.005))
    T, E0, Earm, Etot, Ktot, Ehi, ESpec = [], [], [], [], [], [], []
    wmed = K.omega_h(W, peso)
    for paso, a in cuadros(d / "traj.lammpstrj", paso_max):
        assert np.array_equal(a[:, 0].astype(int), ref[:, 0].astype(int))
        u = a[:, 1:4] - ref[:, 2:5]
        u[:, 0] -= L * np.rint(u[:, 0] / L)
        u[:, 1] -= L * np.rint(u[:, 1] / L)
        v = a[:, 4:7]
        U = K.fft_media(capa, mm, nn, u, idx).astype(np.complex64)
        V = K.fft_media(capa, mm, nn, v, idx).astype(np.complex64)
        q = np.einsum("kdm,kd->km", EC, U)
        qd = np.einsum("kdm,kd->km", EC, V)
        E = (0.5 * np.abs(qd) ** 2 + 0.5 * W ** 2 * np.abs(q) ** 2) * peso[:, None]
        Kk = np.abs(qd) ** 2 * peso[:, None]
        T.append(paso * 0.005)
        E0.append(E[i0, lam0])
        Earm.append(E[fam].sum())
        Etot.append(E.sum())
        Ktot.append(Kk.sum())
        Ehi.append(E[W > wmed].sum())
        # espectro grueso en ω (bandas de 0.5) para figuras
        ESpec.append(np.bincount(np.minimum((W / 0.5).astype(int), 59).ravel(), E.ravel(), 60))
    out = dict(t=np.array(T), E0=np.array(E0), Earm=np.array(Earm), Etot=np.array(Etot),
               Ktot=np.array(Ktot), Ehi=np.array(Ehi), espectro=np.array(ESpec),
               omega0=W[i0, lam0], lam0=lam0, wmed=wmed, n_fam=int(fam.sum()))
    np.savez(d / ("modos.npz" if tmax is None else "modos_parcial.npz"), **out)
    return out


def e_true(d):
    """E_true(t) = etotal(t) − etotal de la losa relajada (thermo de lammps.log; los fijos no tienen KE y su
    energía mutua es constante, así que es la energía conservada del sistema móvil)."""
    d = Path(d)
    ref = float((d / "pe_ref.txt").read_text())
    filas = []
    for ln in (d / "lammps.log").read_text().splitlines():
        p = ln.split()
        if len(p) == 5:
            try:
                filas.append([float(x) for x in p])
            except ValueError:
                pass
    a = np.array(filas)
    return a[:, 1], a[:, 4] - ref


def v3(dirs):
    ok_all = True
    lineas = ["V3 (puerta de F1): paquete de ε = 0.0004, T_seed = 0, 100 τ"]
    for d in dirs:
        o = proyectar(d, 100.0)
        tt, et = e_true(d)
        etr = np.interp(o["t"], tt, et)
        f0 = o["E0"] / o["Etot"]
        cierre = o["Etot"] / etr - 1
        ok = (f0.min() >= 0.98) and (np.abs(cierre).max() < 0.02)
        ok_all &= ok
        lineas.append(f"  {Path(d).name}: f0 mín = {f0.min():.4f} (≥ 0.98), |E_proj/E_true − 1| máx = "
                      f"{np.abs(cierre).max():.4f} (< 0.02), f_inc máx = {(1-o['Earm']/o['Etot']).max():.2e}"
                      f" → {'PASA' if ok else 'NO PASA'}")
    lineas.append(f"V3: {'PASA' if ok_all else 'NO PASA'}")
    txt = "\n".join(lineas)
    print(txt)
    (ROOT / "resultados/superficie/F1_v3.log").write_text(txt + "\n")
    return ok_all


# --------------------------------------------------------------------------- R1–R4, C1–C3
EPS = [0.004, 0.012, 0.027, 0.060]
EPS_IMP = {"100": 0.012, "110": 0.027}


def cargar(nombre):
    d = BASE / nombre
    o = dict(np.load(d / "modos.npz"))
    tt, et = e_true(d)
    o["Etrue"] = np.interp(o["t"], tt, et)
    o["finc"] = 1 - o["Earm"] / o["Etot"]
    o["f0"] = o["E0"] / o["Etot"]
    return o


def f500(o):
    m = (o["t"] >= 480) & (o["t"] <= 500)
    return float(o["finc"][m].mean())


def pendiente_boot(t, y, rng, bloque=20.0, nb=2000):
    """Pendiente de mínimos cuadrados y su error por bootstrap de bloques móviles de los residuos."""
    c = np.polyfit(t, y, 1)
    fit = np.polyval(c, t)
    res = y - fit
    n = len(t)
    dt = float(np.median(np.diff(t))) if n > 1 else 1.0
    b = max(int(round(bloque / dt)), 1)
    if n <= b + 1:
        return float(c[0]), float("nan")
    inicios = np.arange(n - b + 1)
    bs = np.empty(nb)
    for k in range(nb):
        r = np.concatenate([res[i:i + b] for i in rng.choice(inicios, n // b + 1)])[:n]
        bs[k] = np.polyfit(t, fit + r, 1)[0]
    return float(c[0]), float(bs.std())


def r1(o, rng):
    t, f = o["t"], o["finc"]
    hit = np.where(f >= 0.10)[0]
    tau10 = float(t[hit[0]]) if len(hit) else np.inf
    tf = min(tau10, 500.0)
    m = t <= tf
    g, se = pendiente_boot(t[m], f[m], rng)
    lr = np.log(np.clip(o["f0"][m], 1e-300, None))
    G0 = -np.polyfit(t[m], lr, 1)[0]
    return tau10, g, se, G0


def analizar():
    rng = np.random.default_rng(20)
    L = ["F1 (D-020): paquete de onda superficial de amplitud controlada",
         "Declaración: docs/protocolo/2026-12-16_F1_paquete_onda_declaracion_previa.md (sha256 8291c4cd…)", ""]
    res = {}
    for d in ("100", "110"):
        fl = cargar(f"P{d}_e0.0004")
        ffl = f500(fl)
        L.append(f"=== Dirección [{d}]  ω₀ = {fl['omega0']:.4f}   suelo f_floor(500) = {ffl:.3e}")
        L.append(f"{'ε':>7} {'f(500)':>10} {'τ₁₀':>8} {'g [1/τ]':>11} {'se':>9} {'Γ₀ [1/τ]':>10} "
                 f"{'armón.(500)':>11} {'C2 ΔE/E':>9} {'C3 E/Etrue(500)':>15}")
        filas = []
        for e in [0.0004] + EPS:
            o = fl if e == 0.0004 else cargar(f"P{d}_e{e:.3f}")
            tau10, g, se, G0 = r1(o, rng)
            m = (o["t"] >= 480)
            arm = float(((o["Earm"] - o["E0"]) / o["Etot"])[m].mean())
            c2 = abs(o["Etrue"][-1] - o["Etrue"][0]) / o["Etrue"][0]
            c3 = float((o["Etot"] / o["Etrue"])[m].mean())
            fv = f500(o)
            filas.append((e, fv, tau10, g, se, G0))
            L.append(f"{e:7.4f} {fv:10.3e} {tau10:8.1f} {g:11.3e} {se:9.1e} {G0:10.3e} {arm:11.3e} "
                     f"{c2:9.1e}{' NO PASA' if c2 >= 0.01 else ''} {c3:15.4f}")
        F = np.array([r[1] for r in filas[1:]])
        crece = bool(np.all(np.diff(F) > 0) and F[-1] / F[0] >= 10 and F[-1] >= 3 * ffl)
        nodep = bool(np.all((F <= 2 * ffl) & (F >= ffl / 2)))
        v2 = "CRECE CON ε" if crece else ("NO DEPENDE DE ε" if nodep else "NO DETERMINADO")
        L.append(f"R2 [{d}]: {v2}  (f(500) = {', '.join(f'{x:.2e}' for x in F)}; "
                 f"cociente 0.060/0.004 = {F[-1]/F[0]:.1f}; 0.060/suelo = {F[-1]/ffl:.1f})")
        ok = [(e, g) for (e, fv, t10, g, se, G0) in filas[1:] if g > 3 * se and fv > 3 * ffl]
        ei = EPS_IMP[d]
        if len(ok) >= 2:
            x = np.log([a for a, _ in ok]); y = np.log([b for _, b in ok])
            p, c = np.polyfit(x, y, 1)
            gi = float(np.exp(c) * ei ** p)
            tau = 0.10 / gi
            modo = f"ajuste con {len(ok)} puntos: p = {p:.2f}"
            cota = ""
        else:
            g60 = filas[-1][3]
            gi = g60 * (ei / 0.060) ** 2 if g60 > 0 else 0.0
            tau = 0.10 / gi if gi > 0 else np.inf
            modo = f"menos de 2 puntos válidos ({len(ok)}): cota con p = 2"
            cota = " (cota inferior)"
        v3 = "IRRELEVANTE EN EL REBOTE" if tau > 1000 else ("VISIBLE EN F2" if tau < 100 else "INTERMEDIA")
        L.append(f"R3 [{d}]: {modo}; ε_imp = {ei} → g = {gi:.3e}/τ, τ_imp = {tau:.3g} τ{cota} → {v3}")
        L.append("")
        res[d] = (v2, v3, tau, filas, fl)
    g = [res[d][0] for d in res]
    glob = ("APOYA H1" if all(x == "CRECE CON ε" for x in g) else
            "COMPATIBLE CON H0" if all(x == "NO DEPENDE DE ε" for x in g) else "NO CONCLUYENTE")
    L.append(f"R2 global: {glob}")
    try:
        o36 = cargar("P110_e0.060_N36")
        o24 = cargar("P110_e0.060")
        r = f500(o36) / f500(o24)
        L.append(f"C1 tamaño: f(500) N=36 / N=24 = {r:.3f} → "
                 f"{'CONVERGE' if abs(r-1) <= 0.25 else 'NO CONVERGE: R3 dependiente del tamaño de caja'}")
    except FileNotFoundError as ex:
        L.append(f"C1 tamaño: falta {ex}")
    # R4: espectros
    L.append("")
    L.append("R4 (descriptivo): fracción de E en bandas de ω (0.5) en t = 0, 100, 250, 500 τ, ε = 0.060")
    for d in ("100", "110"):
        o = cargar(f"P{d}_e0.060")
        for tt in (0, 100, 250, 500):
            i = int(np.argmin(np.abs(o["t"] - tt)))
            sp = o["espectro"][i] / o["espectro"][i].sum()
            top = np.argsort(sp)[::-1][:4]
            L.append(f"  [{d}] t={tt:3d}: " + ", ".join(f"ω∈[{b*0.5:.1f},{b*0.5+0.5:.1f}) {sp[b]:.3f}" for b in top)
                     + f";  ω > ω_med: {o['Ehi'][i]/o['Etot'][i]:.3f}")
    txt = "\n".join(L)
    print(txt)
    (ROOT / "resultados/superficie/F1_paquete.log").write_text(txt + "\n")
    figura(res)


def figura(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {0.0004: "#999999", 0.004: "#56B4E9", 0.012: "#009E73", 0.027: "#E69F00", 0.060: "#CC79A7"}
    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    for j, d in enumerate(("100", "110")):
        for e in [0.0004] + EPS:
            o = cargar(f"P{d}_e{e:.4f}" if e == 0.0004 else f"P{d}_e{e:.3f}")
            ax[j].semilogy(o["t"], np.clip(o["finc"], 1e-12, None), color=col[e], lw=1.6, label=f"ε = {e}")
        ax[j].axhline(0.10, color="k", lw=0.8, ls=":")
        ax[j].set_title(f"[{d}]: energía fuera de la familia coherente")
        ax[j].set_xlabel("t [τ]"); ax[j].set_ylabel("f_inc")
        ax[j].legend(fontsize=8, frameon=False)
    for d, mk in (("100", "o"), ("110", "s")):
        filas = res[d][3]
        e = [r[0] for r in filas[1:]]; F = [r[1] for r in filas[1:]]
        ax[2].loglog(e, F, mk + "-", color="#333333", label=f"[{d}]")
    ax[2].axvspan(0.003, 0.027, color="#dddddd", zorder=0)
    ax[2].text(0.0045, ax[2].get_ylim()[1] * 0.3, "rango de impacto real", fontsize=8)
    ax[2].set_xlabel("ε"); ax[2].set_ylabel("f_inc(500 τ)"); ax[2].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(ROOT / "resultados/superficie/fig_F1_paquete.png", dpi=150)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "proyectar":
        proyectar(sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else None)
    elif cmd == "analizar":
        analizar()
    elif cmd == "v3":
        sys.exit(0 if v3(sys.argv[2:]) else 1)
