#!/usr/bin/env python3
"""K2 (D-019): energía por modo normal resuelta en el tiempo en las losas profundas (línea B).

Implementa la declaración previa
docs/protocolo/2026-12-15_K2_energia_por_modo_declaracion_previa.md (sha256 99925086…).

Uso:
  python3 scripts/analizar_energia_modos.py k2a              # control con modos sintéticos (sin datos)
  python3 scripts/analizar_energia_modos.py proyectar h10    # lee el dump y proyecta (una corrida)
  python3 scripts/analizar_energia_modos.py analizar         # K2b–K2d, R1–R4, log y figura

Corrección a la descripción de los datos (al escribir el código, antes de proyectar): la losa tiene
5 capas fijas (región z ≤ 2 celdas, 64 803 átomos según lammps.log), no 2: la base tiene
3 × 75 = 225 grados de libertad por k∥, no 234. Las reglas no cambian.

Corrección del estimador tras K2a (antes de proyectar datos): con E_λ = ½|Q̇|² + ½ω²|Q|², K2a NO
PASA (fracción en λ₀ 0.77/0.92/0.94; E/2⟨KE⟩ = 1.26 en el modo superficial): la FFT de periodo
162 sobre 161 columnas con bordes libres trata la columna vacía como átomos clavados (u = 0) y la
«costura» infla la energía potencial. Estimador corregido: K_λ = |Q̇_λ|² (2 × cinética del modo;
su promedio temporal es E_λ en un sistema armónico). No usa desplazamientos ni la referencia del
primer cuadro; la proyección de la cinética es exacta por Parseval. E_harm pasa a ser Σ K_λ
(= 2 KE de la losa) y K2b compara su promedio en la ventana con E_true (virial armónico). La forma
completa se guarda como diagnóstico (E_full).

Lectura de la declaración donde no fija un detalle (se informa en el log):
  * K2a, «λ₀ y sus vecinos de malla»: modos con |k − k₀| ≤ Δk (o con −k₀) y |ω − ω₀| < 5 % ω₀.
  * La geometría de K2a es la rejilla ideal de la losa (81 columnas, bordes libres), sin relajar.
  * k y −k dan la misma E_λ (campos reales): se proyecta media malla y se pesa ×2.
"""
import sys
import io
from itertools import islice
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "data/outputs/activo"
OUT = ROOT / "resultados/superficie"
CORRIDAS = ["h10", "h17", "h28.15", "h56.93", "h79.03", "h109", "h140"]
VEL = dict(zip(CORRIDAS, [0.554, 0.819, 1.118, 1.656, 1.973, 2.335, 2.657]))
A0 = 1.5496
RC = 2.5
NL = 80
NFIX = 5
NMOV = NL - NFIX
NDOF = 3 * NMOV
M = 162                      # rejilla FFT de paso a0/2 (161 columnas de átomos + 1 de ceros)
H = A0 / 2
DK = 2 * np.pi / (M * H)
ID_MAX_LOSA = 1036840
DT = 0.005
DW = 0.5                     # bandas de ω
UC_FIN = 0.01
BORDE = 10.0
L = 123.97
SEED = 11
NBOOT = 2000
BLOQUE = 8

LOG = []


def log(s=""):
    print(s, flush=True)
    LOG.append(s)


def ruta(run):
    return BASE / f"ondas_N79_profunda_{run}_zfull"


# --------------------------------------------------------------------------- base de modos
def dphi(r):
    return -48 / r**13 + 24 / r**7


def d2phi(r):
    return 624 / r**14 - 168 / r**8


def vecinos():
    """Para Δ = capa' − capa ∈ −3…3: vectores d y tensores de resorte K(d) (3×3)."""
    out = {}
    for D in range(-3, 4):
        ds, Ks = [], []
        for m in range(-4, 5):
            for n in range(-4, 5):
                if (m + n + D) % 2:
                    continue
                d = np.array([m * H, n * H, -D * H])
                r = np.linalg.norm(d)
                if 1e-9 < r < RC:
                    u = d / r
                    K = d2phi(r) * np.outer(u, u) + dphi(r) / r * (np.eye(3) - np.outer(u, u))
                    ds.append(d)
                    Ks.append(K)
        out[D] = (np.array(ds), np.array(Ks))
    return out


def malla_k():
    """Media malla de clases k∥ (módulo G y módulo ±k). Devuelve índices FFT, k, pesos."""
    s = np.arange(M)
    s = np.where(s < M // 2, s, s - M)                     # −81 … 80

    def rep(p, q):
        p2 = (p + M // 2) % M
        q2 = (q + M // 2) % M
        p2 = np.where(p2 < M // 2, p2, p2 - M)
        q2 = np.where(q2 < M // 2, q2, q2 - M)
        a = np.stack([p**2 + q**2, p, q])
        b = np.stack([p2**2 + q2**2, p2, q2])
        usa_b = (b[0] < a[0]) | ((b[0] == a[0]) & ((b[1] < a[1]) | ((b[1] == a[1]) & (b[2] < a[2]))))
        return np.where(usa_b, p2, p), np.where(usa_b, q2, q)

    P, Q = np.meshgrid(s, s, indexing="ij")
    P, Q = P.ravel(), Q.ravel()
    rp, rq = rep(P, Q)
    clases = {}
    for p, q in zip(rp, rq):
        clases[(int(p), int(q))] = 1
    lista = sorted(clases)
    assert len(lista) == M * M // 2, len(lista)
    sel, peso = [], []
    for p, q in lista:
        mp, mq = (-p) % M, (-q) % M
        cp, cq = rep(np.array(mp if mp < M // 2 else mp - M), np.array(mq if mq < M // 2 else mq - M))
        c = (int(cp), int(cq))
        if c == (p, q):
            sel.append((p, q)); peso.append(1.0)
        elif (p, q) < c:
            sel.append((p, q)); peso.append(2.0)
    sel = np.array(sel)
    kv = sel * DK
    assert abs(np.sum(peso) - M * M / 2) < 1e-9
    return sel % M, kv, np.array(peso)


def matrices(kv, vec):
    """D(k) de la losa con NMOV capas móviles (capa 0 = superior), (nk, NDOF, NDOF)."""
    nk = len(kv)
    P = {}
    onsite = {}
    for D, (ds, Ks) in vec.items():
        ph = np.exp(1j * (kv @ ds[:, :2].T))               # (nk, nd)
        P[D] = np.einsum("kd,dab->kab", ph, Ks)
        onsite[D] = Ks.sum(0)
    Dm = np.zeros((nk, NMOV, 3, NMOV, 3), complex)
    for l in range(NMOV):
        for D in range(-3, 4):
            l2 = l + D
            if 0 <= l2 < NL:
                Dm[:, l, :, l, :] += onsite[D]
                if l2 < NMOV:
                    Dm[:, l, :, l2, :] -= P[D]
    Dm = Dm.reshape(nk, NDOF, NDOF)
    return 0.5 * (Dm + np.conj(np.transpose(Dm, (0, 2, 1))))


def base_por_bloques(kv, chunk=192):
    vec = vecinos()
    for i in range(0, len(kv), chunk):
        w2, e = np.linalg.eigh(matrices(kv[i:i + chunk], vec))
        yield i, w2, e


def superficial(e, kmod):
    """Fracción de |e|² en profundidad < π/|k|; modo superficial si > 0.7 y |k| ≥ 0.1."""
    peso = (np.abs(e) ** 2).reshape(e.shape[0], NMOV, 3, NDOF).sum(2)   # (nk, capa, modo)
    prof = np.arange(NMOV) * H
    lim = np.where(kmod > 0, np.pi / np.maximum(kmod, 1e-12), np.inf)
    m = prof[None, :] < lim[:, None]                                    # (nk, capa)
    frac = np.einsum("kl,klm->km", m.astype(float), peso)
    return (frac > 0.7) & (kmod[:, None] >= 0.1), frac


# --------------------------------------------------------------------------- campos → modos
def a_rejilla(capa, mm, nn, campo):
    """campo (n, 3) por átomo móvil → FFT por capa en la media malla: (nk_sel, NDOF) complejo."""
    g = np.zeros((NMOV, M, M, 3))
    g[capa, mm, nn, :] = campo
    F = np.fft.fft2(g, axes=(1, 2)) * (np.sqrt(2) / M)
    return F


def proyectar_energias(U, V, kv, peso):
    """U, V: (T, nk, NDOF). Devuelve ω, sup (nk, NDOF), E y K (T, nk, NDOF) float32.

    E = ½|Q̇|² + ½ω²|Q|² (diagnóstico: la costura de la malla periódica sobre la losa de bordes
    libres infla el término potencial, K2a); K = |Q̇|² = 2 × energía cinética del modo, el estimador
    corregido (su promedio temporal es E_λ en un sistema armónico; Parseval exacto).
    """
    T, nk, _ = U.shape
    E = np.zeros((T, nk, NDOF), np.float32)
    K = np.zeros((T, nk, NDOF), np.float32)
    W = np.zeros((nk, NDOF))
    S = np.zeros((nk, NDOF), bool)
    neg = 0
    kmod = np.linalg.norm(kv, axis=1)
    for i, w2, e in base_por_bloques(kv):
        j = slice(i, i + len(w2))
        neg += int((w2 < -1e-8).sum())
        w = np.sqrt(np.clip(w2, 0, None))
        W[j] = w
        S[j] = superficial(e, kmod[j])[0]
        ec = np.conj(e).astype(np.complex64)
        q = np.einsum("kdm,tkd->tkm", ec, U[:, j])
        qd = np.einsum("kdm,tkd->tkm", ec, V[:, j])
        E[:, j] = (0.5 * np.abs(qd) ** 2 + 0.5 * (w ** 2)[None] * np.abs(q) ** 2) * peso[j][None, :, None]
        K[:, j] = np.abs(qd) ** 2 * peso[j][None, :, None]
    return W, S, E, K, neg


def omega_h(W, peso):
    w = W.ravel()
    p = np.repeat(peso, NDOF)
    o = np.argsort(w)
    c = np.cumsum(p[o])
    return float(w[o][np.searchsorted(c, c[-1] / 2)])


def fft_media(capa, mm, nn, campo, idx):
    F = a_rejilla(capa, mm, nn, campo)[:, idx[:, 0], idx[:, 1], :]
    return F.transpose(1, 0, 2).reshape(len(idx), NDOF)


def energia_total(U, V, kv, peso, vec, chunk=256):
    """½Σ|V|² + ½Σ U†D(k)U sobre la media malla (sin diagonalizar)."""
    e = 0.0
    for i in range(0, len(kv), chunk):
        j = slice(i, i + chunk)
        D = matrices(kv[j], vec)
        pot = np.einsum("kd,kde,ke->k", np.conj(U[j]), D, U[j]).real
        e += float(np.sum(peso[j] * (0.5 * np.sum(np.abs(V[j]) ** 2, 1) + 0.5 * pot)))
    return e


# --------------------------------------------------------------------------- K2a
def geometria_ideal(paridad0):
    capa, mm, nn = [], [], []
    for l in range(NMOV):
        m, n = np.meshgrid(np.arange(M - 1), np.arange(M - 1), indexing="ij")
        ok = (m + n + l + paridad0) % 2 == 0
        capa.append(np.full(ok.sum(), l)); mm.append(m[ok]); nn.append(n[ok])
    return np.concatenate(capa), np.concatenate(mm), np.concatenate(nn)


def k2a():
    idx, kv, peso = malla_k()
    kmod = np.linalg.norm(kv, axis=1)
    capa, mm, nn = geometria_ideal(0)
    r = np.c_[mm * H, nn * H]
    log(f"K2a: malla de {len(kv)} clases k (peso total {peso.sum():.0f} = M²/2); geometría ideal "
        f"{len(capa)} átomos móviles en {NMOV} capas")
    casos = []
    for nombre, pq, tipo in [("superficial [100]", (8, 0), "sup"), ("volumen [100]", (8, 0), "vol"),
                             ("volumen [110]", (6, 6), "vol")]:
        hit = np.where(((idx[:, 0] == pq[0] % M) & (idx[:, 1] == pq[1] % M)) |
                       ((idx[:, 0] == -pq[0] % M) & (idx[:, 1] == -pq[1] % M)))[0]
        i0 = int(hit[0])
        vec = vecinos()
        w2, e = np.linalg.eigh(matrices(kv[i0:i0 + 1], vec))
        w = np.sqrt(np.clip(w2[0], 0, None))
        sup, frac = superficial(e, kmod[i0:i0 + 1])
        if tipo == "sup":
            cand = np.where((w < 8) & sup[0])[0]
            lam = int(cand[np.argmax(frac[0][cand])])
        else:
            cand = np.where(~sup[0] & (w > 3) & (w < 8))[0]
            lam = int(cand[len(cand) // 2])
        casos.append((nombre, i0, lam, w[lam], e[0][:, lam]))
    ok_all = True
    vec = vecinos()
    for nombre, i0, lam, w0, ev in casos:
        k0 = kv[i0]
        amp = ev.reshape(NMOV, 3)[capa]                                  # (n, 3)
        fase0 = np.exp(1j * (r @ k0))
        vecinas = np.where(np.minimum(np.linalg.norm(kv - k0, axis=1),
                                      np.linalg.norm(kv + k0, axis=1)) <= DK * 1.0001)[0]
        etot, fr, ke2, frE = [], [], [], []
        for n8 in range(8):
            t = n8 * 2 * np.pi / w0 / 8
            zc = amp * (fase0 * np.exp(-1j * w0 * t))[:, None]
            u, v = zc.real, (-1j * w0 * zc).real
            U = fft_media(capa, mm, nn, u, idx)
            V = fft_media(capa, mm, nn, v, idx)
            et = energia_total(U, V, kv, peso, vec)
            Wn, Sn, En, Kn, _ = proyectar_energias(U[None, vecinas].astype(np.complex64),
                                                   V[None, vecinas].astype(np.complex64),
                                                   kv[vecinas], peso[vecinas])
            banda = np.abs(Wn - w0) < 0.05 * w0
            k2 = np.sum(v ** 2)                                           # 2·KE real (= Σ K, Parseval)
            etot.append(et)
            frE.append(float(En[0][banda].sum()) / et)
            fr.append(float(Kn[0][banda].sum()) / k2)
            ke2.append(k2)
        etot = np.array(etot)
        ke2 = np.array(ke2)
        var = ke2.max() / ke2.min() - 1
        frm = min(fr)
        ok = frm >= 0.90 and var < 0.02
        ok_all &= ok
        log(f"  {nombre}: λ₀={lam} ω₀={w0:.3f} |k₀|={np.linalg.norm(k0):.3f}  [K = |Q̇|²] fracción en "
            f"λ₀±vecinos (mín. en 8 fases) = {frm:.4f}; variación de Σ K en el periodo = {var*100:.2f} % "
            f"→ {'PASA' if ok else 'NO PASA'}  | diagnóstico [E con ω²|Q|²]: fracción {min(frE):.4f}, "
            f"variación {(etot.max()/etot.min()-1)*100:.2f} %, E/(2⟨KE⟩) = {etot.mean()/ke2.mean():.4f}")
    log(f"K2a: {'PASA' if ok_all else 'NO PASA'}")
    return ok_all


# --------------------------------------------------------------------------- lectura
def cuadros(path):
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
                             names=["id", "type", "x", "y", "z", "vx", "vy", "vz", "ke", "pe"],
                             dtype={"id": np.int64})
            yield paso, df.sort_values("id", kind="stable").reset_index(drop=True)


def fin_contacto(run):
    d = np.loadtxt(ruta(run) / "bounce.dat", comments="#")
    t, uc = d[:, 0], d[:, 6]
    return float(t[uc > UC_FIN].max()), float(t[uc > UC_FIN].min())


def proyectar(run):
    path = ruta(run) / "traj.lammpstrj"
    idx, kv, peso = malla_k()
    pasos, Etrue, Eborde, KEtrue = [], [], [], []
    U, V = [], []
    for i, (paso, df) in enumerate(cuadros(path)):
        losa = df[df.id <= ID_MAX_LOSA]
        if i == 0:
            assert len(losa) == ID_MAX_LOSA and np.array_equal(losa.id.to_numpy(), np.arange(1, ID_MAX_LOSA + 1))
            r0 = losa[["x", "y", "z"]].to_numpy()
            pe0 = losa.pe.to_numpy()
            ztop = np.median(r0[r0[:, 2] > r0[:, 2].max() - 0.4, 2])
            capa_all = np.rint((ztop - r0[:, 2]) / H).astype(int)
            mov = capa_all < NMOV
            capa = capa_all[mov]
            mm = np.rint(r0[mov, 0] / H).astype(int)
            nn = np.rint(r0[mov, 1] / H).astype(int)
            assert capa_all.max() == NL - 1 and mm.min() >= 0 and mm.max() < M and nn.max() < M
            assert ((mm + nn + capa) % 2).std() == 0, "la paridad no alterna por capa"
            clave = (capa * M + mm) * M + nn
            assert len(np.unique(clave)) == len(clave), "dos átomos en el mismo sitio"
            xy0 = r0[:, :2]
            borde = (xy0.min(1) < BORDE) | (xy0.max(1) > L - BORDE)
            log(f"{run}: ztop={ztop:.3f}, {mov.sum()} átomos móviles ({NMOV} capas), "
                f"{(~mov).sum()} fijos; paridad (m+n+capa)%2 = {int((mm[0]+nn[0]+capa[0]) % 2)}")
        r = losa[["x", "y", "z"]].to_numpy()
        v = losa[["vx", "vy", "vz"]].to_numpy()
        assert np.abs(v[~mov]).max() == 0.0
        u = (r - r0)[mov]
        de = losa.ke.to_numpy() + losa.pe.to_numpy() - pe0
        pasos.append(paso)
        Etrue.append(de.sum())
        Eborde.append(de[borde].sum())
        KEtrue.append(losa.ke.to_numpy().sum())
        for campo, dest in ((u, U), (v[mov], V)):
            dest.append(fft_media(capa, mm, nn, campo, idx).astype(np.complex64))
        if i % 10 == 0:
            print(run, i, paso, f"Etrue={Etrue[-1]:.3f}", flush=True)
    U = np.stack(U)
    V = np.stack(V)
    W, S, E, Kd, neg = proyectar_energias(U, V, kv, peso)
    del U, V
    wh = omega_h(W, peso)
    hi = W > wh
    nb = int(np.ceil(W.max() / DW)) + 1
    banda = np.minimum((W / DW).astype(int), nb - 1)
    cuenta = np.bincount(banda.ravel(), weights=np.repeat(peso, NDOF), minlength=nb)
    T = len(pasos)
    Ew = np.stack([np.bincount(banda.ravel(), weights=Kd[t].ravel().astype(float), minlength=nb)
                   for t in range(T)])
    Eh = Kd.reshape(T, -1).sum(1, dtype=float)
    Efull = E.reshape(T, -1).sum(1, dtype=float)
    tc, t_ini = fin_contacto(run)
    np.savez(ruta(run) / "energia_modos.npz", t=np.array(pasos) * DT, E_harm=Eh, E_full=Efull,
             E_hi=np.array([Kd[t][hi].sum(dtype=float) for t in range(T)]),
             E_S=np.array([Kd[t][S].sum(dtype=float) for t in range(T)]),
             E_hi_full=np.array([E[t][hi].sum(dtype=float) for t in range(T)]),
             E_true=np.array(Etrue), E_borde=np.array(Eborde), KE_true=np.array(KEtrue),
             Ew=Ew, cuenta=cuenta, DW=DW, omega_h=wh, omega_max=W.max(), neg=neg,
             frac_modos_sup=float((S * peso[:, None]).sum() / (peso.sum() * NDOF)),
             t_c=tc, t_contacto_ini=t_ini)
    print("guardado", ruta(run) / "energia_modos.npz", "ω_h", wh, "ω_max", W.max(), "neg", neg)


# --------------------------------------------------------------------------- análisis
def pendiente(t, f):
    A = np.c_[np.ones_like(t), t]
    return np.linalg.lstsq(A, f, rcond=None)[0][1]


def boot_bloques(t, f):
    rng = np.random.default_rng(SEED)
    n = len(t)
    nbl = int(np.ceil(n / BLOQUE))
    out = np.empty(NBOOT)
    for b in range(NBOOT):
        ini = rng.integers(0, n - BLOQUE + 1, nbl)
        ii = np.concatenate([np.arange(s, s + BLOQUE) for s in ini])[:n]
        out[b] = pendiente(t[ii], f[ii])
    return out.std(ddof=1)


def veredicto_r1(s, se):
    if s > 3 * se:
        return "HACIA ARRIBA"
    if s < -3 * se:
        return "HACIA ABAJO"
    return "CONSERVADO"


def tendencia(v, s):
    A = np.c_[np.ones_like(v), v]
    c, res, *_ = np.linalg.lstsq(A, s, rcond=None)
    n = len(v)
    r = s - A @ c
    s2 = r @ r / (n - 2)
    se = np.sqrt(s2 * np.linalg.inv(A.T @ A)[1, 1])
    b = c[1]
    ver = "SUBE CON v" if b > 2 * se else ("BAJA CON v" if b < -2 * se else "SIN TENDENCIA")
    return b, se, ver


def e_true_thermo(run, t):
    """Energía de la losa respecto del estado ANTERIOR al contacto (t = 0 de la corrida), del
    balance de thermo en bounce.dat (KS + PE_surf del grupo surface = toda la losa, doble
    precisión), interpolada en los tiempos del dump.

    Corrección de la referencia (D-019, 2026-12-16, permitida por K2b «si no pasa, la base o la
    referencia están mal y se corrigen»): la suma Σ(ke + pe − pe₀) del dump tiene dos defectos.
    (1) pe₀ es el primer cuadro, y en h10 ese cuadro ya está en contacto (U_c = 0.37; la losa
    tiene 0.197 ε, el 13 % de su energía final; h17 0.025, h28.15 0.001, el resto 0). (2) El dump
    guarda pe con 6 cifras (~1e-5 ε por átomo), más que la variación por átomo en h10: la suma
    fluctúa ±1.5 % y hasta +9 % cuando la del thermo es constante a 1e-5. La suma del dump queda
    como diagnóstico (E_true_dump)."""
    d = np.loadtxt(ruta(run) / "bounce.dat", comments="#")
    _, u = np.unique(d[:, 0], return_index=True)
    d = d[u]
    e = d[:, 9] + d[:, 10]
    return np.interp(t, d[:, 0], e - e[0])


def analizar():
    log("K2 (D-019) — energía por modo. Declaración: docs/protocolo/"
        "2026-12-15_K2_energia_por_modo_declaracion_previa.md")
    log(f"Base: {NMOV} capas móviles (5 fijas; la declaración decía 2, ver docstring), "
        f"{NDOF} g.d.l. por k∥, M = {M}, Δk = {DK:.4f}")
    res = {}
    for run in CORRIDAS:
        z = dict(np.load(ruta(run) / "energia_modos.npz"))
        z["E_true_dump"] = z["E_true"]
        z["E_true"] = e_true_thermo(run, z["t"])
        res[run] = z
    z0 = res[CORRIDAS[0]]
    log(f"ω_h (mediana de la base) = {float(z0['omega_h']):.3f} τ⁻¹; ω_max = {float(z0['omega_max']):.3f}; "
        f"autovalores negativos = {int(z0['neg'])}; fracción de modos superficiales = "
        f"{float(z0['frac_modos_sup']):.4f}")
    log()
    log("Controles")
    filas = []
    for run in CORRIDAS:
        z = res[run]
        t = z["t"]
        w = t >= z["t_c"] + 1.0
        Eh, Et = z["E_harm"], z["E_true"]
        k2b = float(np.mean(1 - Eh[w] / Et[w]))
        k2c = float(z["E_full"][0] / Et.max())
        k2d = float((Et[w].max() - Et[w].min()) / Et[w].mean())
        bor = z["E_borde"] / Et
        filas.append((run, k2b, k2c, k2d))
        log(f"  {run}: t_c = {float(z['t_c']):.1f}, ventana {t[w][0]:.2f}–{t[w][-1]:.2f} ({w.sum()} cuadros); "
            f"1 − E_harm/E_true = {k2b:+.4f}; K2c E_harm(0)/max E_true = {k2c:.4f}; "
            f"K2d variación de E_true = {k2d*100:.2f} %; fracción en bordes: inicio {bor[w][0]:.3f}, "
            f"fin {bor[w][-1]:.3f}")
    k2b_h10 = abs(filas[0][1]) < 0.05
    log(f"  K2b (h10, |1 − E_harm/E_true| < 5 %): {'PASA' if k2b_h10 else 'NO PASA'}")
    log(f"  K2c (< 1 %): {sum(f[2] < 0.01 for f in filas)}/7 pasan")
    log(f"  K2d (< 1 %): {sum(f[3] < 0.01 for f in filas)}/7 pasan")
    log()
    log("R1 y R3 (pendientes en la ventana, se por bootstrap de bloques de 2 τ)")
    S1, S3 = {}, {}
    for run in CORRIDAS:
        z = res[run]
        t = z["t"]
        w = t >= z["t_c"] + 1.0
        fh = z["E_hi"] / z["E_harm"]
        fs = z["E_S"] / z["E_harm"]
        for nombre, f, S in (("f_hi", fh, S1), ("f_S", fs, S3)):
            s = pendiente(t[w], f[w])
            se = boot_bloques(t[w], f[w])
            ver = veredicto_r1(s, se)
            S[run] = (s, se, ver, float(f[w].mean()), float(f[w][0]), float(f[w][-1]))
            extra = ""
            if nombre == "f_hi" and ver == "CONSERVADO":
                extra = f"; cota τ_eq > {(0.5 - f[w].mean()) / (3 * se):.0f} τ"
            log(f"  {run} v={VEL[run]:.3f} {nombre}: {f[w][0]:.4f} → {f[w][-1]:.4f}, s = {s:+.2e} ± {se:.1e} τ⁻¹ "
                f"→ {ver}{extra}")
    log()
    v = np.array([VEL[r] for r in CORRIDAS])
    for nombre, S in (("R2 (f_hi)", S1), ("R3 (f_S)", S3)):
        s = np.array([S[r][0] for r in CORRIDAS])
        b, se, ver = tendencia(v, s)
        b5, se5, ver5 = tendencia(v[v <= 1.67], s[v <= 1.67])
        log(f"{nombre}: s = a + b·v, b = {b:+.2e} ± {se:.1e} → {ver}; con v ≤ 1.67 (n={int((v <= 1.67).sum())}): "
            f"b = {b5:+.2e} ± {se5:.1e} → {ver5}")
    log()
    ver1 = {r: S1[r][2] for r in CORRIDAS}
    _, _, ver2 = tendencia(v, np.array([S1[r][0] for r in CORRIDAS]))
    altos = [r for r in CORRIDAS if VEL[r] >= 1.6]
    n_arriba = sum(ver1[r] == "HACIA ARRIBA" for r in altos)
    n_cons = sum(ver1[r] == "CONSERVADO" for r in CORRIDAS)
    if ver2 == "SUBE CON v" and n_arriba >= 3 and ver1["h10"] != "HACIA ARRIBA":
        glob_ = "APOYA H1"
    elif n_cons >= 6:
        cotas = [(0.5 - S1[r][3]) / (3 * S1[r][1]) for r in CORRIDAS if ver1[r] == "CONSERVADO"]
        glob_ = f"COMPATIBLE CON H0 (cota τ_eq más baja: {min(cotas):.0f} τ)"
    else:
        falla = []
        if ver2 != "SUBE CON v":
            falla.append(f"R2 = {ver2}")
        if n_arriba < 3:
            falla.append(f"{n_arriba}/4 corridas con v ≥ 1.6 HACIA ARRIBA")
        if ver1["h10"] == "HACIA ARRIBA":
            falla.append("h10 HACIA ARRIBA (suelo lineal)")
        falla.append(f"{n_cons}/7 CONSERVADO")
        glob_ = "NO CONCLUYENTE (" + "; ".join(falla) + ")"
    log(f"VEREDICTO GLOBAL: {glob_}")
    log()
    log("R4 (en t_c + 1 τ): v, f_hi, f_S, T(ω) bajo/alto (energía media por modo en ω < ω_h y ω > ω_h)")
    for run in CORRIDAS:
        z = res[run]
        t = z["t"]
        i = int(np.argmax(t >= z["t_c"] + 1.0))
        log(f"  {run} v={VEL[run]:.3f}: f_hi = {z['E_hi'][i]/z['E_harm'][i]:.4f}, "
            f"f_S = {z['E_S'][i]/z['E_harm'][i]:.4f} (Miller–Pursey isótropo: 0.67)")
    (OUT / "energia_modos.log").write_text("\n".join(LOG) + "\n")
    figura(res)


def figura(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    cm = plt.cm.viridis(np.linspace(0, 0.9, len(CORRIDAS)))
    for c, run in zip(cm, CORRIDAS):
        z = res[run]
        t = z["t"] - z["t_c"]
        ax[0].plot(t, z["E_hi"] / z["E_harm"], color=c, lw=1.5, label=f"v = {VEL[run]:.2f}")
        ax[1].plot(t, z["E_S"] / z["E_harm"], color=c, lw=1.5)
    for a, lab in zip(ax[:2], ["f_hi", "f_S"]):
        a.axvline(1, color="0.6", lw=0.8, ls="--")
        a.set_xlabel("t − t_c (τ)")
        a.set_ylabel(lab)
    ax[0].legend(fontsize=7, frameon=False)
    for run, ls in (("h10", "-"), ("h140", "--")):
        z = res[run]
        t = z["t"]
        i0 = int(np.argmax(t >= z["t_c"] + 1.0))
        wb = (np.arange(len(z["cuenta"])) + 0.5) * float(z["DW"])
        for i, col in ((i0, "C0"), (len(t) - 1, "C3")):
            Tw = np.where(z["cuenta"] > 0, z["Ew"][i] / np.maximum(z["cuenta"], 1), np.nan)
            ax[2].semilogy(wb, Tw / z["E_harm"][i], color=col, ls=ls, lw=1.2,
                           label=f"{run}, {'t_c+1' if i == i0 else 'final'}")
    ax[2].set_xlabel("ω (τ⁻¹)")
    ax[2].set_ylabel("T(ω) / E_harm (energía por modo, relativa)")
    ax[2].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "fig_energia_modos.png", dpi=150)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "k2a":
        k2a()
        (OUT / "energia_modos_k2a.log").write_text("\n".join(LOG) + "\n")
    elif cmd == "proyectar":
        for run in sys.argv[2:]:
            proyectar(run)
    elif cmd == "analizar":
        analizar()
