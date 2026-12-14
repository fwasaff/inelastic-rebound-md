"""
analizar_sweepN_S24.py — D-015: sweep N y dumps de la bola con la losa 24x24x14.

Aplica EXACTAMENTE la declaración previa
docs/protocolo/2026-12-14_sweepN_S24_declaracion_previa.md (sha256 f2278c0b…):

  C6  cierre |1 - Σα| < 1e-3 en las 24 corridas (y en S24_* de N=79, que entran en P4).
  C7  D79_h* reproduce S24_h*: max|ΔZcm| < 1e-6 σ y |Δα_surf| < 1e-4. Si falla, no se usa B.
  P4  ajuste ponderado log Nc_ef = a + β log N, N ∈ {13,55,79,87}; Nc_ef = media de las 4
      alturas del régimen II, error = sd/√4. Secundario: sin N=13.
  P5  meseta de α_TB por N: rango en el régimen II < 0.06.
  B   S(t) (enlaces iniciales r < 1.35 σ) y T_eff = 2T_B/(3N-3); bola sólida si
      T_eff máx < 0.30 y S medio ≥ 0.88 (S medio: t > fin del 1er contacto + 2 τ, hasta el
      2º contacto).
Contexto sin regla: sweep antiguo 8×8×6 (data/outputs/terminado/cluster_N*).

Ajuste ponderado: pesos 1/σ² con σ = SEM/Nc (error en log); se del coeficiente con σ
absolutas (son errores medidos). Se informa además χ²/ν y el se escalado, sin usarlo en la regla.

Uso: python3 scripts/analizar_sweepN_S24.py  -> resultados/superficie/sweepN_S24.log
"""
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parent.parent
NEW = ROOT / "data/outputs/activo/sweepN_S24"
S24 = ROOT / "data/outputs/activo/recalculo_superficie"
OLD = ROOT / "data/outputs/terminado"
LOG = ROOT / "resultados/superficie/sweepN_S24.log"
G = 0.026
HS = ["11.03", "18.64", "28.15", "41.47", "58.6", "79.53"]
REG2 = ["18.64", "28.15", "41.47", "58.6"]
NS = [13, 55, 79, 87]
R_ENLACE, DT = 1.35, 0.005
lines = []


def out(s=""):
    print(s)
    lines.append(s)


def cargar(path):
    d = np.loadtxt(path, comments="#")
    _, u = np.unique(d[:, 0], return_index=True)
    return d[u]


def particion(path, N):
    d = cargar(path)
    t, Z, vz, KB, TB, VB, Uc, UF, KB3d, KS, PE = d.T
    mins, _ = find_peaks(-Z, prominence=0.5, distance=50)
    maxs, _ = find_peaks(Z, prominence=0.5, distance=50)
    z0 = Z[mins].mean()
    h0 = Z[0] - z0
    E0 = N * G * h0
    i = maxs[0]
    a = dict(v=np.sqrt(2 * G * h0), e1=np.sqrt((Z[i] - z0) / h0),
             a_CM=N * G * (Z[i] - z0) / E0, a_TB=TB[i] / E0, a_dVB=(VB[i] - VB[0]) / E0,
             a_lat=(KB3d[i] - KB[i]) / E0,
             a_surf=((KS[i] + PE[i]) - (KS[0] + PE[0])) / E0)
    a["a_ball"] = 1 - a["a_CM"] - a["a_surf"]
    a["cierre"] = 1 - (a["a_CM"] + a["a_TB"] + a["a_dVB"] + a["a_surf"] + a["a_lat"])
    a["f"] = a["a_ball"] / (a["a_ball"] + a["a_surf"])
    a["Nc"] = (3 * N - 3) * (1 - a["f"]) / (3 * a["f"])
    return a, d


def ajuste_pond(N, y, sy):
    x, ly, s = np.log(N), np.log(y), sy / y
    W = 1 / s ** 2
    X = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(X.T @ (W[:, None] * X))
    c = C @ X.T @ (W * ly)
    r = ly - X @ c
    nu = len(x) - 2
    chi2 = float(r @ (W * r))
    return c[1], np.sqrt(C[1, 1]), chi2 / nu if nu > 0 else np.nan


def veredicto(b, se):
    if abs(b) < 2 * se and abs(b) < 0.2:
        return "CONSTANTE"
    if b > 2 * se:
        return "CRECE CON N"
    if b < -2 * se:
        return "DECRECE CON N"
    return "NO DETERMINADO"


# ---------------------------------------------------------------- parte A
tab = {}
for N in NS:
    for h in HS:
        p = (S24 / f"S24_h{h}/bounce.dat") if N == 79 else (NEW / f"N{N}_h{h}/bounce.dat")
        tab[N, h], _ = particion(p, N)

out("D-015 — sweep N y dumps de la bola, losa 24×24×14 (declaración sha256 f2278c0b…)")
out("=" * 100)
out("Partición en el primer apogeo (convención de tabla_articulo_S24.py). N=79 = S24_h*.")
out(f"{'N':>3} {'h0':>6} {'v':>6} {'e1':>6} {'a_CM':>6} {'a_TB':>6} {'a_dVB':>6} {'a_lat':>7} "
    f"{'a_surf':>6} {'a_ball':>6} {'cierre':>8} {'f_ball':>6} {'Nc_ef':>7}")
for N in NS:
    for h in HS:
        r = tab[N, h]
        out(f"{N:>3} {h:>6} {r['v']:6.3f} {r['e1']:6.3f} {r['a_CM']:6.3f} {r['a_TB']:6.3f} "
            f"{r['a_dVB']:6.3f} {r['a_lat']:7.4f} {r['a_surf']:6.3f} {r['a_ball']:6.3f} "
            f"{r['cierre']:+8.5f} {r['f']:6.3f} {r['Nc']:7.1f}")
    out()

out("C6 — cierre |1 - Σα| < 1e-3")
malos = [(N, h, tab[N, h]["cierre"]) for N in NS for h in HS if abs(tab[N, h]["cierre"]) >= 1e-3]
cmax = max(abs(tab[N, h]["cierre"]) for N in NS for h in HS)
out(f"  max |cierre| = {cmax:.2e}  ->  {'PASA' if not malos else 'FALLA en ' + str(malos)}")
excl = {(N, h) for N, h, _ in malos}
out()

out("P4 — Nc_ef(N) en el régimen II (h0 = " + ", ".join(REG2) + ")")
Nc, sNc = [], []
for N in NS:
    v = np.array([tab[N, h]["Nc"] for h in REG2 if (N, h) not in excl])
    Nc.append(v.mean())
    sNc.append(v.std(ddof=1) / np.sqrt(len(v)))
    out(f"  N={N:>3}: Nc_ef = {v.mean():6.1f} ± {sNc[-1]:5.1f}   (valores: "
        + ", ".join(f"{x:.1f}" for x in v) + ")")
Nc, sNc, Na = np.array(Nc), np.array(sNc), np.array(NS, float)
b1, se1, q1 = ajuste_pond(Na, Nc, sNc)
v1 = veredicto(b1, se1)
b2, se2, q2 = ajuste_pond(Na[1:], Nc[1:], sNc[1:])
v2 = veredicto(b2, se2)
out(f"  Principal  (N=13,55,79,87): β = {b1:+.3f} ± {se1:.3f}  -> {v1}"
    f"   [χ²/ν = {q1:.2f}; se escalado = {se1 * np.sqrt(max(q1, 1)):.3f}, informativo]")
out(f"  Secundario (N=55,79,87):    β = {b2:+.3f} ± {se2:.3f}  -> {v2}"
    f"   [χ²/ν = {q2:.2f}; se escalado = {se2 * np.sqrt(max(q2, 1)):.3f}, informativo]")
out("  " + ("Principal y secundario COINCIDEN." if v1 == v2 else
            "Principal y secundario DIFIEREN: se informan los dos, no se elige."))
out()

out("P5 — meseta de α_TB (rango en el régimen II < 0.06)")
for N in NS:
    a = np.array([tab[N, h]["a_TB"] for h in REG2 if (N, h) not in excl])
    rg = a.max() - a.min()
    out(f"  N={N:>3}: α_TB = " + ", ".join(f"{x:.3f}" for x in a)
        + f"   media {a.mean():.3f}  rango {rg:.3f}  -> {'MESETA' if rg < 0.06 else 'sin meseta'}")
out()

out("Contexto (sin regla): losa 8×8×6 (terminado/cluster_N*) vs 24×24×14, régimen II")
out(f"{'N':>3} | {'a_TB 8':>7} {'a_TB 24':>7} | {'a_surf 8':>8} {'a_surf 24':>9} | {'Nc 8':>6} {'Nc 24':>6}")
for N in NS:
    o = []
    for h in REG2:
        p = OLD / f"cluster_N{N}/h0_{h}/bounce.dat"
        o.append(particion(p, N)[0] if p.exists() else None)
    if any(x is None for x in o):
        out(f"{N:>3} | (faltan corridas antiguas)")
        continue
    m = lambda L, k: np.mean([x[k] for x in L])
    n24 = [tab[N, h] for h in REG2]
    out(f"{N:>3} | {m(o, 'a_TB'):7.3f} {m(n24, 'a_TB'):7.3f} | {m(o, 'a_surf'):8.3f} "
        f"{m(n24, 'a_surf'):9.3f} | {m(o, 'Nc'):6.1f} {m(n24, 'Nc'):6.1f}")
out("  (Las corridas antiguas empiezan en t = 0.1 τ: referencia de KS+PE a 0.1 τ; diferencia despreciable.)")
out()

# ---------------------------------------------------------------- parte B
out("C7 — D79_h* reproduce S24_h* (max|ΔZcm| < 1e-6 σ, |Δα_surf| < 1e-4)")
c7 = True
for h in HS:
    a, dA = particion(NEW / f"D79_h{h}/bounce.dat", 79)
    _, dB = particion(S24 / f"S24_h{h}/bounce.dat", 79)
    n = min(len(dA), len(dB))
    tt = np.allclose(dA[:n, 0], dB[:n, 0])
    dz = np.max(np.abs(dA[:n, 1] - dB[:n, 1]))
    ds = abs(a["a_surf"] - tab[79, h]["a_surf"])
    ok = tt and dz < 1e-6 and ds < 1e-4
    c7 &= ok
    out(f"  h0={h:>6}: max|ΔZcm| = {dz:.2e}  |Δα_surf| = {ds:.2e}  filas {len(dA)}/{len(dB)}  "
        f"-> {'PASA' if ok else 'FALLA'}")
out(f"  C7: {'PASA — se usa la parte B' if c7 else 'FALLA — la parte B NO se usa'}")
out()


def leer_traj(path, n_bola=79):
    ts, X = [], []
    with open(path) as f:
        while f.readline():
            ts.append(int(f.readline()))
            f.readline()
            n = int(f.readline())
            for _ in range(5):
                f.readline()
            a = np.array([f.readline().split() for _ in range(n)], dtype=float)
            if n != n_bola or not np.all(a[:, 1] == 2):
                raise RuntimeError(f"{path}: fotograma con {n} átomos o tipos ≠ 2")
            X.append(a[np.argsort(a[:, 0])][:, 2:5])
    return np.array(ts) * DT, np.array(X)


def bloques(mask):
    idx = np.where(mask)[0]
    cortes = np.where(np.diff(idx) > 1)[0]
    ini = np.r_[idx[0], idx[cortes + 1]]
    fin = np.r_[idx[cortes], idx[-1]]
    return list(zip(ini, fin))


if c7:
    out("Parte B — estructura de la bola (N=79): S = enlaces iniciales (r < 1.35 σ) que sobreviven")
    out(f"{'h0':>6} {'v':>6} | {'S medio':>7} {'S apogeo':>8} {'S min':>6} | {'Teff max':>8} "
        f"{'Teff apo':>8} | {'ventana [τ]':>14} | criterio")
    iu = np.triu_indices(79, 1)
    sol = {}
    for h in HS:
        D = NEW / f"D79_h{h}"
        t, X = leer_traj(D / "traj.lammpstrj")
        d = cargar(D / "bounce.dat")
        tb, Z, TB, Uc = d[:, 0], d[:, 1], d[:, 4], d[:, 6]
        bl = bloques(np.abs(Uc) > 1e-9)
        # Uc>0 por bloques: se unen huecos < 1 τ dentro de un mismo contacto
        cont = [list(bl[0])]
        for i0, i1 in bl[1:]:
            if tb[i0] - tb[cont[-1][1]] < 1.0:
                cont[-1][1] = i1
            else:
                cont.append([i0, i1])
        t_fc = tb[cont[0][1]]
        t_c2 = tb[cont[1][0]] if len(cont) > 1 else np.inf
        maxs, _ = find_peaks(Z, prominence=0.5, distance=50)
        t_apo = tb[maxs[0]]
        D0 = np.linalg.norm(X[0][:, None] - X[0][None], axis=2)[iu]
        enl = D0 < R_ENLACE
        S = np.array([np.mean(np.linalg.norm(x[:, None] - x[None], axis=2)[iu][enl] < R_ENLACE)
                      for x in X])
        Teff = 2 * TB / (3 * 79 - 3)
        w = (t > t_fc + 2.0) & (t < t_c2)
        Sm = S[w].mean()
        Sa = S[np.argmin(np.abs(t - t_apo))]
        Tm = Teff.max()  # como B.4: toda la corrida
        Ta = Teff[maxs[0]]
        ok = Tm < 0.30 and Sm >= 0.88
        sol[h] = ok
        out(f"{h:>6} {tab[79, h]['v']:6.3f} | {Sm:7.3f} {Sa:8.3f} {S[t < t_c2].min():6.3f} | "
            f"{Tm:8.3f} {Ta:8.3f} | {t_fc + 2:6.1f}–{min(t_c2, t[-1]):6.1f} | "
            f"{'SÓLIDA' if ok else 'NO sólida (régimen III)'}")
    out(f"  enlaces iniciales: {int(enl.sum())}. T_eff máx en toda la corrida (como B.4).")
    III = [h for h in HS if not sol[h]]
    out("  Régimen III (alturas que NO cumplen el criterio): "
        + (", ".join(f"h0={h} (v={tab[79, h]['v']:.2f})" for h in III) if III else "ninguna"))

LOG.parent.mkdir(parents=True, exist_ok=True)
LOG.write_text("\n".join(lines) + "\n")
