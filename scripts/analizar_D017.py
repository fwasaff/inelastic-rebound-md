"""
analizar_D017.py — análisis de D-017, exactamente según
docs/protocolo/2026-12-15_D017_declaracion_previa.md (sha256 bb6d3f417ee00c83…).

  A  P9: cara plana. Spearman ρ(n_c(1.0σ), α_surf) en A01–A20 (h0 = 41.47), p unilateral por
     permutación (10⁵, semilla 17). CONFIRMADA si ρ ≥ 0.5 y p < 0.01; REFUTADA si ρ ≤ 0.
     Secundarios: n_c(0.6σ); ρ con α_TB y α_CM; ρ al juntar las 20 de D-016 en h0 = 41.47.
  B  P10: log F_max = a + s log v (6 alturas, no ponderado) por orientación (O11, O20, O09).
     P11: Hunter, R_full y R_low, regla P1' de D-014. Controles C5', C10, C4, C2'.
  C  P12: N_c^ef(N) con orientaciones O01–O10 × 4 alturas; ajuste ponderado log N_c^ef vs log N
     (4 N y sin N = 13). Secundarios: ⟨N_c^ef⟩ directa; meseta de α_TB (regla P6 de D-016).

Convención de la partición: scripts/figuras_v4/comun.py::particion (= tabla_articulo_S24.py).
Estimadores de Hunter: los de scripts/analizar_fuerza_fina.py, copiados sin cambios.
Uso: python3 scripts/analizar_D017.py  ->  resultados/superficie/D017.log
"""
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent / "figuras_v4"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from comun import DATA, HS, ROOT, cargar, particion  # noqa: E402
from planitud_contacto import leer_cluster, n_c  # noqa: E402

D17 = DATA / "D017"
D16 = DATA / "orientaciones_S24"
CL_DIR = ROOT / "lammps/clusters"
LOG = ROOT / "resultados/superficie/D017.log"
lineas = []


def out(s=""):
    print(s)
    lineas.append(s)


def medir(path, N):
    """Partición con controles C8 (|cierre| < 1e-3) y C9 (primer apogeo). -> (dict, motivo)."""
    d = cargar(path)
    if len(find_peaks(d[:, 1], prominence=0.5, distance=50)[0]) == 0:
        return None, "C9: sin primer apogeo"
    a = particion(path, N)
    a["cierre"] = 1 - (a["a_CM"] + a["a_TB"] + a["a_dVB"] + a["a_surf"] + a["a_lat"])
    if abs(a["cierre"]) >= 1e-3:
        return a, f"C8: cierre {a['cierre']:+.2e}"
    return a, None


def perm_p(x, y, rho, n=100_000, semilla=17):
    """p unilateral (ρ_perm ≥ ρ_obs) por permutación de y."""
    rng = np.random.default_rng(semilla)
    cuenta = 0
    for _ in range(n):
        r = spearmanr(x, rng.permutation(y))[0]
        cuenta += r >= rho - 1e-12
    return (cuenta + 1) / (n + 1)


def nc_tabla(fichero):
    X = leer_cluster(CL_DIR / "cluster_N79_min.dat")
    t = {}
    for k, ax, ay, az in np.loadtxt(fichero):
        t[int(k)] = (n_c(X, [ax, ay, az], 1.0), n_c(X, [ax, ay, az], 0.6))
    return t


out("D-017 — análisis declarado (declaración sha256 bb6d3f417ee00c83…)")

# =================================================================== A
out("\n=== Bloque A — P9: cara plana (N = 79, h0 = 41.47) ===")
nc17 = nc_tabla(CL_DIR / "orientaciones_D017.txt")
fij = {1: (14, 6), 2: (11, 6), 3: (9, 5), 4: (14, 7), 5: (16, 8), 6: (17, 9), 7: (10, 4), 8: (9, 5),
       9: (12, 6), 10: (9, 5), 11: (15, 8), 12: (16, 8), 13: (11, 7), 14: (9, 4), 15: (9, 4),
       16: (10, 7), 17: (9, 5), 18: (15, 7), 19: (10, 4), 20: (10, 5)}
out(f"n_c recalculado = valores fijados en la declaración: {'SÍ' if nc17 == fij else 'NO'}")
filas, excl = [], []
for k in range(1, 21):
    a, mot = medir(D17 / f"A{k:02d}_h41.47" / "bounce.dat", 79)
    if mot:
        excl.append(f"A{k:02d}: {mot}")
        continue
    filas.append((k, *nc17[k], a["a_surf"], a["a_TB"], a["a_CM"], a["cierre"]))
F = np.array(filas)
out(f"C8/C9: válidas {len(F)} de 20; excluidas {len(excl)}; max |cierre| = {np.abs(F[:, 6]).max():.1e}")
for e in excl:
    out("   " + e)
out(f"{'k':>3} {'nc1.0':>5} {'nc0.6':>5} {'a_surf':>7} {'a_TB':>6} {'a_CM':>6}")
for r in F:
    out(f"{int(r[0]):3d} {int(r[1]):5d} {int(r[2]):5d} {r[3]:7.3f} {r[4]:6.3f} {r[5]:6.3f}")
rho = spearmanr(F[:, 1], F[:, 3])[0]
p = perm_p(F[:, 1], F[:, 3], rho)
ver = "CONFIRMADA" if (rho >= 0.5 and p < 0.01) else ("REFUTADA" if rho <= 0 else "NO CONCLUYENTE")
out(f"P9: ρ(n_c(1.0σ), α_surf) = {rho:+.3f}, p = {p:.2e} (n = {len(F)}) -> «{ver}»")
out("Secundarios:")
r06 = spearmanr(F[:, 2], F[:, 3])[0]
out(f"   ρ(n_c(0.6σ), α_surf) = {r06:+.3f}, p = {perm_p(F[:, 2], F[:, 3], r06):.2e}")
out(f"   ρ(n_c(1.0σ), α_TB)   = {spearmanr(F[:, 1], F[:, 4])[0]:+.3f} (esperado < 0)")
out(f"   ρ(n_c(1.0σ), α_CM)   = {spearmanr(F[:, 1], F[:, 5])[0]:+.3f} (esperado > 0)")
nc16 = nc_tabla(CL_DIR / "orientaciones_D016.txt")
p16 = []
for k in range(1, 21):
    a, mot = medir(D16 / f"O{k:02d}_h41.47" / "bounce.dat", 79)
    if not mot:
        p16.append((nc16[k][0], a["a_surf"]))
P16 = np.array(p16)
X40 = np.r_[F[:, 1], P16[:, 0]]
Y40 = np.r_[F[:, 3], P16[:, 1]]
r40 = spearmanr(X40, Y40)[0]
out(f"   juntas con D-016 (h0 = 41.47, n = {len(X40)}): ρ = {r40:+.3f}, p = {perm_p(X40, Y40, r40):.2e}; "
    f"solo D-016 (n = {len(P16)}): ρ = {spearmanr(P16[:, 0], P16[:, 1])[0]:+.3f}")

# =================================================================== B
out("\n=== Bloque B — P10 contacto y P11 Hunter (O11, O20, O09) ===")
N = 79
CL, A_CONT = 9.534, 2.0
WC = CL / A_CONT
C11, C12, C44, RHO = 97.72, 55.63, 55.63, 1.075
_K = (C11 + 2 * C12) / 3
_mu = (C11 - C12 + 3 * C44) / 5
E_V = 9 * _K * _mu / (3 * _K + _mu)
C0 = np.sqrt(E_V / RHO)
KFAC = 8 * 0.5374 * 1.25 * np.sqrt((1 - 0.0625) / 0.5) / (RHO * C0 ** 3)


def espectro(t, Fz, pad=8):
    dt = t[1] - t[0]
    n = len(Fz) * pad
    sp = np.fft.rfft(Fz, n=n) * dt / (2 * np.pi)
    w = 2 * np.pi * np.fft.rfftfreq(n, dt)
    return w, w ** 2 * np.abs(sp) ** 2


def integ(w, d, wmax=np.inf):
    m = w <= wmax
    return np.trapezoid(d[m], w[m])


def ajuste(v, R):
    x, y = np.log(v), np.log(R)
    X = np.vstack([np.ones_like(x), x]).T
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ c
    s2 = r @ r / (len(x) - 2)
    return c[1], np.sqrt((s2 * np.linalg.inv(X.T @ X))[1, 1])


def ver_hunter(s, se):
    if abs(s) < 2 * se and abs(s) < 0.2:
        return "LINEAL"
    if s > 0 and s > 2 * se:
        return "EXCESO QUE CRECE CON v"
    if s < 0 and abs(s) > 2 * se:
        return "DEFICIT QUE CRECE CON v"
    return "NO DETERMINADO"


def ver_hertz(s, se):
    if s - 1.2 > 2 * se:
        return "NO HERTZIANO"
    if abs(s - 1.2) < 2 * se:
        return "HERTZIANO"
    return "NO DETERMINADO"


D014 = {"R_full": "DEFICIT QUE CRECE CON v", "R_low": "LINEAL"}
repite = []
for k in (11, 20, 9):
    out(f"\n-- O{k:02d} --")
    R = {}
    for h in HS:
        d = D17 / f"B{k:02d}_h{h}"
        b = cargar(d / "bounce.dat")
        f = cargar(d / "fuerza_fina.dat")
        a = particion(d / "bounce.dat", N)
        a0 = particion(D16 / f"O{k:02d}_h{h}" / "bounce.dat", N)
        t, Fz = f[:, 0], f[:, 6]
        # C10: intervalo del primer contacto (Uc > 0) dentro de la ventana fina
        uc = b[:, 6] > 0
        i0 = np.argmax(uc)
        i1 = i0 + np.argmax(~uc[i0:])
        c10 = (t[0] <= b[i0, 0]) and (b[i1, 0] <= t[-1])
        w, dens = espectro(t, Fz)
        Wf, Wl = KFAC * integ(w, dens), KFAC * integ(w, dens, WC)
        Wp = KFAC * np.trapezoid(np.gradient(Fz, t) ** 2, t) / (4 * np.pi)
        w2, d2 = espectro(t[::2], Fz[::2])
        R[h] = dict(v=a["v"], a=a["a_surf"], a0=a0["a_surf"], E0=a["E0"], Wf=Wf, Wl=Wl,
                    c4=KFAC * integ(w2, d2) / Wf - 1, c2=Wf / Wp - 1, c10=c10, Fmax=Fz.max(),
                    contacto=(b[i0, 0], b[i1, 0]), ventana=(t[0], t[-1]))
    c5 = max(abs(r["a"] - r["a0"]) for r in R.values())
    c4 = max(abs(r["c4"]) for r in R.values())
    c2 = max(abs(r["c2"]) for r in R.values())
    out(f"[C5'] α_surf vs O{k:02d} de D-016: max |Δ| = {c5:.4f} (< 0.005): {'PASA' if c5 < 5e-3 else 'FALLA'}")
    out(f"[C4] 1 vs 2 pasos: max = {c4:.2e} (< 2e-2): {'PASA' if c4 < 2e-2 else 'FALLA'}")
    out(f"[C2'] FFT vs Parseval: max = {c2:.2e} (< 1e-2): {'PASA' if c2 < 1e-2 else 'FALLA'}")
    malos = [h for h, r in R.items() if not r["c10"]]
    out(f"[C10] contacto dentro de la ventana: {6 - len(malos)} de 6" +
        ("" if not malos else "; excluidas " + ", ".join(
            f"h{h} (contacto {R[h]['contacto'][0]:.2f}–{R[h]['contacto'][1]:.2f}, ventana "
            f"{R[h]['ventana'][0]:.1f}–{R[h]['ventana'][1]:.1f})" for h in malos)))
    out(f"{'h0':>6} {'v':>6} {'a_surf':>7} {'a_D016':>7} {'R_full':>6} {'R_low':>6} {'F_max':>6}")
    for h, r in R.items():
        out(f"{h:>6} {r['v']:6.3f} {r['a']:7.3f} {r['a0']:7.3f} {r['a']/(r['Wf']/r['E0']):6.2f} "
            f"{r['a']/(r['Wl']/r['E0']):6.2f} {r['Fmax']:6.1f}" + ("" if r["c10"] else "  (C10)"))
    rr = [r for r in R.values() if r["c10"]]
    v = np.array([r["v"] for r in rr])
    s, se = ajuste(v, np.array([r["Fmax"] for r in rr]))
    out(f"P10: F_max ∝ v^s, s = {s:.3f} ± {se:.3f} (n = {len(rr)}) -> «{ver_hertz(s, se)}» "
        f"(canónica: 1.59 ± 0.13)")
    vv = {}
    for key, W in (("R_full", "Wf"), ("R_low", "Wl")):
        Rv = np.array([r["a"] / (r[W] / r["E0"]) for r in rr])
        s, se = ajuste(v, Rv)
        vv[key] = ver_hunter(s, se)
        out(f"P11: {key:6s} s = {s:+.3f} ± {se:.3f} -> {vv[key]}; rango {Rv.min():.2f}–{Rv.max():.2f}")
    out("     => " + (vv["R_full"] if vv["R_full"] == vv["R_low"]
                     else "DEPENDE DE LA BANDA DE FRECUENCIAS (no se elige)"))
    repite.append(vv == D014)
out(f"\nP11 global: {'SE REPITE' if all(repite) else 'NO SE REPITE'} "
    f"(igual a D-014 en {sum(repite)} de 3 orientaciones; D-014: R_full déficit, R_low lineal)")

# =================================================================== C
out("\n=== Bloque C — P12: N_c^ef(N) con orientaciones O01–O10 ===")
REG = ["18.64", "28.15", "41.47", "58.6"]
NS = [13, 55, 79, 87]


def ruta(Nn, k, h):
    if Nn == 79:
        return D16 / f"O{k:02d}_h{h}" / "bounce.dat"
    return D17 / f"C{Nn}_O{k:02d}_h{h}" / "bounce.dat"


tab, excl = {}, []
for Nn in NS:
    for k in range(1, 11):
        for h in REG:
            a, mot = medir(ruta(Nn, k, h), Nn)
            if mot:
                excl.append(f"N={Nn} O{k:02d} h{h}: {mot}")
            else:
                tab[(Nn, k, h)] = a
ok = [k for k in range(1, 11) if all((Nn, k, h) in tab for Nn in NS for h in REG)]
out(f"C8/C9: excluidas {len(excl)}; orientaciones completas en los 4 N y 4 alturas: {len(ok)} de 10")
for e in excl:
    out("   " + e)
if len(ok) < 6:
    sys.exit("menos de 6 orientaciones completas: no se analiza (declaración)")

res = {}
out(f"{'N':>3} {'<f>':>7} {'SEM':>6} {'Nc_ef':>8} {'±':>6} {'<Nc> directa':>14} {'<α_TB> por altura':>30}")
for Nn in NS:
    fo = np.array([np.mean([tab[(Nn, k, h)]["f"] for h in REG]) for k in ok])
    fm, fs = fo.mean(), fo.std(ddof=1) / np.sqrt(len(fo))
    nc = (3 * Nn - 3) * (1 - fm) / (3 * fm)
    snc = (3 * Nn - 3) / (3 * fm ** 2) * fs
    ncd = np.array([tab[(Nn, k, h)]["Nc"] for k in ok for h in REG])
    res[Nn] = (nc, snc)
    tb = [np.mean([tab[(Nn, k, h)]["a_TB"] for k in ok]) for h in REG]
    out(f"{Nn:3d} {fm:7.3f} {fs:6.3f} {nc:8.1f} {snc:6.1f} {ncd.mean():7.1f}±{ncd.std(ddof=1)/np.sqrt(len(ncd)):5.1f} "
        + "  ".join(f"{x:.3f}" for x in tb))


def ajuste_pond(Nv, y, sy):
    x, ly, s = np.log(Nv), np.log(y), sy / y
    W = 1 / s ** 2
    X = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(X.T @ (W[:, None] * X))
    c = C @ X.T @ (W * ly)
    r = ly - X @ c
    nu = len(x) - 2
    return c[1], np.sqrt(C[1, 1]), float(r @ (W * r)) / nu if nu > 0 else np.nan


def ver_beta(b, se):
    if abs(b) < 2 * se and abs(b) * np.log(87 / 13) < np.log(2):
        return "CONSTANTE"
    if b > 2 * se:
        return "CRECE"
    if b < -2 * se:
        return "DECRECE"
    return "NO DETERMINADO"


vs = []
for nombre, ns in (("4 N (principal)", NS), ("sin N = 13", NS[1:])):
    b, se, chi = ajuste_pond(np.array(ns, float), np.array([res[n][0] for n in ns]),
                             np.array([res[n][1] for n in ns]))
    vs.append(ver_beta(b, se))
    out(f"P12 {nombre}: β = {b:+.3f} ± {se:.3f} (χ²/ν = {chi:.2f}) -> «{vs[-1]}»  "
        f"[D-015 canónica: −1.42 ± 0.32 / −0.95 ± 0.62]")
if vs[0] != vs[1]:
    out("     las dos versiones difieren: se informan ambas (como D-015)")

out("\nSecundario: meseta de α_TB por N (regla P6 de D-016: |b|·0.79 < 0.03 y |b| < 2·se)")
for Nn in NS:
    x = np.array([np.mean([tab[(Nn, k, h)]["v"] for k in ok]) for h in REG])
    yy = np.array([[tab[(Nn, k, h)]["a_TB"] for k in ok] for h in REG])
    y, sem = yy.mean(1), yy.std(1, ddof=1) / np.sqrt(len(ok))
    W = np.diag(1 / sem ** 2)
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ W @ A)
    b = (cov @ A.T @ W @ y)[0]
    se = np.sqrt(cov[0, 0])
    if abs(b) < 2 * se and abs(b) * 0.79 < 0.03:
        v_ = "MESETA"
    elif b > 2 * se:
        v_ = "CRECE"
    elif b < -2 * se:
        v_ = "DECRECE"
    else:
        v_ = "NO DETERMINADO"
    out(f"   N = {Nn:2d}: b = {b:+.4f} ± {se:.4f}; <α_TB> = {y.mean():.3f} -> «{v_}»")

LOG.parent.mkdir(parents=True, exist_ok=True)
LOG.write_text("\n".join(lineas) + "\n")
print("escrito", LOG)
