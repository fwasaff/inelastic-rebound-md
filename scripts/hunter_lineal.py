"""
hunter_lineal.py — Base lineal de Hunter (1957) para alpha_surf y criterio de reflexion de Wu (2005).

Declaracion previa: docs/protocolo/2026-12-14_hunter_lineal_declaracion_previa.md
(sha256 78571a109a88..., escrita antes de este codigo). Post-proceso, sin MD nueva.

Que hace, por corrida (N=79, c_ps=0, dt=0.005, T_ball=0; losas 8x8x6, 12x12x8, 16x16x10, 24x24x14):
  - alpha_surf, E0, v  : identico a analizar_recalculo_superficie.py
  - F(t) = M dVcmz/dt + M g  (balance de momento de la bola)
  - T_c  : duracion del bloque Uc>0 del primer contacto
  - W_H  : Hunter ec. 20, f(w) = (2pi)^-1 int f e^{-iwt} dt,
           W = K * int_0^inf w^2 |f(w)|^2 dw,  K = 8 beta (1+nu) sqrt((1-nu^2)/(1-2nu)) / (rho C0^3)
           con int_0^inf w^2|f|^2 dw = (4 pi)^-1 int (dF/dt)^2 dt (Parseval); control con FFT.
  - R = alpha_surf / (W_H/E0);  N_e = T_c / (2 L / c_L),  L = (Nz-2) a0.
Luego aplica las reglas P1, P2, P3 de la declaracion.

Uso: python3 scripts/hunter_lineal.py
Salida: stdout + resultados/superficie/hunter_lineal.log (+ .npz con las fuerzas)
"""
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
ACT = ROOT / "data/outputs/activo"
OLD = ROOT / "data/outputs/terminado/cluster_N79"
LOG = ROOT / "resultados/superficie/hunter_lineal.log"
NPZ = ROOT / "data/outputs/activo/hunter_lineal_fuerzas.npz"

G, N = 0.026, 79
M = float(N)
A0 = 1.5496
CL = 9.534                      # [001], D-010
C11, C12, C44, RHO = 97.72, 55.63, 55.63, 1.075   # D-010
A_CONT = 2.0                    # radio de contacto fijo para la fraccion fuera de validez
HS = ["11.03", "18.64", "28.15", "41.47", "58.6", "79.53"]
NZ = {"8x8x6": 6, "12x12x8": 8, "16x16x10": 10, "24x24x14": 14}

lines = []


def out(s=""):
    print(s)
    lines.append(s)


# ------------------------------------------------------------ medio isotropo equivalente
def isotropo(kind):
    K = (C11 + 2 * C12) / 3
    if kind == "voigt":
        mu = (C11 - C12 + 3 * C44) / 5
    else:  # reuss
        mu = 5 * (C11 - C12) * C44 / (4 * C44 + 3 * (C11 - C12))
    E = 9 * K * mu / (3 * K + mu)
    nu = (3 * K - 2 * mu) / (2 * (3 * K + mu))
    C0 = np.sqrt(E / RHO)
    # producto beta(1+nu)sqrt((1-nu^2)/(1-2nu)): 0.919 (nu=1/4), 0.904 (nu=1/3), Hutchings 1979
    if abs(nu - 0.25) < 1e-9:
        prod = 0.5374 * 1.25 * np.sqrt((1 - 0.0625) / 0.5)
    else:
        prod = 0.919 + (0.904 - 0.919) * (nu - 0.25) / (1 / 3 - 0.25)
    Kfac = 8 * prod / (RHO * C0 ** 3)
    return dict(E=E, nu=nu, C0=C0, prod=prod, K=Kfac)


ISO = {k: isotropo(k) for k in ("voigt", "reuss")}


def w_parseval(t, F, Kfac):
    dF = np.gradient(F, t)
    integ = np.trapezoid(dF ** 2, t) / (4 * np.pi)
    return Kfac * integ, integ


def w_fft(t, F, Kfac, pad=16):
    dt = t[1] - t[0]
    n = len(F) * pad
    spec = np.fft.rfft(F, n=n) * dt / (2 * np.pi)     # f(w) con la convencion de Hunter
    w = 2 * np.pi * np.fft.rfftfreq(n, dt)
    dens = w ** 2 * np.abs(spec) ** 2
    integ = np.trapezoid(dens, w)
    wc = CL / A_CONT
    frac_alta = np.trapezoid(dens[w > wc], w[w > wc]) / integ
    return Kfac * integ, integ, frac_alta


# ------------------------------------------------------------ C1: pulso de Hunter
def control_c1():
    m1, Z0, V0 = 3.0, 0.7, 1.3
    w0 = 1.068 * V0 / Z0
    M0 = m1 * Z0 * w0 ** 2
    t = np.linspace(-np.pi / (2 * w0) - 1, np.pi / (2 * w0) + 1, 200001)
    F = np.where(np.abs(t) <= np.pi / (2 * w0), M0 * np.cos(w0 * t), 0.0)
    iso = ISO["voigt"]
    Wn, _ = w_parseval(t, F, iso["K"])
    Wf, _, _ = w_fft(t, F, iso["K"], pad=2)
    W41 = 1.068 ** 5 * iso["prod"] / (RHO * iso["C0"] ** 3) * m1 ** 2 * Z0 ** -3 * V0 ** 5
    return Wn / W41 - 1, Wf / W41 - 1


# ------------------------------------------------------------ corridas
def ruta(tam, h):
    if tam == "8x8x6":
        return OLD / f"h0_{h}/bounce.dat"
    if tam == "12x12x8":
        return ACT / f"verificacion_B/B2_12x12x8_h{h}/bounce.dat"
    if tam == "16x16x10":
        p = ACT / f"recalculo_superficie/S16_h{h}/bounce.dat"
        q = ACT / f"verificacion_B/B2_16x16x10_h{h}/bounce.dat"
        return p if p.exists() else q
    return ACT / f"recalculo_superficie/S24_h{h}/bounce.dat"


def analizar(path, tam):
    d = np.loadtxt(path, comments="#")
    t, Z, vz, Uc, KS, PE = d[:, 0], d[:, 1], d[:, 2], d[:, 6], d[:, 9], d[:, 10]
    # --- particion (identica a analizar_recalculo_superficie.py)
    mins, _ = find_peaks(-Z, prominence=0.5, distance=50)
    maxs, _ = find_peaks(Z, prominence=0.5, distance=50)
    if not len(mins) or not len(maxs):
        return None
    z0 = Z[mins].mean()
    h0 = Z[0] - z0
    E0 = N * G * h0
    i1 = maxs[0]
    a_surf = ((KS[i1] + PE[i1]) - (KS[0] + PE[0])) / E0
    v = np.sqrt(2 * G * h0)
    # --- fuerza y ventana del primer contacto
    F = M * np.gradient(vz, t) + M * G
    k = int(np.argmin(Z[:i1]))
    on = Uc > 0
    if not on[k]:
        # el minimo de Zcm puede caer un paso fuera; buscar el Uc>0 mas cercano
        cand = np.where(on[:i1])[0]
        k = cand[np.argmin(np.abs(cand - k))]
    i = k
    while i > 0 and on[i - 1]:
        i -= 1
    j = k
    while j < len(t) - 1 and on[j + 1]:
        j += 1
    Tc = t[j] - t[i]
    dt = t[1] - t[0]
    m = int(round(0.5 / dt))
    sl = slice(max(i - m, 0), j + m + 1)
    tw, Fw = t[sl], F[sl].copy()
    pre = (t < t[i] - 0.2) & (t > t[i] - 5.0)
    c3 = np.max(np.abs(F[pre])) / F[sl].max() if pre.any() else np.nan
    # --- Hunter
    res = dict(tam=tam, v=v, E0=E0, a_surf=a_surf, Tc=Tc, Fmax=Fw.max(), c3=c3,
               tw=tw, Fw=Fw)
    for kind, iso in ISO.items():
        Wp, _ = w_parseval(tw, Fw, iso["K"])
        Wf, _, frac = w_fft(tw, Fw, iso["K"])
        res[f"W_{kind}"] = Wp
        res[f"Wfft_{kind}"] = Wf
        res["frac_alta"] = frac
    res["R"] = a_surf / (res["W_voigt"] / E0)
    res["R_reuss"] = a_surf / (res["W_reuss"] / E0)
    L = (NZ[tam] - 2) * A0
    res["L"] = L
    res["Ne"] = Tc / (2 * L / CL)
    return res


def ajuste(v, R):
    x, y = np.log(v), np.log(R)
    X = np.vstack([np.ones_like(x), x]).T
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ coef
    dof = len(x) - 2
    s2 = r @ r / dof
    cov = s2 * np.linalg.inv(X.T @ X)
    return coef[1], np.sqrt(cov[1, 1])


def veredicto_p1(s, se):
    if abs(s) < 2 * se and abs(s) < 0.2:
        return "LINEAL"
    if s > 0 and s > 2 * se:
        return "EXCESO QUE CRECE CON v (firma no lineal)"
    if s < 0 and abs(s) > 2 * se:
        return "DEFICIT QUE CRECE CON v"
    return "NO DETERMINADO"


# ============================================================ main
out("Base lineal de Hunter para alpha_surf + criterio de Wu  (declaracion sha256 78571a109a88...)")
out("N=79, c_ps=0, dt=0.005, T_ball=0. F = M dVcmz/dt + M g. L = (Nz-2) a0, c_L = 9.534.\n")
for k, iso in ISO.items():
    out(f"  medio isotropo {k:5s}: E={iso['E']:.2f} nu={iso['nu']:.4f} C0={iso['C0']:.3f} "
        f"beta(1+nu)sqrt(..)={iso['prod']:.4f}  K={iso['K']:.4e}")
e1, e2 = control_c1()
out(f"\n[C1] pulso de Hunter vs su ec. 41: Parseval {e1:+.2e}, FFT {e2:+.2e} (criterio < 1e-2): "
    f"{'PASA' if max(abs(e1), abs(e2)) < 1e-2 else 'FALLA'}")

TAMS = ["8x8x6", "12x12x8", "16x16x10", "24x24x14"]
R = {}
for tam in TAMS:
    for h in HS:
        p = ruta(tam, h)
        if p.exists():
            r = analizar(p, tam)
            if r is not None:
                R[(tam, h)] = r

c2 = max(abs(r["Wfft_voigt"] / r["W_voigt"] - 1) for r in R.values())
c3 = max(r["c3"] for r in R.values())
out(f"[C2] max |W_fft/W_parseval - 1| = {c2:.2e} (criterio < 1e-2): {'PASA' if c2 < 1e-2 else 'FALLA'}")
out(f"[C3] max |F| en caida libre / F_max = {c3:.2e} (criterio < 1e-2): {'PASA' if c3 < 1e-2 else 'FALLA'}")

out(f"\n{'losa':>9} {'h0':>6} {'v':>6} {'a_surf':>7} {'W_H/E0':>7} {'R':>6} {'R_Reuss':>7} "
    f"{'T_c':>5} {'N_e':>5} {'F_max':>6} {'frac w>c/a':>10}")
for tam in TAMS:
    for h in HS:
        r = R.get((tam, h))
        if r is None:
            continue
        out(f"{tam:>9} {h:>6} {r['v']:6.3f} {r['a_surf']:7.3f} {r['W_voigt']/r['E0']:7.4f} "
            f"{r['R']:6.2f} {r['R_reuss']:7.2f} {r['Tc']:5.2f} {r['Ne']:5.2f} {r['Fmax']:6.1f} "
            f"{r['frac_alta']:10.3f}")
    out()

# ------------------------------------------------------------ P1
out("P1. Forma en v: log R = a + s log v")
res_p1 = {}
for etiqueta, tam, vmax in [("PRINCIPAL 24x24x14, 6 alturas", "24x24x14", 9),
                             ("secundario 16x16x10, 6 alturas", "16x16x10", 9),
                             ("secundario 24x24x14, bola solida v<=1.72", "24x24x14", 1.72),
                             ("secundario 16x16x10, bola solida v<=1.72", "16x16x10", 1.72)]:
    rr = [R[(tam, h)] for h in HS if (tam, h) in R and R[(tam, h)]["v"] <= vmax + 1e-3]
    v = np.array([r["v"] for r in rr])
    Rv = np.array([r["R"] for r in rr])
    s, se = ajuste(v, Rv)
    ver = veredicto_p1(s, se)
    res_p1[etiqueta] = ver
    out(f"  {etiqueta:45s} n={len(rr)}  s = {s:+.3f} +- {se:.3f}  -> {ver}")
    out(f"      R medio = {Rv.mean():.2f} (Voigt); Reuss: "
        f"{np.mean([r['R_reuss'] for r in rr]):.2f}")
vers = list(res_p1.values())
if len(set(vers[:2] + vers[2:])) > 1:
    out("  NOTA: principal y secundarios no coinciden (se reporta, no se elige).")

# ------------------------------------------------------------ P2
out("\nP2. Criterio de Wu vs deficit de alpha_surf respecto de 24x24x14")
for S in ["8x8x6", "16x16x10"]:
    D, Ne = [], []
    for h in HS:
        a, b = R.get((S, h)), R.get(("24x24x14", h))
        if a and b:
            D.append(1 - a["a_surf"] / b["a_surf"])
            Ne.append(a["Ne"])
            out(f"  {S:>9} h0={h:>6} v={a['v']:.3f}  N_e={a['Ne']:.2f}  D={D[-1]:+.3f}")
    D, Ne = np.array(D), np.array(Ne)
    rho = spearmanr(Ne, D).correlation
    out(f"  {S}: D>0 en {np.sum(D > 0)}/{len(D)};  Spearman(N_e, D) = {rho:+.2f};  "
        f"N_e>1 en {np.sum(Ne > 1)}/{len(Ne)}")
    if S == "8x8x6":
        i_, ii_, iii_ = np.all(D > 0), rho >= 0.6, np.sum(Ne > 1) >= 5
        if not i_ or rho <= 0:
            v2 = "NO APOYA"
        elif i_ and ii_ and iii_:
            v2 = "APOYA"
        else:
            v2 = "PARCIAL"
        out(f"  -> P2 (regla sobre 8x8x6): (i) {i_}  (ii) {ii_}  (iii) {iii_}  => {v2}")

# ------------------------------------------------------------ P3
out("\nP3 (ciega). Delta = a_surf(24) - a_surf(16)")
vv, DD, ok_pos, ok_peq = [], [], True, True
for h in HS:
    a, b = R.get(("16x16x10", h)), R.get(("24x24x14", h))
    if a and b:
        dlt = b["a_surf"] - a["a_surf"]
        nuevo = h in ("11.03", "28.15", "41.47", "58.6")
        vv.append(a["v"]); DD.append(dlt)
        if nuevo and dlt <= 0:
            ok_pos = False
        if a["Ne"] < 1 and abs(dlt) >= 0.02:
            ok_peq = False
        out(f"  h0={h:>6} v={a['v']:.3f}  a16={a['a_surf']:.3f} a24={b['a_surf']:.3f}  "
            f"Delta={dlt:+.3f}  N_e(16)={a['Ne']:.2f}  {'(no vista)' if nuevo else '(ya vista)'}")
rho3 = spearmanr(vv, DD).correlation
out(f"  clausula 1, Delta>0 en las 4 no vistas: {'SE CUMPLE' if ok_pos else 'NO SE CUMPLE'}")
out(f"  clausula 2, Spearman(v, Delta) = {rho3:+.2f} (<= -0.5): "
    f"{'SE CUMPLE' if rho3 <= -0.5 else 'NO SE CUMPLE'}")
out(f"  clausula 3, |Delta|<0.02 donde N_e(16)<1: {'SE CUMPLE' if ok_peq else 'NO SE CUMPLE'}")

LOG.parent.mkdir(parents=True, exist_ok=True)
LOG.write_text("\n".join(lines) + "\n")
np.savez(NPZ, **{f"{k[0]}_{k[1]}_t": r["tw"] for k, r in R.items()},
         **{f"{k[0]}_{k[1]}_F": r["Fw"] for k, r in R.items()})
print(f"\n[log] {LOG}\n[npz] {NPZ}")
