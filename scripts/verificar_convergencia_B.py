"""
Parte B de la verificación numérica (D-012): B1 convergencia en dt, B2 tamaño.
Criterios fijados ANTES de ver los datos en
docs/protocolo/2026-11-15_verificacion_numerica_declaracion_previa.md:

  B1  convergido si |Q(0.005) - Q(0.0025)| < 0.01 en cada alpha (Q = e1, a_CM,
      a_TB, a_surf). Orden observado p = log2(|Q1-Q2| / |Q2-Q3|), dt = .01/.005/.0025.
      Con bola fundida (v~2) se compara la distribucion sobre replicas, no el valor
      unico; si solo converge asi se anota «convergencia solo estadistica».
  B2  convergido si a_surf cambia < 0.01 entre las dos superficies mayores.

La particion se calcula con el MISMO metodo que analizar_cluster_sweep.py
(primer maximo de Zcm tras el primer minimo; z0 = media de minimos).

Uso: python3 scripts/verificar_convergencia_B.py
Salida: stdout + resultados/superficie/verificacion_B.log
"""
import sys
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parent.parent
BASE = ROOT / "data/outputs/activo/verificacion_B"
LOG = ROOT / "resultados/superficie/verificacion_B.log"
G, N, TOL = 0.026, 79, 0.01
DTS = ["0.01", "0.005", "0.0025"]
KEYS = ["e1", "a_CM", "a_TB", "a_surf"]
H_LOW, H_HIGH = "18.64", "79.53"

lines = []
def out(s=""):
    print(s); lines.append(s)


def particion(path):
    d = np.loadtxt(path, comments="#")
    Z, TB, KS, PE = d[:, 1], d[:, 4], d[:, 9], d[:, 10]
    mins, _ = find_peaks(-Z, prominence=0.5, distance=50)
    maxs, _ = find_peaks(Z, prominence=0.5, distance=50)
    if not len(mins) or not len(maxs):
        return None
    z0 = Z[mins].mean()
    h0 = Z[0] - z0
    E0 = N * G * h0
    i = maxs[0]
    h1 = Z[i] - z0
    a_CM = N * G * h1 / E0
    a_surf = ((KS[i] + PE[i]) - (KS[0] + PE[0])) / E0
    return dict(e1=np.sqrt(max(0, h1 / h0)), a_CM=a_CM, a_TB=TB[i] / E0,
                a_surf=a_surf, a_ball=1 - a_CM - a_surf, v=np.sqrt(2 * G * h0),
                pasos=len(d))


def cargar(nombre):
    p = BASE / nombre / "bounce.dat"
    if not (BASE / nombre / "DONE").exists() or not p.exists():
        return None
    return particion(p)


def orden(q1, q2, q3):
    a, b = abs(q1 - q2), abs(q2 - q3)
    if b < 1e-9 or a < 1e-9:
        return float("nan")
    return float(np.log2(a / b))


def veredicto(ok):
    return "PASA" if ok else "FALLA"


out(f"Verificacion B (N={N}, c_ps=0, T_ball=0 salvo replicas). Tolerancia {TOL} en cada alpha.")
out("Nota: bounce.dat se muestrea cada 20 pasos, asi que la resolucion temporal del pico "
    "es 0.2/0.1/0.05 tau para dt=.01/.005/.0025.\n")

# --------------------------------------------------------------- B1 deterministas
out("=" * 78 + "\nB1a. Convergencia en dt, corridas deterministas\n" + "=" * 78)
resumen = {}
for h in (H_LOW, H_HIGH):
    R = [cargar(f"B1_det_h{h}_dt{dt}") for dt in DTS]
    if any(r is None for r in R):
        out(f"h0={h}: faltan corridas"); continue
    out(f"\nh0={h}  v_imp={R[1]['v']:.3f}")
    out(f"{'dt':>8} " + " ".join(f"{k:>9}" for k in KEYS) + f" {'a_ball':>9}")
    for dt, r in zip(DTS, R):
        out(f"{dt:>8} " + " ".join(f"{r[k]:9.4f}" for k in KEYS) + f" {r['a_ball']:9.4f}")
    d12 = {k: abs(R[1][k] - R[2][k]) for k in KEYS}
    d01 = {k: abs(R[0][k] - R[1][k]) for k in KEYS}
    out(f"{'|.01-.005|':>8} " + " ".join(f"{d01[k]:9.4f}" for k in KEYS))
    out(f"{'|.005-.0025|':>8} " + " ".join(f"{d12[k]:9.4f}" for k in KEYS))
    out(f"{'orden p':>8} " + " ".join(f"{orden(R[0][k], R[1][k], R[2][k]):9.2f}" for k in KEYS))
    ok = all(d12[k] < TOL for k in KEYS)
    resumen[h] = ok
    out(f"-> B1a h0={h}: {veredicto(ok)} (max |dif| = {max(d12.values()):.4f})")

# --------------------------------------------------------------- B1 replicas
out("\n" + "=" * 78 + f"\nB1b. Replicas (T_ball=0.01, seeds 1-4) a h0={H_HIGH} (bola fundida)\n" + "=" * 78)
seeds = [1, 2, 3, 4]
M = {dt: [cargar(f"B1_rep_h{H_HIGH}_s{s}_dt{dt}") for s in seeds] for dt in DTS}
if all(r is not None for dt in DTS for r in M[dt]):
    out(f"{'dt':>8} " + " ".join(f"{k + ' (m±sd)':>17}" for k in KEYS))
    A = {}
    for dt in DTS:
        A[dt] = {k: np.array([r[k] for r in M[dt]]) for k in KEYS}
        out(f"{dt:>8} " + " ".join(f"{A[dt][k].mean():8.4f}±{A[dt][k].std(ddof=1):6.4f}" for k in KEYS))
    out("\nDiferencia pareada por semilla, dt=.005 menos dt=.0025 (misma velocidad inicial):")
    ok_mean, ok_each = True, True
    for k in KEYS:
        dif = A["0.005"][k] - A["0.0025"][k]
        sem = dif.std(ddof=1) / np.sqrt(len(dif))
        out(f"  {k:7}: media {dif.mean():+.4f}  sem {sem:.4f}  por semilla "
            + " ".join(f"{x:+.4f}" for x in dif))
        ok_mean &= abs(dif.mean()) < TOL
        ok_each &= bool(np.all(np.abs(dif) < TOL))
    out("Dispersion entre semillas a dt=.0025 (sd): "
        + " ".join(f"{k}={A['0.0025'][k].std(ddof=1):.4f}" for k in KEYS))
    out(f"-> B1b media pareada < {TOL}: {veredicto(ok_mean)}; "
        f"cada semilla < {TOL}: {veredicto(ok_each)}")
    if ok_mean and not ok_each:
        out("   => convergencia SOLO ESTADISTICA (la media converge, el valor por trayectoria no).")
else:
    out("faltan corridas de replicas")

# --------------------------------------------------------------- B2
out("\n" + "=" * 78 + "\nB2. Independencia del tamano de la superficie (dt=0.005)\n" + "=" * 78)
for h in (H_LOW, H_HIGH):
    S = {"8x8x6": cargar(f"B1_det_h{h}_dt0.005"),
         "12x12x8": cargar(f"B2_12x12x8_h{h}"),
         "16x16x10": cargar(f"B2_16x16x10_h{h}")}
    if any(v is None for v in S.values()):
        out(f"h0={h}: faltan corridas"); continue
    out(f"\nh0={h}")
    out(f"{'superficie':>10} " + " ".join(f"{k:>9}" for k in KEYS) + f" {'a_ball':>9}")
    for n, r in S.items():
        out(f"{n:>10} " + " ".join(f"{r[k]:9.4f}" for k in KEYS) + f" {r['a_ball']:9.4f}")
    d = abs(S["12x12x8"]["a_surf"] - S["16x16x10"]["a_surf"])
    d_all = max(abs(S["12x12x8"][k] - S["16x16x10"][k]) for k in KEYS)
    out(f"|a_surf(12)-a_surf(16)| = {d:.4f}  (max sobre los 4 observables: {d_all:.4f})")
    out(f"-> B2 h0={h}: {veredicto(d < TOL)}")

LOG.parent.mkdir(parents=True, exist_ok=True)
LOG.write_text("\n".join(lines) + "\n")
print(f"\n[log] {LOG}")
