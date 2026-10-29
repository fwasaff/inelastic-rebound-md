"""
auxiliar_p3_constantes_elasticas.py — SCRIPT AUXILIAR de P3 (2026-10-29). Estático, sin MD.
Declaración previa: docs/protocolo/2026-10-29_p3_constantes_elasticas_declaracion_previa.md

Cristal FCC LJ (rc = 2.5 σ, energía desplazada, T = 0, masa 1): presión, C11, C12, C44,
c_L, c_T ([100]) y c_R para la superficie (001), propagación [100] (semiespacio cúbico).

Uso:  python3 scripts/auxiliar_p3_constantes_elasticas.py
"""
import numpy as np
from scipy.optimize import brentq

RC, A0 = 2.5, 1.5496
MEDIDAS = {"libre (placa 4.65σ)": [4.76],
           "frente profunda, 3 alturas": [5.66, 5.83, 6.04],
           "frente profunda, rango 7 alturas": [5.7, 6.2]}


def phi(r):
    """LJ truncado en rc con energía desplazada (pair_modify shift yes)."""
    sh = 4 * (RC ** -12 - RC ** -6)
    return np.where(r < RC, 4 * (r ** -12 - r ** -6) - sh, 0.0)


def dphi(r):
    return np.where(r < RC, 4 * (-12 * r ** -13 + 6 * r ** -7), 0.0)


def vecinos(a, rmax=3.3):
    n = int(np.ceil(2 * rmax / a)) + 1
    g = np.arange(-n, n + 1)
    I, J, K = np.meshgrid(g, g, g, indexing="ij")
    m = ((I + J + K) % 2 == 0) & ~((I == 0) & (J == 0) & (K == 0))
    v = a * 0.5 * np.stack([I[m], J[m], K[m]], 1)
    return v[np.linalg.norm(v, axis=1) < rmax]


def U(a, F=np.eye(3)):
    """Energía por átomo bajo F (red FCC de parámetro a)."""
    r = np.linalg.norm(vecinos(a) @ F.T, axis=1)
    return 0.5 * np.sum(phi(r))


def presion(a, d=1e-6):
    """P = −dU/dV con V = a³/4 por átomo."""
    V = lambda aa: aa ** 3 / 4
    return -(U(a + d) - U(a - d)) / (V(a + d) - V(a - d))


def constantes(a, d=1e-4):
    v0 = a ** 3 / 4
    I = np.eye(3)
    e = lambda M: U(a, I + M)
    U0 = e(0 * I)
    E11 = np.zeros((3, 3)); E11[0, 0] = d
    C11 = (e(E11) + e(-E11) - 2 * U0) / d ** 2 / v0
    Ed = np.zeros((3, 3)); Ed[0, 0] = d; Ed[1, 1] = d
    s = (e(Ed) + e(-Ed) - 2 * U0) / d ** 2 / v0          # = 2 C11 + 2 C12
    C12 = s / 2 - C11
    E12 = np.zeros((3, 3)); E12[0, 1] = d; E12[1, 0] = d
    C44 = (e(E12) + e(-E12) - 2 * U0) / d ** 2 / v0 / 4
    return C11, C12, C44


def rayleigh(C11, C12, C44, rho):
    """Velocidad de Rayleigh: superficie (001), propagación [100], plano x-z, cúbico.

    u = (ux, uz) exp(ik(x − ct)) exp(−k q z). Con r = ρc²:
      (C11 − r − C44 q²) ux + i (C12 + C44) q uz = 0
      i (C12 + C44) q ux + (C44 − r − C11 q²) uz = 0
    det = 0  →  C11 C44 q⁴ + B q² + (C11 − r)(C44 − r) = 0,
      B = (C12 + C44)² − C11 (C11 − r) − C44 (C44 − r).
    Para cada raíz con Re q > 0: (ux, uz) = (i (C12 + C44) q, −(C11 − r − C44 q²)).
    Borde libre en z = 0:  σzz/k = i C12 ux − C11 q uz = 0,  σxz/k = C44 (−q ux + i uz) = 0.
    """
    def det_borde(c):
        r = rho * c * c
        B = (C12 + C44) ** 2 - C11 * (C11 - r) - C44 * (C44 - r)
        q2 = np.roots([C11 * C44, B, (C11 - r) * (C44 - r)]).astype(complex)
        q = np.sqrt(q2)
        q = np.where(q.real < 0, -q, q)
        cols = []
        for qi in q:
            ux = 1j * (C12 + C44) * qi
            uz = -(C11 - r - C44 * qi ** 2)
            cols.append([1j * C12 * ux - C11 * qi * uz, C44 * (-qi * ux + 1j * uz)])
        return np.linalg.det(np.array(cols).T)

    ct = np.sqrt(C44 / rho)
    cs = np.linspace(0.3 * ct, 0.999 * ct, 4000)
    dc = np.array([det_borde(c) for c in cs])
    # σzz es real y σxz imaginario: el determinante es real o imaginario puro; se toma
    # la componente no nula (la elección se hace una vez sobre toda la rejilla).
    parte = np.imag if np.max(np.abs(dc.imag)) > np.max(np.abs(dc.real)) else np.real
    d = parte(dc)
    cambios = np.where(np.sign(d[:-1]) * np.sign(d[1:]) < 0)[0]
    if cambios.size == 0:
        return np.nan
    i = cambios[0]
    return brentq(lambda c: parte(det_borde(c)), cs[i], cs[i + 1])


def main():
    rho = 4 / A0 ** 3
    P = presion(A0)
    a_star = brentq(presion, 1.50, 1.60)
    print("=" * 78)
    print(f"a0 = {A0},  ρ = {rho:.4f},  rc = {RC}, energía desplazada")
    print(f"P(a0) = {P:+.4f} ε/σ³;  a0* (P = 0) = {a_star:.4f}  (Δ = {100*(a_star/A0-1):+.2f} %)")
    print("=" * 78)
    for nom, a in (("a0 (simulación)", A0), ("a0* (P = 0)", a_star)):
        rho_a = 4 / a ** 3
        C11, C12, C44 = constantes(a)
        cL, cT = np.sqrt(C11 / rho_a), np.sqrt(C44 / rho_a)
        cR = rayleigh(C11, C12, C44, rho_a)
        print(f"\n[{nom}]  a = {a:.4f}  ρ = {rho_a:.4f}  P = {presion(a):+.4f}")
        print(f"  C11 = {C11:8.3f}  C12 = {C12:8.3f}  C44 = {C44:8.3f}   "
              f"Cauchy C12−C44 = {C12 - C44:+.3f}   anisotropía 2C44/(C11−C12) = {2*C44/(C11-C12):.3f}")
        print(f"  |P|/C44 = {abs(presion(a))/C44:.3f}")
        print(f"  c_L[100] = {cL:.3f}   c_T[100] = {cT:.3f}   c_R(001)[100] = {cR:.3f} σ/τ   "
              f"(c_R/c_T = {cR/cT:.3f})")
        if nom.startswith("a0 ("):
            res = (cL, cT, cR)
    cL, cT, cR = res
    print("\n" + "=" * 78)
    print("Comparación con lo medido (sin ajustar nada)")
    print("=" * 78)
    for k, vals in MEDIDAS.items():
        for c in vals:
            if abs(c - cR) / cR < 0.10:
                v = "compatible con Rayleigh (±10 %)"
            elif cR < c <= cT:
                v = "más rápida que Rayleigh, por debajo de c_T"
            elif c > cT:
                v = "por encima de c_T: no es onda superficial"
            else:
                v = "más lenta que Rayleigh"
            print(f"  {k:<34} {c:5.2f}   c/c_R = {c/cR:.3f}   → {v}")
    print(f"\n  c_L = 8.28 (CLAUDE.md/notas): calculada {cL:.3f}  (Δ = {100*(8.28/cL-1):+.1f} %) → "
          f"{'VERIFICADO (≤3 %)' if abs(8.28/cL-1) <= 0.03 else 'NO VERIFICADO'}")


if __name__ == "__main__":
    main()
