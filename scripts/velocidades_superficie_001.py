"""
velocidades_superficie_001.py — velocidades teóricas en la superficie (001) del cristal LJ
(C11, C12, C44 de D-010) para las direcciones [100] y [110]: c_L, c_T (dos polarizaciones) y
la onda de Rayleigh sagital (problema de contorno sagital, simetría ortotrópica).
Validación: [100] debe dar c_R = 5.258 (D-010, scripts/auxiliar_p3_constantes_elasticas.py).
Uso: python3 scripts/velocidades_superficie_001.py
"""
import numpy as np
from scipy.optimize import brentq

C11, C12, C44, RHO = 97.717, 55.629, 55.629, 1.075


def rayleigh_sagital(c11, c13, c33, c55, rho, cmax):
    """c11: rigidez a lo largo de la propagación (x); c33: normal (z); c55 cizalla xz."""
    def det(c):
        X = rho * c**2
        # Christoffel en el plano xz con u ~ exp(ik(x + p z)): cuártica en p
        a4 = c33 * c55
        a2 = c55 * (c55 - X) + c33 * (c11 - X) - (c13 + c55) ** 2
        a0 = (c11 - X) * (c55 - X)
        ps = np.roots([a4, 0, a2, 0, a0])
        ps = [p for p in ps if p.imag > 1e-12]  # decaen hacia z>0 (dentro del sólido, convención)
        if len(ps) != 2:
            return np.nan
        M = []
        for p in ps:
            # vector propio (ux, uz)
            A = np.array([[c11 + c55 * p**2 - X, (c13 + c55) * p],
                          [(c13 + c55) * p, c55 + c33 * p**2 - X]])
            u = np.array([-A[0, 1], A[0, 0]]) if abs(A[0, 0]) + abs(A[0, 1]) > 1e-12 else np.array([A[1, 1], -A[1, 0]])
            # tracciones en z = 0: s_zz = c13 ux,x + c33 uz,z ; s_xz = c55 (ux,z + uz,x)
            szz = c13 * u[0] + c33 * p * u[1]
            sxz = c55 * (p * u[0] + u[1])
            M.append([szz, sxz])
        d = np.linalg.det(np.array(M).T)
        return d.real if abs(d.real) > abs(d.imag) else d.imag
    cs = np.linspace(0.3 * cmax, 0.9999 * cmax, 4000)
    ds = np.array([det(c) for c in cs])
    for i in range(len(cs) - 1):
        if np.isfinite(ds[i]) and np.isfinite(ds[i + 1]) and ds[i] * ds[i + 1] < 0:
            return brentq(det, cs[i], cs[i + 1])
    return np.nan


if __name__ == "__main__":
    # [100]
    cL100, cT100 = np.sqrt(C11 / RHO), np.sqrt(C44 / RHO)
    cR100 = rayleigh_sagital(C11, C12, C11, C44, RHO, cT100)
    # [110]: rigideces rotadas 45° en el plano (001)
    c11p = (C11 + C12 + 2 * C44) / 2
    cL110 = np.sqrt(c11p / RHO)
    cTz110 = np.sqrt(C44 / RHO)                 # polarización [001] (sagital vertical)
    cTh110 = np.sqrt((C11 - C12) / (2 * RHO))   # polarización [1-10] (horizontal, SH)
    cR110 = rayleigh_sagital(c11p, C12, C11, C44, RHO, min(cL110, cTz110))
    print(f"[100]: c_L = {cL100:.3f}  c_T = {cT100:.3f} (las dos)  c_R = {cR100:.3f}  (D-010: 5.258)")
    print(f"[110]: c_L = {cL110:.3f}  c_T(SV,[001]) = {cTz110:.3f}  c_T(SH,[1-10]) = {cTh110:.3f}  "
          f"c_R(sagital) = {cR110:.3f}")
    if cR110 > cTh110:
        print("       c_R(sagital,[110]) > c_T(SH): la onda sagital es más rápida que la cizalla horizontal;"
              " por simetría no se acopla a ella en [110] exacto, pero se vuelve pseudo-onda fuera de [110].")
