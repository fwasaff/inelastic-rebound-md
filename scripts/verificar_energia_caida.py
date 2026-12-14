#!/usr/bin/env python3
"""Verificación numérica sin MD nueva: caída libre y deriva de energía total.

Implementa la Parte A de
docs/protocolo/2026-11-15_verificacion_numerica_declaracion_previa.md
(criterios fijados ANTES de calcular).

  A1. Caída libre: Vcmz = -g t, Zcm = h0 - g t^2/2 mientras Uc == 0.
  A2. Deriva de E_tot = KB3d + TB + VB + 0.5*Uc + PE_surf + KS + UF en toda la
      corrida, en unidades de E0 = M g (Zcm(0) - z0), z0 = min Zcm.

Uso:
  python3 scripts/verificar_energia_caida.py [dir_corrida ...]
Sin argumentos recorre data/outputs/activo/*/bounce.dat.
"""
import sys
import glob
import os
import numpy as np

G = 0.026
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def usa_esponja(d):
    log = os.path.join(d, "lammps.log")
    if not os.path.exists(log):
        return None
    with open(log, errors="ignore") as f:
        for linea in f:
            if linea.startswith("ESPONJA 5 anillos"):
                return True
    return False


def analizar(d):
    datos = np.loadtxt(os.path.join(d, "bounce.dat"))
    nombre = os.path.basename(d.rstrip("/"))
    if datos.shape[1] < 11:
        return nombre, None, "sin columnas KS/PE_surf (formato antiguo)"
    t, z, vz, KB, TB, VB, Uc, UF, KB3d, KS, PEs = datos[:, :11].T
    N = round(UF[0] / (G * z[0]))  # UF = M g Zcm, M = N (masa 1)

    # A1: caída libre mientras Uc == 0 exacto, hasta antes del primer Uc != 0
    libre = np.flatnonzero(Uc != 0)
    i_fin = libre[0] if libre.size else len(t)
    tl, zl, vl = t[:i_fin], z[:i_fin], vz[:i_fin]
    # `time` se imprime con 5-6 cifras: la columna de tiempo es la referencia
    err_v = np.max(np.abs(vl + G * tl))
    err_z = np.max(np.abs(zl - (z[0] - 0.5 * G * tl**2)))

    # A2: deriva de energía
    E = KB3d + TB + VB + 0.5 * Uc + PEs + KS + UF
    z0 = z.min()
    E0 = N * G * (z[0] - z0)
    dE = E - E[0]
    return nombre, dict(
        N=N, h_eff=z[0] - z0, v_imp=np.sqrt(2 * G * (z[0] - z0)),
        n_libre=i_fin, err_v=err_v, err_z=err_z,
        deriva_max=np.max(np.abs(dE)) / E0, deriva_neta=dE[-1] / E0,
        E0=E0, Etot_abs=abs(E[0]),
    ), None


def main():
    dirs = sys.argv[1:] or sorted(
        os.path.dirname(p) for p in glob.glob(
            os.path.join(RAIZ, "data/outputs/activo/*/bounce.dat")))
    print(f"{'corrida':36s} {'h_eff':>7s} {'v':>5s} {'n_lib':>6s} "
          f"{'|dV|max':>9s} {'|dZ|max':>9s} {'drift_max/E0':>13s} "
          f"{'neta/E0':>10s}  veredicto")
    for d in dirs:
        esp = usa_esponja(d)
        nombre, r, motivo = analizar(d)
        if r is None:
            print(f"{nombre:36s} -- omitida: {motivo}")
            continue
        a1 = r["err_v"] < 1e-6 and r["err_z"] < 1e-6
        if esp:
            ver = f"A1 {'ok' if a1 else 'FALLA'}; A2 n/a (esponja disipa)"
        else:
            m = r["deriva_max"]
            a2 = "ok" if m < 1e-3 else ("marginal" if m < 1e-2 else "FALLA")
            ver = f"A1 {'ok' if a1 else 'FALLA'}; A2 {a2}"
        print(f"{nombre:36s} {r['h_eff']:7.2f} {r['v_imp']:5.2f} "
              f"{r['n_libre']:6d} {r['err_v']:9.2e} {r['err_z']:9.2e} "
              f"{r['deriva_max']:13.2e} {r['deriva_neta']:10.2e}  {ver}")


if __name__ == "__main__":
    main()
