"""
auxiliar_p2_1_md.py — SCRIPT AUXILIAR de P2.1 (2026-10-15). No forma parte de la cadena
del proyecto. Aplica a las 7 corridas el subrogado de mezcla declarado en
docs/protocolo/2026-10-15_p2_1_declaracion_previa.md (§3), con las MISMAS funciones
subrogado()/clasificar() que se validaron en los sintéticos
(scripts/auxiliar_p2_1_sinteticos.py), más los diagnósticos descriptivos R(t), w_eff y
el reparto de la KE por componente.

Edad, frames y exclusión de saturados: los de producción (fig_coherencia_Cd.npz, recta
sin saturados, como ajustar_tau_th_7v_int.cargar_int). Campos: capa superior de
auxiliar_p2_1_extraer_capa.py, en base local respecto del centro de producción.

Uso:  python3 scripts/auxiliar_p2_1_md.py [--fig docs/auditoria/fig_p2_1_md.png]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ajustar_tau_th_robusto import R_SAT_TOL
from auxiliar_p2_1_sinteticos import Geo, subrogado, clasificar, residuo_cono, ocupacion, xi_de

ALT = ["10", "17", "28.15", "56.93", "79.03", "109", "140"]
BASE = "data/outputs/activo/ondas_N79_profunda_h{h}_zfull"
DIR = "data/outputs/activo/p2_1_dilucion"


def base_local(F, cx, cy):
    dx, dy = F[:, 0] - cx, F[:, 1] - cy
    r = np.hypot(dx, dy); rs = np.maximum(r, 1e-9)
    ur, us = dx / rs, dy / rs
    vx, vy, vz = F[:, 2], F[:, 3], F[:, 4]
    V = np.stack([vx * ur + vy * us, -vx * us + vy * ur, vz], axis=1).astype(np.float64)
    return F[:, :2].astype(np.float64), r, V


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig", default="docs/auditoria/fig_p2_1_md.png")
    a = ap.parse_args()
    res = {}
    for h in ALT:
        c = np.load(f"{DIR}/capa_h{h}.npz", allow_pickle=True)
        p = np.load(f"{BASE.format(h=h)}/fig_coherencia_Cd.npz")
        tc, X, cx, cy = c["t"], c["X"], float(c["cx"]), float(c["cy"])
        if bool(c["mismos_ids"]):
            IDS = [c["ids"]] * len(tc)
        else:                                       # p. ej. h140: la capa cambia en el cráter
            IDS = list(c["ids"])
        idx = np.array([int(np.argmin(np.abs(tc - t))) for t in p["t"]])
        assert np.allclose(tc[idx], p["t"])
        t, r_f = p["t"], p["r_f"]
        sat = np.isfinite(r_f) & (r_f >= np.nanmax(r_f) - R_SAT_TOL)
        pend, inter = np.polyfit(t[~sat], r_f[~sat], 1)
        LV = [base_local(X[i], cx, cy) for i in idx]            # (P, r, V) por frame de producción
        for q, rq in enumerate(p["r_fijo"]):
            edad = t - (rq - inter) / pend
            usar = np.where(~sat & (edad >= -1.0))[0]
            anil = {i: np.where((LV[i][1] >= rq - 10) & (LV[i][1] <= rq))[0] for i in usar}
            geos = {}
            def geo_de(i):
                if i not in geos:
                    geos[i] = Geo(LV[i][0][anil[i]])
                return geos[i]
            def V_de(k, i):
                """Campo del frame k en los átomos (por id) del anillo del frame i."""
                if k == i or IDS[idx[k]] is IDS[idx[i]]:
                    return LV[k][2][anil[i]]
                ids_i = IDS[idx[i]][anil[i]]
                ids_k = IDS[idx[k]]
                fil = np.searchsorted(ids_k, ids_i)
                assert np.all(fil < ids_k.size) and np.array_equal(ids_k[fil], ids_i), \
                    f"h{h}: faltan átomos del anillo en el frame {k}"
                return LV[k][2][fil]
            P_de = lambda k, i: float(np.mean(np.sum(V_de(k, i) ** 2, axis=1)))
            # validación: ξ₁ de este campo = XI_X de producción
            x_prod = p["XI_X"][q][usar]
            x_aqui = np.array([xi_de(geo_de(i).stats(V_de(i, i))[0]) for i in usar])
            dval = np.nanmax(np.abs(np.nan_to_num(x_aqui - x_prod)))
            Pt = np.array([P_de(i, i) for i in usar])
            dentro6 = edad[usar] <= 6.0
            if not np.any(dentro6):
                continue
            k_pk = usar[dentro6][int(np.argmax(Pt[dentro6]))]
            L = [i for i in usar if edad[i] >= 4.0]
            fila = dict(edad=edad, usar=usar, x1=x_aqui, P=Pt, k_pk=k_pk, L=L, dval=dval)
            if L:
                trans = [i for i in usar if k_pk < i < L[0]]
                tab = subrogado(geo_de, V_de, P_de, k_pk, L, trans)
                fila.update(trans=trans, tab=tab, clase=clasificar(tab))
                St = {i: geo_de(i).stats(V_de(i, i)) for i in usar}
                KL = np.nanmean([St[l][1] for l in L], axis=0)
                R = np.array([residuo_cono(St[i][1], St[k_pk][1], KL) for i in usar])
                RL = np.array([residuo_cono(St[l][1], St[k_pk][1], KL) for l in L])
                fila.update(R=R, R_ruido=float(np.median(RL)) if RL.size else np.nan)
            fila["weff"] = np.array([ocupacion(LV[i][1][anil[i]], V_de(i, i)) for i in usar])
            comp = np.array([np.mean(V_de(i, i) ** 2, axis=0) for i in usar])
            fila["fcomp"] = comp / comp.sum(axis=1, keepdims=True)
            res[(h, rq)] = fila

    print("=" * 96)
    print("P2.1 — subrogado de mezcla (nulo B) en la MD; anillos de 10σ; edad de producción")
    print("=" * 96)
    for (h, rq), f in res.items():
        print(f"\nh{h} anillo [{rq-10:.0f},{rq:.0f}]  validación max|Δξ₁| vs producción = {f['dval']:.1e}"
              f"   k_pk en edad {f['edad'][f['k_pk']]:.2f}   |L| = {len(f['L'])}")
        if "tab" not in f:
            print("   sin frames tardíos (edad ≥ 4) en la ventana: el subrogado no aplica")
            continue
        c = f["clase"]
        print(f"   clasificación: {c[0]}  (n={c[1]}, dentro={c[2]}, por debajo={c[3]}, por encima={c[4]})"
              f"   R_ruido = {f['R_ruido']:.4f}")
        print(f"   {'edad':>6} {'ξ₁ med':>7} {'sur mín':>7} {'mediana':>7} {'máx':>7} {'R/R_ruido':>9} {'w_eff':>6} "
              f"{'f_ρ':>5} {'f_φ':>5} {'f_z':>5}")
        pos = {i: j for j, i in enumerate(f["usar"])}
        for j, i in enumerate(f["trans"]):
            x, lo, md, hi = f["tab"][j]
            jj = pos[i]
            print(f"   {f['edad'][i]:6.2f} {x:7.2f} {lo:7.2f} {md:7.2f} {hi:7.2f} "
                  f"{f['R'][jj]/max(f['R_ruido'],1e-12):9.1f} {f['weff'][jj]:6.1f} "
                  f"{f['fcomp'][jj,0]:5.2f} {f['fcomp'][jj,1]:5.2f} {f['fcomp'][jj,2]:5.2f}")
    cl25 = [res[(h, 25.0)]["clase"][0] for h in ALT if "clase" in res[(h, 25.0)]]
    cuenta = {k: cl25.count(k) for k in set(cl25)}
    print("\nREGLA GLOBAL (anillo [15,25], §3):", cuenta)
    if cuenta.get("dentro", 0) >= 5:
        veredicto = "B basta para ξ₁ (no requiere pérdida de coherencia); no demuestra el mecanismo"
    elif cuenta.get("más rápido", 0) >= 5:
        veredicto = "B insuficiente: pérdida adicional de correlación (C, D u otro)"
    elif cuenta.get("más lento", 0) >= 5:
        veredicto = "B sobrepredice la caída: forma coherente que se ensancha o residuo no estacionario"
    else:
        veredicto = "no identificable con ξ₁"
    print("VEREDICTO:", veredicto)
    np.savez(f"{DIR}/md_resultados.npz", **{f"h{h}_r{rq:.0f}_{k}": np.asarray(v, dtype=object)
                                            for (h, rq), f in res.items() for k, v in f.items()},
             allow_pickle=True)
    if a.fig:
        figura(a.fig, res)


def figura(path, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 4, figsize=(17, 7.5), sharey=False)
    for ax, h in zip(axs.flat, ALT):
        f = res[(h, 25.0)]
        e = f["edad"][f["usar"]]
        ax.plot(e, f["x1"], "k.-", label="ξ₁ medido")
        if "tab" in f:
            et = f["edad"][f["trans"]]
            ax.fill_between(et, f["tab"][:, 1], f["tab"][:, 3], color="C1", alpha=0.35,
                            label="subrogado B (mín–máx)")
            ax.plot(et, f["tab"][:, 2], "C1-")
            ax.set_title(f"h{h}: {f['clase'][0]}")
        ax.axvline(f["edad"][f["k_pk"]], color="C2", ls=":", lw=1)
        ax.axhline(1.125, color="0.6", ls="--", lw=0.8)
        ax.set_xlim(-1, 6.5); ax.set_xlabel("edad [τ]"); ax.set_ylabel("ξ₁ [σ]")
    axs.flat[0].legend(fontsize=7)
    ax = axs.flat[7]
    for h in ALT:
        f = res[(h, 25.0)]
        if "R" in f:
            ax.semilogy(f["edad"][f["usar"]], f["R"] / max(f["R_ruido"], 1e-12), ".-", label=f"h{h}")
    ax.axhline(3, color="0.5", ls="--", lw=0.8)
    ax.set_ylim(0.05, 50)                 # R = 0 exacto en k_pk (se ajusta a sí mismo)
    ax.set_xlim(-1, 6.5); ax.set_xlabel("edad [τ]"); ax.set_title("R(t)/R_ruido (cono de dos formas)")
    ax.legend(fontsize=6)
    fig.suptitle("P2.1 — ξ₁ medido frente al nulo de dilución B (subrogado), anillo [15,25] (auxiliar, 2026-10-15)")
    fig.tight_layout(); fig.savefig(path, dpi=130, facecolor="white")
    print("figura:", path)


if __name__ == "__main__":
    main()
