"""
fig_superficie_borrador.py — Figuras del borrador de la línea B (superficie), con el estilo
común del paper (estilo_figuras.aplicar_estilo): serif, sin títulos sobre los paneles,
etiquetas (a), (b), ... y ancho = \\textwidth del borrador (ANCHO_SUP).

Fuentes (todas ya calculadas; no recalcula bootstraps):
  data/outputs/activo/ondas_N79_profunda_h*_zfull/bounce.dat   fuerza de contacto y v
  data/outputs/activo/ajuste_tau_th_7v_int.log                  τ_th (cruce e integral)
  data/outputs/activo/p1_escala_fuente/malla_b_prima.npz        malla de b′ (60 celdas)

Salida: docs/manuscritos/superficie/figuras/fig_{fuente,tau_vs_eps,malla_bprima}.png
Uso:    python3 scripts/fig_superficie_borrador.py
"""
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from estilo_figuras import aplicar_estilo, panel_label, ANCHO_SUP, COLOR_EST
import auxiliar_p1_malla_b_prima as mg

ALT = ["10", "17", "28.15", "56.93", "79.03", "109", "140"]
ACT = "data/outputs/activo"
OUT = "docs/manuscritos/superficie/figuras"
M, G = 79.0, 0.026


def fuerza(h):
    d = np.loadtxt(f"{ACT}/ondas_N79_profunda_h{h}_zfull/bounce.dat", comments="#")
    t, vz = d[:, 0], d[:, 2]
    return t, M * np.gradient(vz, t) + M * G


def tau_logs():
    txt = open(f"{ACT}/ajuste_tau_th_7v_int.log", encoding="utf8").read()
    out = {}
    for clave, cab in (("cruce", "### PRIMER CRUCE"), ("integral", "### INTEGRAL, piso = mediana")):
        bl = txt.split(cab)[1].split("###")[0]
        f = re.findall(r"^\s*([\d.]+)\s+([\d.]+)\s+\d+\s+\d+\s+[-\d.]+\s+([\d.]+)\s+±\s+([\d.]+)", bl, re.M)
        out[clave] = {x[0]: (float(x[1]), float(x[2]), float(x[3])) for x in f[:7]}
    return out


def fig_fuente(col):
    fig, ax = plt.subplots(1, 2, figsize=(ANCHO_SUP, 2.55))
    for h in ALT:
        t, F = fuerza(h)
        k = int(np.argmax(F))
        v = np.max(np.abs(np.loadtxt(f"{ACT}/ondas_N79_profunda_h{h}_zfull/bounce.dat", comments="#")[:, 2]
                          [:np.argmin(np.loadtxt(f"{ACT}/ondas_N79_profunda_h{h}_zfull/bounce.dat",
                                                 comments="#")[:, 1]) + 1]))
        tc = mg.duraciones_c(h)[0]["tau_eff"]
        ax[0].plot(t - t[k], F, color=col[h], label=f"{v:.2f}")
        ax[1].plot((t - t[k]) / tc, F / F[k], color=col[h])
    ax[0].set_xlim(-4, 6); ax[1].set_xlim(-2, 3)
    ax[0].set_xlabel(r"$t - t_{\rm pico}$  [$\tau$]")
    ax[0].set_ylabel(r"$F_{\rm rec}$  [$\epsilon/\sigma$]")
    ax[1].set_xlabel(r"$(t - t_{\rm pico})/\tau_c$")
    ax[1].set_ylabel(r"$F_{\rm rec}/F_{\max}$")
    ax[0].legend(title=r"$v$ [$\sigma/\tau$]", ncol=2, loc="upper right", title_fontsize=7.5)
    panel_label(ax[0], "(a)"); panel_label(ax[1], "(b)")
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_fuente.png", dpi=300)
    plt.close(fig)


def _marcas(ax, eps):
    """Marcas legibles en el eje logarítmico de ε (0.5, 1, 2, 5)."""
    ax.set_xticks([0.5, 1, 2, 5]); ax.set_xticklabels(["0.5", "1", "2", "5"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())


def fig_tau(tau):
    v = np.array([tau["cruce"][h][0] for h in ALT]); eps = v ** 2
    le = np.log(eps)
    tc = np.array([mg.duraciones_c(h)[0]["tau_eff"] for h in ALT])
    fig, ax = plt.subplots(1, 2, figsize=(ANCHO_SUP, 2.8))
    x = np.linspace(eps.min() * 0.9, eps.max() * 1.1, 50)
    # (a) τ_th y τ_c frente a ε
    for est, mk in (("cruce", "o"), ("integral", "s")):
        y = np.array([tau[est][h][1] for h in ALT]); e = np.array([tau[est][h][2] for h in ALT])
        r = mg.wls(le, np.log(y), e / y)
        m, c = np.polyfit(le, np.log(y), 1, w=y / e)
        nom = "primer cruce" if est == "cruce" else "integral"
        ax[0].errorbar(eps, y, e, fmt=mk, color=COLOR_EST[est], capsize=2, mfc="white",
                       label=rf"$\tau_{{\rm th}}$ ({nom}), $b={r['bp']:.2f}\pm{r['sB']:.2f}$")
        ax[0].plot(x, np.exp(c) * x ** m, "-", color=COLOR_EST[est], lw=0.8, alpha=0.7)
    rc = mg.wls(le, np.log(tc), np.full(7, 1e-3))
    mc, cc = np.polyfit(le, np.log(tc), 1)
    ax[0].plot(eps, tc, "^", color=COLOR_EST["contacto"], label=rf"$\tau_c$ (contacto), $b_c={rc['bp']:.2f}$")
    ax[0].plot(x, np.exp(cc) * x ** mc, "-", color=COLOR_EST["contacto"], lw=0.8, alpha=0.7)
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel(r"$\varepsilon \propto v^2$  [$\sigma^2/\tau^2$]"); ax[0].set_ylabel(r"tiempo  [$\tau$]")
    ax[0].set_ylim(0.9, 10.5)
    ax[0].legend(loc="upper right", fontsize=6.6)
    _marcas(ax[0], eps)
    # (b) cociente
    for est, mk in (("cruce", "o"), ("integral", "s")):
        y = np.array([tau[est][h][1] for h in ALT]); e = np.array([tau[est][h][2] for h in ALT])
        r = mg.wls(le, np.log(y / tc), e / y)
        m, c = np.polyfit(le, np.log(y / tc), 1, w=y / e)
        nom = "primer cruce" if est == "cruce" else "integral"
        ax[1].errorbar(eps, y / tc, e / tc, fmt=mk, color=COLOR_EST[est], capsize=2, mfc="white",
                       label=rf"{nom}, $b'={r['bp']:+.2f}\pm{r['sB']:.2f}$")
        ax[1].plot(x, np.exp(c) * x ** m, "-", color=COLOR_EST[est], lw=0.8, alpha=0.7)
    ax[1].set_xscale("log"); ax[1].set_yscale("log")
    ax[1].set_xlabel(r"$\varepsilon \propto v^2$  [$\sigma^2/\tau^2$]")
    ax[1].set_ylabel(r"$\tau_{\rm th}/\tau_c$")
    ax[1].set_ylim(0.28, 2.6)
    ax[1].legend(loc="lower left", fontsize=6.6)
    _marcas(ax[1], eps)
    ax[1].set_yticks([0.3, 0.5, 1, 2]); ax[1].set_yticklabels(["0.3", "0.5", "1", "2"])
    ax[1].yaxis.set_minor_formatter(plt.NullFormatter())
    panel_label(ax[0], "(a)"); panel_label(ax[1], "(b)")
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_tau_vs_eps.png", dpi=300)
    plt.close(fig)


def fig_malla():
    d = np.load(f"{ACT}/p1_escala_fuente/malla_b_prima.npz", allow_pickle=True)
    sel = (d["sub"] == "7") & d["voto"].astype(bool)
    est, u, anc, tc, bp, sB, z = (d[k][sel] for k in ("est", "u", "ancho", "tc", "bp", "sB", "z"))
    grupos = [(e, uu, a) for e in ("cruce", "integral") for uu in (0.10, 0.15, 0.20) for a in (10, 15)]
    nombres = ["tau_eff", "J/Fmax", "|W|", "rms_F", "tau_spec"]
    marcas = dict(zip(nombres, ["o", "s", "^", "D", "v"]))
    etiq = {"tau_eff": r"$\tau_{\rm eff}$", "J/Fmax": r"$J/F_{\max}$", "|W|": r"$|W|$",
            "rms_F": r"rms$_F$", "tau_spec": r"$\tau_{\rm spec}$"}
    fig, ax = plt.subplots(figsize=(ANCHO_SUP, 3.0))
    for gi, (e, uu, a) in enumerate(grupos):
        for ti, n in enumerate(nombres):
            m = (est == e) & (np.isclose(u, uu)) & (anc == a) & (tc == n)
            if m.sum() != 1:
                continue
            xx = gi + (ti - 2) * 0.13
            ax.errorbar(xx, bp[m][0], sB[m][0], fmt=marcas[n], color=COLOR_EST[e], ms=3.6, lw=0.8,
                        capsize=1.5, mfc="white" if abs(z[m][0]) < 3 else COLOR_EST[e],
                        label=etiq[n] if gi == 0 and e == "cruce" else None)
    ax.axhline(0, color="0.2", lw=0.7)
    ax.axhline(0.275, color="0.5", lw=0.8, ls="--"); ax.text(11.45, 0.285, r"$b=0.275$", ha="right", fontsize=7, color="0.35")
    ax.axvline(5.5, color="0.7", lw=0.6, ls=":")
    ax.set_xticks(range(12))
    ax.set_xticklabels([f"{uu:.2f}\n{a}" for (_, uu, a) in grupos], fontsize=7)
    ax.set_xlabel(r"umbral $u$ del frente / ancho del anillo [$\sigma$]")
    ax.set_ylabel(r"$b'$")
    ax.text(2.5, -0.17, "primer cruce", ha="center", fontsize=8, color=COLOR_EST["cruce"])
    ax.text(8.5, -0.17, "integral", ha="center", fontsize=8, color=COLOR_EST["integral"])
    ax.set_ylim(-0.2, 0.32); ax.set_xlim(-0.6, 11.6)
    ax.legend(ncol=5, loc="upper left", fontsize=6.8, columnspacing=0.8, handletextpad=0.2)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_malla_bprima.png", dpi=300)
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    aplicar_estilo()
    col = {h: plt.cm.viridis(i / 6) for i, h in enumerate(ALT)}
    fig_fuente(col)
    fig_tau(tau_logs())
    fig_malla()
    print("figuras en", OUT)


if __name__ == "__main__":
    main()
