#!/usr/bin/env python3
"""F0.1 del plan de MD nueva de la línea B (docs/protocolo/2026-12-16_plan_lineaB_MD_nueva.md).

Amplitud real de la onda superficial en las 7 corridas profundas: v_z de la capa superior
(kw_capas.npz), promediada en sectores de ±15° alrededor de [100] y [110] y en anillos de 1 σ;
A_imp = máximo sobre cuadros y anillos con 15 ≤ r ≤ 30 σ de |⟨v_z⟩_sector|. Deformación
equivalente ε ≈ A/c_R (onda plana). Salida: resultados/superficie/amplitud_onda_lineaB.log
"""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "data/outputs/activo"
RUNS = ["h10", "h17", "h28.15", "h56.93", "h79.03", "h109", "h140"]
CR = {"100": 5.258, "110": 5.876}
out = []
out.append("F0.1 amplitud de la onda superficial (capa 0, sectores ±15°, anillos de 1σ, 15≤r≤30σ)")
out.append(f"{'corrida':>8} {'A[100]':>8} {'r,t':>12} {'A[110]':>8} {'r,t':>12}  eps[100]  eps[110]  p99|vz|")
for run in RUNS:
    z = np.load(BASE / f"ondas_N79_profunda_{run}_zfull" / "kw_capas.npz")
    s = z["capa"] == 0
    xy = z["xy"][s]
    c = xy.mean(0)
    d = xy - c
    r = np.hypot(d[:, 0], d[:, 1])
    th = np.degrees(np.arctan2(d[:, 1], d[:, 0])) % 90.0        # simetría de 4 ejes
    vz = z["v"][:, s, 2]
    ring = (r >= 15) & (r <= 30)
    rb = np.floor(r).astype(int)
    fila = [f"{run:>8}"]
    eps = []
    for nombre, cen in (("100", 0.0), ("110", 45.0)):
        dth = np.minimum(np.abs(th - cen), 90 - np.abs(th - cen)) if cen == 0 else np.abs(th - cen)
        sec = ring & (dth <= 15)
        best = (0, 0, 0)
        for rr in range(15, 31):
            m = sec & (rb == rr)
            if m.sum() < 10:
                continue
            prof = np.abs(vz[:, m].mean(1))
            i = int(prof.argmax())
            if prof[i] > best[0]:
                best = (float(prof[i]), rr, i)
        fila.append(f"{best[0]:8.4f} {f'{best[1]},{best[2]}':>12}")
        eps.append(best[0] / CR[nombre])
    p99 = float(np.percentile(np.abs(vz[:, ring]), 99))
    out.append(" ".join(fila) + f"  {eps[0]:.5f}   {eps[1]:.5f}   {p99:.4f}")
txt = "\n".join(out)
print(txt)
(ROOT / "resultados/superficie/amplitud_onda_lineaB.log").write_text(txt + "\n")
