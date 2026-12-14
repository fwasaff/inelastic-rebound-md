# Declaración previa — verificación numérica (V&V) de las corridas de impacto

**Escrita:** 2026-11-15 16:45 -03, ANTES de calcular nada con el código nuevo.
**Origen:** pregunta de Felipe: ¿se puede hacer verificación y validación como en el
magíster (CFD)? Las corridas de P1/P2 nunca tuvieron una tabla de verificación propia;
la auditoría (2026-10-15) solo marca «dt = 0.005, NVE: OK» sin convergencia.
**Relación con la pregunta activa:** verifica la herramienta (¿τ_th, b, α son artefactos
del integrador o del dominio?). No responde la pregunta física; es insumo del revisor.

## Transparencia sobre lo ya visto
No se ha graficado ni calculado la deriva de energía total ni el residuo de caída libre
de ninguna de las 13 corridas de `data/outputs/activo/*/bounce.dat`. Se sabe que el
cierre Σα = 1 se cumple a ~5e-4 E0 en la mediana (CLAUDE.md), que es un cierre al
final del rebote, no la deriva a lo largo de toda la trayectoria.

## Parte A — SIN MD nueva (se ejecuta ahora)
Datos: `bounce.dat` existentes (columnas time Zcm Vcmz KB TB VB Uc UF KB3d KS PE_surf).

**A1. Caída libre (verificación contra solución exacta).**
Mientras la bola no interactúa con la superficie (Uc = 0 exactamente), la dinámica del
CM es la de una partícula bajo g constante; velocity-Verlet la integra sin error de
truncamiento. Se compara Vcmz(t) = −g t y Zcm(t) = h0 − ½ g t² (g = 0.026, h0 = Zcm(0)).
- Pasa si max|Vcmz + g t| < 1e-6 σ/τ y max|ΔZ| < 1e-6 σ en el tramo con Uc = 0.
- Si falla por más: se reporta el residuo y se investiga (no se interpreta aún).

**A2. Deriva de energía total a lo largo de toda la corrida.**
E_tot(t) = KB3d + TB + VB + 0.5·Uc + PE_surf + KS + UF (pe/atom reparte el par bola-
superficie mitad y mitad, de ahí el 0.5·Uc; ya usado en el cierre de CLAUDE.md).
Se reporta, por corrida, max_t |E_tot(t) − E_tot(0)| / E0, con E0 = M g (Zcm(0) − z₀),
z₀ = mínimo de Zcm de la propia corrida (convención del proyecto), y la deriva neta
E_tot(final) − E_tot(0). **Con la superficie de ~1.2e5 átomos la PE_surf es ~−7.6e6 ε,**
así que la resolución es el redondeo de doble precisión en una suma de ~1e7:
se espera un piso de ~1e-8–1e-9 en relación a E_tot pero algo mayor en relación a E0;
se reporta el piso en unidades de E0 sin juzgarlo antes.
- Pasa (verificado) si el máximo es < 1e-3 E0 en todas las corridas con `sponge = 0`.
- Entre 1e-3 y 1e-2 E0: «marginal», se reporta y no se descarta nada.
- ≥ 1e-2 E0: «falla»; se lista qué corridas y no se usa esa corrida para α hasta entenderla.
- Las corridas con esponja (`ondas_N79_grande`, si usó `sponge=1`) disipan por diseño:
  se reportan aparte y no cuentan para el criterio.

## Parte B — REQUIERE MD NUEVA (NO se ejecuta; pendiente de autorización en D-004)
Se deja escrita para que, si se autoriza, el criterio ya esté fijado.

**B1. Convergencia en dt.** N = 79, c_ps = 0, bc_xy = p, superficie de las corridas de
partición (Nx=Ny=8, Nz=6; 6 alturas del sweep: v ≈ 0.95 y v ≈ 2.0 mínimo), dt ∈
{0.01, 0.005, 0.0025}, mismas condiciones iniciales (T_ball = 0). Observables: e₁,
α_CM, α_TB, α_surf. Orden observado p = log₂(|Q(dt₁) − Q(dt₂)| / |Q(dt₂) − Q(dt₃)|).
- «Convergido» si |Q(0.005) − Q(0.0025)| < 0.01 en cada α (1 % de E0).
- Con una bola caótica a v ≈ 2 (fundida) la trayectoria diverge entre dt y el orden 2
  no es esperable punto a punto: se compara la distribución con réplicas, no el valor
  único. Si es el caso se anota «convergencia solo estadística».

**B2. Independencia de tamaño.** α vs (Nx, Ny, Nz) ∈ {(8,8,6), (12,12,8), (16,16,10)}.
Convergido si α_surf cambia < 0.01 entre las dos mayores.

**B3. Caso analítico N = 1.** Un átomo contra la superficie vs integración 1D de la
fuerza sobre una superficie rígida (potencial de la tabla). Pasa si e₁ coincide a < 1e-3.

## Lo que esto no cubre
- Validación (contra experimento o literatura): aquí solo se verifica.
- Que α_TB «≈ 0.22» sea una constante física: depende de réplicas (ya hay pipeline).
- La física de τ_th(v).
