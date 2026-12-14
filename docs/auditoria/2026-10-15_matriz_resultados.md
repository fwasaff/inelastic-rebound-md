# Matriz de resultados — auditoría 2026-10-15

Commit auditado: `907396f`. Detalle y evidencia en
[`2026-10-15_auditoria_integral.md`](2026-10-15_auditoria_integral.md) (las
secciones se citan como §n).

| # | Afirmación | Evidencia | Estado | Próximo paso |
|---|---|---|---|---|
| 1 | Las corridas profundas conservan la energía | etotal + M·g·Z_cm constante a ~0.1 ε en las 7 (§6.2) | **CONFIRMADO** | — |
| 2 | τ_th(v) = 2.43 … 1.18 τ y b = 0.275 ± 0.037 (primer cruce) | `ajustar_tau_th_7v.py` re-ejecutado: salida idéntica al log (§8.1) | **CONFIRMADO** como número; scripts sin seguimiento | Confirmar los scripts en git (decisión del usuario) |
| 3 | b > 0 con el estimador integral (~3σ con bloques; 1–2σ con bola sólida) | Logs A.1, A.3, B.4 | PROVISIONAL (σ_b probablemente optimista) | Supeditado a 4 y 5 |
| 4 | b > 0 es una firma de anarmonicidad (H1) | τ_th/τ_contacto no depende de v; τ_c ∝ ε^(−0.26) (§8.2) | **NO SOSTENIDO**: explicación lineal no descartada | **P1**: test declarado de τ_th/τ_c contra ε; colapso en edad/τ_c |
| 5 | ξ es una longitud de coherencia | Restar la media cambia ξ_int ×3–8; depende de dmax; ξ₀ no monótono (§7.1) | PROVISIONAL / no validado | **P2**: campos sintéticos, media restada, ancho de anillo, Bochner |
| 6 | La base cilíndrica local sesga C(d) | Local frente a cartesiana: Δξ₁ ≤ 0.01, Δξ_int ≤ 0.15 (§7.1) | **CONFIRMADO pequeño** (1 anillo, 1 corrida) | Repetir en r = 50σ y h140 |
| 7 | El frente de energía es balístico | r_f ∝ t; c = 5.66–6.18σ/τ, crece con v (§9) | **CONFIRMADO** (definido por umbral) | Sensibilidad al umbral del 15 % |
| 8 | Es una onda de Rayleigh | 4.76σ/τ y ρ_a = 1.71 medidos en una placa de 4.65σ ≪ λ (§6.4) | **No demostrado**; probablemente régimen de placa | **P3**: C11, C12, C44 → c_L, c_T, c_R (requiere autorización) |
| 9 | c_L = 8.28σ/τ | Sin derivación en el repositorio | **NO VERIFICABLE** | Pedir la fuente o calcular |
| 10 | El eco de fondo vuelve a 10.5–14.0 τ (objeción 9 «cerrada por medición») | `medir_eco_fondo.py:87` devuelve el frame posterior a t_bot (§9) | **Artefacto del estimador** | Corregir el estimador; la ventana práctica (~8.75 τ, lateral) probablemente vale |
| 11 | La semivida «~2.0–2.5 τ» no depende de v (09-11) | Texto fijo en `medir_coherencia_frente_estela.py:297` | **Salida engañosa** | Quitarla o calcularla |
| 12 | Termalización de la superficie | Sin observable de equipartición ni de distribución local | **NO DEMOSTRADO** | Tras P1–P2: equipartición por componentes y curtosis con la media restada |
| 13 | La bola se degrada para v ≥ 1.99 | S(t), g(r), T_eff (B.4) | PROVISIONAL (cualitativo) | Integrado en P1 |
| 14 | N_c «decenas frente a centenas» es una contradicción | Tres definiciones distintas (ef ≈ 25, geom ≈ 45–90, part ≈ 300–410) (§8.1) | **No es contradicción**; CLAUDE.md desactualizado | Actualizar CLAUDE.md |
| 15 | El proyecto se instala y ejecuta según `pyproject.toml`/`run.sh` | Backend inexistente; `python/` y `tests/` borrados en `d180dde` (§10) | **Falso** | Corrección de configuración (bajo riesgo) |
| 16 | Hay novedad (hueco en la literatura) | No se hizo búsqueda en esta auditoría | **PENDIENTE** | Revisión con DOIs (Fu et al., Valentini 2007) |
