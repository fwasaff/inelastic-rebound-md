# Declaración previa F1 — paquete de onda superficial de amplitud controlada (línea B, MD nueva)

**Fecha:** 2026-12-16. Escrita antes de correr ninguna dinámica del paquete. Solo existen: las
amplitudes de los dumps viejos (F0.1, `resultados/superficie/amplitud_onda_lineaB.log`) y la
relajación de las losas periódicas (sin dinámica).
**Autorización (D-004):** Felipe, 2026-12-16 por la tarde: «quiero que dejes esto corriendo toda la
noche», sobre el plan `2026-12-16_plan_lineaB_MD_nueva.md`. Se corre la ruta corta del plan,
F0 + F1. F2 y F3 no se corren.

## Pregunta

¿Una onda de Rayleigh, sin fuente y sin bordes, pasa su energía a modos no coherentes, es decir,
se convierte en «calor»? ¿Cuánto tarda en hacerlo según su amplitud ε? En particular, ¿cuánto
tarda con las amplitudes que produce un impacto real?

- **H1 (Gonzalo):** sí, y τ se acorta al subir ε, por anarmonicidad.
- **H0:** en la ventana, la conversión no depende de ε (o no la hay).

## Sistema

- **Losa:** la misma de las corridas profundas (FCC con a₀ = 1.5496, LJ con rc = 2.5 y shift,
  Nz = 40, 5 capas fijas con z ≤ 2 celdas, superficie (001) libre). Difiere en que es periódica
  en x e y con N × N celdas, N = 24 (92 160 átomos), y no tiene bola ni gravedad. Relajada con
  `lammps/in.paquete_relax`.
- **Estado inicial** (`scripts/generar_paquete.py`): un modo de la base de K2 en k₀ = (2π·2/L)·d̂,
  con d̂ = [100] (|k₀| = 0.338) o d̂ = [110] (|k₀| = 0.478). Se elige el modo de máximo
  |e_z|² en la capa superior (el de Rayleigh). Onda viajera: u = Re(a e e^{ik·R}),
  v = Re(−iωa e e^{ik·R}).
- **Amplitud:** se fija como deformación superficial ε = k·a·|e₀z|, igual a v_z,sup/c y a la
  A/c_R de F0.1.
- **Ruido semilla:** velocidades gaussianas con energía ≈ 1e-4 × E_modo (`T_seed`), igual en
  todas las corridas.
- **Dinámica:** NVE con dt = 0.005 durante 500 τ. Dump cada 2 τ de x y v de los átomos móviles
  (`lammps/in.paquete_onda`).

## Corridas

| Nombre | d̂ | ε | N | t | Papel |
|---|---|---|---|---|---|
| V3_100, V3_110 | [100], [110] | 0.0004 | 24 | 100 τ | Puerta V3, con T_seed = 0 |
| P100_e0.004 … e0.060 | [100] | 0.004, 0.012, 0.027, 0.060 | 24 | 500 τ | Barrido de ε |
| P110_e0.004 … e0.060 | [110] | 0.004, 0.012, 0.027, 0.060 | 24 | 500 τ | Barrido de ε |
| P100_e0.0004, P110_e0.0004 | ambas | 0.0004 | 24 | 500 τ | Suelo armónico |
| P110_e0.060_N36 | [110] | 0.060 | 36 | 500 τ | Control de tamaño de caja |

Las amplitudes de impacto real según F0.1 son ε_imp ∈ [0.003, 0.027]:
- 0.004 ≈ h17;
- 0.012 ≈ h140 en [100], o h79 en [110];
- 0.027 ≈ h140 en [110];
- 0.060 = 2.2 veces el máximo, para que la conversión sea medible en la ventana.

## Estimador (`scripts/analizar_paquete.py`)

- **Proyección:** sobre la base de K2 (75 capas móviles × 3 g.d.l. por k∥), en la rejilla
  periódica exacta M = 2N. Así no hay costura, a diferencia de K2. Campo: u = x − x_relajada,
  más v. Para cada clase k y modo λ, E_λ = ½|Q̇|² + ½ω²|Q|².
- **Cantidades:**
  - E0 = energía en (k₀, λ₀);
  - E_arm = energía en todas las ramas de los k ∈ {m·k₀}, que es la familia coherente: incluye
    los armónicos;
  - E_tot = Σ E_λ.
- **Observable primario:** **f_inc(t) = 1 − E_arm/E_tot**, la energía fuera de la familia
  coherente de k₀. Es el «calor» de este experimento.

## Puerta V3 (antes de producción)

Con V3_100 y V3_110 en los 100 τ, se exigen dos cosas:
- **f0 = E0/E_tot ≥ 0.98** en todos los cuadros;
- **|E_tot/E_true − 1| < 0.02**, donde E_true = etotal(t) − etotal de la losa relajada (la energía
  conservada: los átomos fijos no tienen KE y su energía mutua es constante).

Si alguna no pasa, **no se lanza producción**. Se diagnostica y, si el estimador cambia, se
registra antes de correr.

## Reglas

Definiciones previas:
- **f_floor** es el f_inc de la corrida de suelo de la misma dirección.
- **f(500)** es la media de f_inc en los cuadros con 480 ≤ t ≤ 500 τ.

**R1 (por corrida).**
- τ₁₀ = primer t con f_inc ≥ 0.10. Si no se alcanza, queda censurado en > 500 τ.
- g = pendiente de mínimos cuadrados de f_inc(t) en [0, min(τ₁₀, 500)], con error estándar por
  bootstrap de bloques de 20 τ (2000 remuestreos, semilla 20).
- Se informa también Γ₀ = −pendiente de ln(E0/E_tot) en la misma ventana. Γ₀ incluye la
  transferencia coherente a los armónicos.

**R2 (H1 frente a H0, por dirección).**
- **«CRECE CON ε»** si se cumplen las tres:
  - f(500) crece estrictamente con ε en las 4 amplitudes;
  - f(500; 0.060)/f(500; 0.004) ≥ 10;
  - f(500; 0.060) ≥ 3 × f_floor(500).
- **«NO DEPENDE DE ε»** si las 4 f(500) quedan dentro de un factor 2 de f_floor(500).
- **«NO DETERMINADO»** en cualquier otro caso.
- **Veredicto global:**
  - **APOYA H1** si las dos direcciones dan CRECE;
  - **COMPATIBLE CON H0** si las dos dan NO DEPENDE;
  - **NO CONCLUYENTE** en otro caso.

**R3 (escala de la conversión para el rebote, por dirección).**
- Se ajusta log g = p·log ε + c con las amplitudes que cumplen g > 3 se y
  f(500) > 3 f_floor(500). Hacen falta al menos 2 puntos.
- Se extrapola a ε_imp,máx (0.012 en [100], 0.027 en [110]): τ_imp = 0.10/g(ε_imp).
- Si hay menos de 2 puntos válidos, la cota es g(ε_imp) ≤ g(0.060)·(ε_imp/0.060)², que supone
  decaimiento de tres fonones, y τ_imp se informa como cota inferior.
- **Veredicto:**
  - τ_imp > 1000 τ: **«IRRELEVANTE EN EL REBOTE»**. La línea B se cierra en el sentido del plan.
  - τ_imp < 100 τ: **«VISIBLE EN F2»**.
  - Otro valor: **«INTERMEDIA»**.

**R4 (descriptivo).** Espectro en ω (bandas de 0.5) en t = 0, 100, 250 y 500 τ. Fracción en
armónicos coherentes (E_arm − E0)/E_tot.

## Controles

- **C1, tamaño:** P110_e0.060 con N = 36 frente a N = 24. Si |f(500)_36/f(500)_24 − 1| ≤ 0.25,
  **«CONVERGE»**. Si no, R3 se marca «dependiente del tamaño de caja»: con la caja chica faltan
  canales de decaimiento, así que τ sería una cota superior.
- **C2, conservación:** |E_true(500) − E_true(0)|/E_true(0) < 0.01 en cada corrida.
- **C3, cierre armónico:** E_tot/E_true(t), descriptivo. Se espera que se aparte de 1 a ε alto,
  y ese apartamiento es la parte anarmónica.

## Qué no se hace

- Ninguna corrida fuera de la tabla.
- No se cambian las reglas después de ver f_inc.
- Si una corrida falla por razones técnicas, se repite igual y se registra.
