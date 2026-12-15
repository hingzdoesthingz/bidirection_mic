# CLAUDE.md: Ormia-inspired MEMS directional microphone, hand calculations

ME119/219 final project (UC Berkeley). A poly-Si plate, split into two wings, rocks on
two torsion legs at its centre. Each wing tip is tied to the frame by a slit-defined folded
spring. A perforated SiN backplate with a split POLY2 electrode senses each wing
capacitively (C1 = right wing, C2 = left wing, COM = plate).
Goal: `hand_calcs.py` = analytical model + many figures. It must use exactly the
**Robert, Miles & Hoy (1996) / Miles et al. (1995)** 2-DOF model with three spring-damper pairs.

## Files
| file | role | edit? |
|---|---|---|
| `params.py` | **single source of truth**: geometry (um), film thicknesses (um), materials, sea-level air, bias. `params.get(**overrides)` adds derived geometry; `params.hole_grid(p)` gives acoustic-hole centres | only to ADD parameters |
| `ormia_mic_layout.py` | KLayout layout + cross-sections; imports `params` | no (must keep running) |
| `preview.py` | PNG previews of the GDS | no |
| `hand_calcs.py` | **to build** | yes |
| `figs/` | all figure output (create it) | generated |

## Hard rules
1. `import params; p = params.get()`. **Every** dimension, thickness, material and air property
   comes from `p`. No literal geometry or material numbers in `hand_calcs.py` (physical
   constants eps0, k_B, and the fly validation numbers below are the only exceptions).
   If a new quantity is needed by both scripts, add it to `params.BASE`, then re-run
   `python ormia_mic_layout.py` and confirm it still prints all `OK`.
2. Geometry in params is in **um**. Convert in one place (`UM = 1e-6`).
3. Mechanics = the Miles 2-DOF model below, in exactly that matrix form. Do not add DOFs or FEA.
4. numpy + matplotlib (`Agg`) only (scipy optional). Full run < 60 s; `--quick` skips sweeps.
5. Header comment in `hand_calcs.py`: "AI-assisted (Claude), per course AI policy."
6. Done = `python hand_calcs.py` runs clean, validation prints PASS, figures exist,
   `python ormia_mic_layout.py` still runs.

## Model (Robert, Miles & Hoy 1996, appendix; Miles et al. 1995)
Coordinates: x1 = out-of-plane displacement of the right wing tip tether (layout y = +s; the TOP cell shows the device rotated to landscape, so +y is the right wing),
x2 = left wing tip (layout y = -s), s = `p.S_ARM` (pivot -> tip). Both positive in the same direction.

    M x'' + C x' + K x = f
    M = [[m, 0], [0, m]]
    C = [[c1 + c3, c3], [c3, c2 + c3]]
    K = [[k1 + k3, k3], [k3, k2 + k3]]

Modal coordinates: q_r = (x1 - x2)/2 (rocking), q_t = (x1 + x2)/2 (in-phase / "bending").

    m q_r'' + c1 q_r' + k1 q_r = (f1 - f2)/2            w_r^2 = k1/m,          zeta_r = c1/(2 m w_r)
    m q_t'' + (c1+2c3) q_t' + (k1+2k3) q_t = (f1+f2)/2  w_t^2 = (k1+2k3)/m,    zeta_t = (c1+2c3)/(2 m w_t)

(k1 = k2, c1 = c2 by symmetry.) The paper quotes the loss factor eta = c/(w m) = 2 zeta.

## Mapping the device onto (m, k1, k2, k3, c1, c2, c3)
Idealisation (state it in a docstring): two rigid half-plates hinged at a fixed pivot line.
Derive each term by energy equivalence and put the derivation in a docstring.
Rocking means x1 = -x2 (rigid rotation alpha = (x1 - x2)/(2s)). In-phase means x1 = x2
(V-shape: the two halves rotate opposite ways about the pivot, relative rotation (x1 + x2)/s).

### Mass
`m = RHO_POLY * t * W * s / 3`: one wing's moment of inertia about the pivot divided by s^2.

### Springs (simple beam theory; G = E/(2(1+nu)), t = T_POLY1)
- Fixed-guided out-of-plane bending: `k_fg(w, L) = E * w * t**3 / L**3`.
- Torsion of a rectangle, a = max(w, t), b = min(w, t):
  `J = a*b**3*(1/3 - 0.21*(b/a)*(1 - b**4/(12*a**4)))`, `k_tor = G*J/L`.

| term | physics | formula |
|---|---|---|
| `k_fold` | folded spring at each tip: **beam bending in series**. Path: plate -> tether (SPR_GAP_IN x L_TETHER) -> beam-1 arms (SPR_BEAM x L_ARM1, left and right) -> rigid fold block -> beam-2 arms (SPR_BEAM x L_ARM2) -> stem (STEM_W x L_STEM) -> frame | `k_side = 1/(1/k_fg(SPR_BEAM,L_ARM1) + 1/k_fg(SPR_BEAM,L_ARM2))`; `k_fold = 1/(1/(2*k_side) + 1/k_fg(SPR_GAP_IN,L_TETHER) + 1/k_fg(STEM_W,L_STEM))` |
| `k_phi_tip` | **beam torsion at the wing tips**: the tip rotates by x/s in both modes and twists the spring beams | `2*G*J(SPR_BEAM)/(L_ARM1 + L_ARM2)` (arm1 in series with arm2, two sides in parallel) |
| `k_th_leg` | pivot legs in **torsion** (two legs); acts on rocking only | `2*G*J(LEG_W)/L_LEG` |
| `k_z_leg` | pivot legs, vertical fixed-guided bending (two legs) | `2*k_fg(LEG_W, L_LEG)` |
| `k_plate` | half-plate bending as a cantilever from the pivot line (in-phase only) | `3*E*(W*t**3/12)/s**3` |
| `k_cav` | back-volume air spring, only if `V_BACK_MM3` is not None (in-phase only) | `RHO_AIR*C_AIR**2*(W*s)**2/(4*V)` |

Combine (energy equivalence):

    k1 = k2 = k_fold + k_phi_tip/s**2 + k_th_leg/(2*s**2)
    k_s     = 1/(1/k_plate + 2/k_z_leg)          # plate bending in series with pivot translation
    k3      = k_s/2 + k_cav - k_th_leg/(4*s**2)

Add asserts: `k1` equals the rocking stiffness and `k1 + 2*k3` equals the in-phase stiffness
computed directly from the energy expressions.

### Dampers (ISA sea-level air from params: MU_AIR, RHO_AIR, C_AIR, T_AIR)
- **c1 = c2: squeeze film under each wing through the perforated backplate** (Skvor model,
  as in Bao & Yang 2007). N = holes over one wing (`hole_grid`, y > 0), A = A_WING,
  r0 = BP_HOLE_D/2, h = T_OX2, A_r = N*pi*r0**2/A:

      B      = A_r/2 - A_r**2/8 - ln(A_r)/4 - 3/8
      R_gap  = 12*mu*A**2*B/(N*pi*h**3)            # lateral flow in the gap to each hole
      R_hole = 8*mu*T_SIN*A**2/(N*pi*r0**4)        # Poiseuille flow through the holes
      c_sq   = R_gap + R_hole                      # N s/m, for uniform plate velocity
      c1 = c2 = c_sq/3                             # referred to the tip (rotation about pivot)

- **c3: damping on net volume displacement only (in-phase).** Open back (`V_BACK_MM3 is None`):
  `c3 = 0`; print why. Closed back: flow through the perimeter slits,
  `R_a = 12*mu*T_POLY1/(SLIT**3*L_SLIT_PERIM)` (Pa s/m^3) and `c3 = R_a*(W*s/2)**2`.

### Excitation
Plane wave with amplitude P (`P_TEST`). Incidence angle theta is measured from the plate
normal, in the y-z plane; at +90 deg the wave comes from the right (along layout +y) and hits the right wing first.
Wing centroids are separated by d = s. tau = d*sin(theta)/C_AIR.
Tip-referred force for uniform pressure on a hinged half-plate:

    f1 = (P*A/2)*exp(+1j*w*tau/2),   f2 = (P*A/2)*exp(-1j*w*tau/2)

Solve `X = solve(K - w**2*M + 1j*w*C, f)`, vectorised over frequency. Also implement the
closed modal form (rocking is driven by i*sin(w*tau/2), in-phase by cos(w*tau/2), as in the
Robert 1996 appendix). **Assert both agree** (relative error < 1e-9).

Outputs: ITD_mech = unwrap(angle(X1) - angle(X2))/w (compare with acoustic tau) and
IID = 20*log10(|X1|/|X2|).

### Electrical (MEMS element only, no ASIC)
- Per-wing capacitance: `C0 = eps0*A_e/(h + T_SIN/EPS_R_SIN)`.
  A_e = A_ELEC_GROSS minus the hole clearance areas over that electrode.
- Rigid-half gap change: `dh = x*ybar/s`, where ybar is the electrode centroid y.
  Constant-charge open-circuit voltage: `V = V_BIAS*dh/h_eff`.
- Report per-electrode sensitivity, differential (V1 - V2) and sum, in mV/Pa and dBV/Pa.
- Pull-in check: `V_PI = sqrt(8*k_c*h_eff**3/(27*eps0*A_e))`, with `k_c = k1*(s/ybar)**2`.
  Warn if V_BIAS/V_PI > 0.5.

### Thermal-mechanical noise
Tip force noise `S_f = 4*k_B*T_AIR*c` (use c1 for the rocking/difference output and
c1 + 2*c3 for the sum). Refer it to pressure using the same force/pressure transfer as the
signal. For the directional (difference) output, divide by |sin(w*tau/2)| at theta = 90 deg:
this is the kd penalty. Integrate A-weighting (IEC 61672) over 20 Hz-20 kHz.
Report equivalent noise in dB(A) SPL and SNR at 94 dB SPL for sum and difference outputs.

## Validation (print PASS/FAIL; stop on FAIL)
1. **Fly (Robert, Miles & Hoy 1996 appendix):** m = 2.88e-10 kg, k1 = k2 = 0.576 N/m,
   k3 = 5.18 N/m, c1 = c2 = 1.15e-5 N s/m, c3 = 2.88e-5 N s/m, A = 0.288e-6 m^2, tau = 2.5 us.
   Expect f_r = 7.114 kHz, f_t = 31.035 kHz (within 0.5 %), eta_r = 0.89 and eta_t = 1.23
   (within 0.01). Plot its IID/ITD and |X1|, |X2| from 1 to 40 kHz.
2. Matrix solve equals modal closed form.
3. Energy asserts on k1 and k1 + 2*k3.

## Expected base-design numbers (recompute; never hard-code)
k_fold ~ 0.29 N/m, k_phi_tip/s^2 ~ 0.007, k_th_leg/(2 s^2) ~ 0.032, k1 ~ 0.33 N/m,
k_plate ~ 0.32 N/m, k3 ~ 0.14 N/m, m ~ 1.55e-9 kg, holes/wing = 576, A_r ~ 0.065,
R_gap ~ 1.5e-3 and R_hole ~ 6e-5 N s/m, c1 ~ 5.2e-4 N s/m,
**f_r ~ 2.3 kHz, f_t ~ 3.2 kHz, zeta_r ~ 11**.
If you are > 20 % off, re-check formulas and units before making figures.

## Warnings to print (these are design findings for the talk)
- `k_plate/k1 < 10`: the wings are not rigid, so the Miles rigid-bar idealisation is weak.
  Suggest a thicker plate, ribs or SOI.
- `zeta > 3`: squeeze-film dominated (fly zeta_r ~ 0.45). Suggest a bigger gap, larger holes or finer pitch.
- `k3 < 0`: the in-phase mode sits below rocking.
- f_t/f_r vs the fly ratio of 4.36: coupling strength.
- `V_BIAS/V_PI > 0.5`.

## Figures (`figs/`, PNG, dpi 200, font >= 12 pt for slides, title + units on every plot)
Priority 1 (make these first):
- `01_stiffness_breakdown.png`: log bar chart of every spring term, plus k1 and k3, with fly values for reference.
- `02_damping_breakdown.png`: R_gap, R_hole, c1, c3; zeta_r and zeta_t vs the fly.
- `03_mode_shapes.png`: rocking and in-phase deflection sketches with f and zeta annotated.
- `04_fly_validation.png`: reproduction of the Robert 1996 response (|X|, IID, ITD).
- `05_response_mag_phase.png`: |X1|, |X2| (nm/Pa) and phase, 100 Hz-20 kHz log axis, theta = 90 and 45 deg.
- `06_modal_contributions.png`: |q_r| and |q_t| plus their phase difference (why the near side adds and the far side cancels).
- `07_iid_itd_vs_freq.png`: mechanical IID (dB) and ITD (us) vs f, with acoustic tau, at 90/45/15 deg.
- `08_iid_itd_vs_angle.png`: IID and ITD vs theta (-90 to 90 deg) at 0.5, 1, 2, 5, 10 kHz.
- `09_directivity_polar.png`: polar |V1 - V2| and |V1 + V2| at several frequencies.

Priority 2:
- `10_time_domain.png`: 5-cycle tone burst at f_r, theta = 90 deg; x1(t) and x2(t) showing mechanical vs acoustic delay.
- `11_sensitivity.png`: open-circuit mV/Pa per electrode, differential and sum vs f.
- `12_noise_snr.png`: noise-equivalent pressure (Pa/sqrt(Hz)) for sum and difference; dB(A) and SNR box.
- `13_sweep_<PARAM>.png`: f_r, f_t, zeta_r, zeta_t vs one parameter, using `params.get(**{PARAM: v})`.
  Cover SPR_BEAM, L_ARM via W_PLATE, LEG_W, LEG_L, T_POLY1, T_OX2, BP_HOLE_D, BP_HOLE_PITCH.
  Mark the base value.
- `14_design_map.png`: contours of f_r and zeta_r over (T_POLY1, T_OX2).
- `15_geometry_check.png`: top-view sketch drawn from params (plate, slits, legs, spring arms
  labelled L_ARM1/L_ARM2/L_LEG), proving the calc geometry matches the layout.
- `16_summary_table.png` and `summary.txt`: all inputs, derived values, Miles parameters, modes, checks.

## Code layout (`hand_calcs.py`)
`springs(p)`, `dampers(p)`, `miles_params(p)`, `modes(mp)`, `response(mp, f, theta, P, tau=None)`,
`electrical(p, mp, X)`, `noise(p, mp, f)`, `validate_fly()`, one `fig_xx()` per figure, `main()`.
Each physics function has a docstring with the equation and its source: Miles 1995 /
Robert 1996 appendix; Skvor or Bao & Yang 2007 for squeeze film; Roark for torsion J;
Senturia, *Microsystem Design*, for beams and pull-in.

## Workflow
Edit `params.py`, then run `python hand_calcs.py`, then `python ormia_mic_layout.py`
(or run it as a KLayout macro), then `python preview.py`. Calcs and layout always share one geometry.
