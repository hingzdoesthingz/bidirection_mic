# Ormia-inspired rocking-plate MEMS microphone: methods and equations

ME119/219 final project, UC Berkeley. AI-assisted (Claude), per course AI policy.

This file lists every method and equation used in the hand analysis (`hand_calcs.py`),
the design-tweak study, and the layout and figure conventions. All numbers are for the
current `params.py` unless marked "original".

---

## 1. What was analysed

**Device.** A poly-Si plate split into a left wing and a right wing. The plate rocks about
two torsion legs at its centre (the pivot). Each wing tip is tied to the anchored frame by
a folded beam spring. A perforated SiN backplate sits a few µm above the plate and carries
one electrode per wing: C1 on the right wing, C2 on the left wing.

**Question.** Does the plate behave like the ear of the fly *Ormia ochracea*? That is, does
the wing nearer the sound move much more than the far wing, even though the two wings are
only about 1 mm apart?

**Files.**

| file | role |
|---|---|
| `params.py` | single source of truth: geometry (µm), film thicknesses (µm), materials, air |
| `hand_calcs.py` | the analysis below; writes `figs/directivity_polar.png` and `figs/fly_effect_polar.png` |
| `ormia_mic_layout (1).py` | KLayout mask layout and cross-sections, from the same `params.py` |
| `preview.py` | PNG previews of the GDS (top view, zooms, cross-sections) |

**How to run** (from the `big project` folder):
`python hand_calcs.py`, then `python "ormia_mic_layout (1).py"`, then `python preview.py`.

---

## 2. Conventions

- **Units.** `params.py` stores lengths in µm. `hand_calcs.py` converts once: 1 µm = 10⁻⁶ m.
- **Wings.** In the landscape top view the wings lie along X. The **right wing** (C1) has
  tip displacement $x_1$; the **left wing** (C2) has tip displacement $x_2$. Both are
  out-of-plane and positive in the same direction.
- **Layout coordinates.** Inside `params.py` and the layout's DEVICE cell, the wings lie
  along *y* (+y = right wing). The layout's TOP cell places the device rotated 90°
  clockwise, which gives the landscape view.
- **Lever arm.** $s$ = `S_ARM` = `L_WING`, the distance from the pivot to a wing tip.
- **Sound angle.** $\theta$ is measured from the plate normal. $\theta = 0$: sound hits the
  plate face-on. $\theta = +90°$: sound comes from the right and reaches the right wing first.
- **Time convention.** Harmonic signals are written as $X e^{j\omega t}$, so $X$ is a
  complex amplitude and $|X|$ is the physical amplitude.

---

## 3. The model: Miles 2-DOF coupled oscillator

The model is the one Miles, Robert & Hoy used for the fly (1995; Robert et al. 1996,
appendix). Each wing tip is one mass. The two masses are joined by a coupling spring and
damper, and each is tied to ground by its own spring and damper:

$$
\mathbf{M}\ddot{\mathbf{x}} + \mathbf{C}\dot{\mathbf{x}} + \mathbf{K}\mathbf{x} = \mathbf{f},
\qquad
\mathbf{x} = \begin{bmatrix} x_1 \\ x_2 \end{bmatrix}
$$

$$
\mathbf{M} = \begin{bmatrix} m & 0 \\ 0 & m \end{bmatrix},\quad
\mathbf{K} = \begin{bmatrix} k_1 + k_3 & k_3 \\ k_3 & k_1 + k_3 \end{bmatrix},\quad
\mathbf{C} = \begin{bmatrix} c_1 + c_3 & c_3 \\ c_3 & c_1 + c_3 \end{bmatrix}
$$

By symmetry the two wings have the same spring and damper ($k_2 = k_1$, $c_2 = c_1$).

**Two modes.** Adding and subtracting the two rows splits the system into two independent
motions:

| mode | motion | modal coordinate | stiffness | damping |
|---|---|---|---|---|
| rocking | $x_1 = -x_2$ | $q_r = (x_1 - x_2)/2$ | $k_1$ | $c_1$ |
| in-phase | $x_1 = +x_2$ | $q_t = (x_1 + x_2)/2$ | $k_1 + 2k_3$ | $c_1 + 2c_3$ |

$$
m\ddot q_r + c_1\dot q_r + k_1 q_r = \tfrac{1}{2}(f_1 - f_2),\qquad
m\ddot q_t + (c_1 + 2c_3)\dot q_t + (k_1 + 2k_3) q_t = \tfrac{1}{2}(f_1 + f_2)
$$

$$
x_1 = q_t + q_r,\qquad x_2 = q_t - q_r
$$

So the plan is: find the rocking stiffness and the in-phase stiffness from the beams, and
read off $k_1$ and $k_3$.

**Idealisation.** Each wing is a rigid plate hinged at the pivot line. Springs come only
from bending or twisting of simple rectangular beams. Damping comes only from air.

---

## 4. Mass

A rigid wing of density $\rho$, thickness $t$, width $W$ and length $s$ rotating about the
pivot has moment of inertia

$$
I = \int_0^s \rho\, t\, W\, y^2\, dy = \frac{\rho\, t\, W\, s^3}{3}.
$$

The equivalent mass at the tip (the mass that has the same kinetic energy when it moves
with the tip) is

$$
m = \frac{I}{s^2} = \frac{\rho\, t\, W\, s}{3}.
$$

---

## 5. Springs

### 5.1 Beam formulas

**Bending, fixed-guided beam** (one end clamped, the other end free to move but not
rotate), width $w$, length $L$, thickness $t$ (Senturia):

$$
k_\text{bend} = \frac{12 E I}{L^3} = \frac{E\, w\, t^3}{L^3},\qquad I = \frac{w t^3}{12}
$$

**Torsion of a rectangular beam** with sides $a \ge b$ (Roark):

$$
k_\text{twist} = \frac{G J}{L}\ \ [\text{N·m/rad}],\qquad
J = a\, b^3 \left[\frac{1}{3} - 0.21\,\frac{b}{a}\left(1 - \frac{b^4}{12 a^4}\right)\right],\qquad
G = \frac{E}{2(1+\nu)}
$$

**Cantilever** (one end clamped, load at the free end): $k = 3EI/L^3$.

### 5.2 Folded tip spring

Each tip spring has two arms on each side of the tether. On one side, arm 1 and arm 2 are
**in series**; the two sides are **in parallel**:

$$
k_\text{side} = \left(\frac{1}{k_\text{bend}(w_b, L_1)} + \frac{1}{k_\text{bend}(w_b, L_2)}\right)^{-1},
\qquad k_\text{tip} = 2\, k_\text{side}
$$

where $w_b$ = `SPR_BEAM`. The free arm lengths come from the layout geometry:
$L_1$ = `L_ARM1` = $W/2 - $ `SPR_FOLD` $-$ `SPR_GAP_IN`/2 (tether to fold block), and
$L_2$ = `L_ARM2` = $W/2 - $ `SPR_FOLD` $-$ `STEM_W`/2 (fold block to stem).
The short tether and stem stubs (short and wide, so much stiffer than the arms) and the
twisting of the arms are left out.

### 5.3 Pivot legs

Two legs, each of width `LEG_W` and free length $L_\text{leg}$ = `SLIT` + `LEG_L`:

$$
k_{\theta,\text{legs}} = 2\,\frac{G J(\text{LEG\_W}, t)}{L_\text{leg}}\ \ [\text{N·m/rad}]
\quad(\text{twisting, when the plate rocks})
$$

$$
k_{z,\text{legs}} = 2\,\frac{E\,\text{LEG\_W}\, t^3}{L_\text{leg}^3}
\quad(\text{bending up and down, when the plate moves in-phase})
$$

### 5.4 Wing bending

Each half-plate bending as a cantilever from the pivot line, with $I = W t^3/12$:

$$
k_\text{plate} = \frac{3 E I}{s^3} = \frac{E W t^3}{4 s^3}
$$

### 5.5 Rocking stiffness (energy method)

In rocking, $x_1 = +x$ and $x_2 = -x$, so the plate turns by angle $x/s$. The stored energy is

$$
U_r = \underbrace{2\cdot\tfrac12 k_\text{tip} x^2}_{\text{two tip springs}}
    + \underbrace{\tfrac12 k_{\theta,\text{legs}} \left(\tfrac{x}{s}\right)^2}_{\text{leg twist}}.
$$

The matrix model stores $\tfrac12 \mathbf{x}^T\mathbf{K}\mathbf{x} = k_1 x^2$ for this motion.
Setting the two equal:

$$
k_\text{rock} = k_1 = k_\text{tip} + \frac{k_{\theta,\text{legs}}}{2 s^2}
$$

### 5.6 In-phase stiffness (springs in series)

In the in-phase motion, $x_1 = x_2 = +x$ and the plate folds into a V about the pivot.
Each tip pushes with force $F$. The half-plate bends by $F/k_\text{plate}$; the legs carry
$2F$ and move up by $2F/k_{z,\text{legs}}$. The deflections add, so these act in series:

$$
k_V = \left(\frac{1}{k_\text{plate}} + \frac{2}{k_{z,\text{legs}}}\right)^{-1}
$$

The legs do not twist in this motion. The matrix model stores $(k_1 + 2k_3)x^2$, and the
physical energy is $(k_\text{tip} + k_V)x^2$, so

$$
k_\text{inph} = k_1 + 2k_3 = k_\text{tip} + k_V
$$

### 5.7 Miles springs

$$
k_1 = k_\text{rock},\qquad k_3 = \frac{k_\text{inph} - k_\text{rock}}{2}
$$

$k_3$ is the stiffness of the "hinge" that couples the two wings. The ratio $k_3/k_1$
measures how strongly the wings are coupled (fly: 9.0).

**Rigid-wing check.** The idealisation is reasonable only if the plate is much stiffer than
the springs, roughly $k_\text{plate}/k_1 > 10$. Original design: 0.99 (not rigid). Current
design: 23.8 (reasonable).

---

## 6. Air damping

### 6.1 Squeeze film under a perforated backplate

When a wing moves, the air in the gap $h$ under the backplate is squeezed sideways to the
nearest hole and then pushed through the hole. The Škvor model as given by Bao & Yang
(2007), for $N$ holes of radius $r_0$ over a wing of area $A = W s$, with hole length
$T_\text{SiN}$ and air viscosity $\mu$:

$$
A_r = \frac{N \pi r_0^2}{A}\quad(\text{fraction of the area that is holes})
$$

$$
B = \frac{A_r}{2} - \frac{A_r^2}{8} - \frac{\ln A_r}{4} - \frac{3}{8}
$$

$$
R_\text{gap} = \frac{12\, \mu\, A^2\, B}{N \pi h^3}\quad(\text{sideways flow in the gap}),\qquad
R_\text{hole} = \frac{8\, \mu\, T_\text{SiN}\, A^2}{N \pi r_0^4}\quad(\text{flow through the holes})
$$

$$
c_\text{wing} = R_\text{gap} + R_\text{hole}\quad[\text{N·s/m, for the whole wing moving up evenly}]
$$

$N$ is the number of holes over one wing, taken from `params.hole_grid` (the same grid the
layout draws).

### 6.2 Referring the damping to the tip

The wing rotates, so a point at distance $y$ from the pivot moves at
$v(y) = v_\text{tip}\, y/s$. The damping force per unit area is proportional to the local
velocity, so the dissipated power is

$$
P = \frac{c_\text{wing}}{A}\int_0^s v(y)^2\, W\, dy
  = c_\text{wing}\, v_\text{tip}^2 \cdot \frac{1}{s}\int_0^s \left(\frac{y}{s}\right)^2 dy
  = \frac{c_\text{wing}}{3}\, v_\text{tip}^2.
$$

Matching $P = c_1 v_\text{tip}^2$:

$$
c_1 = \frac{c_\text{wing}}{3}
$$

### 6.3 Coupling damper

The device has an **open back** (no sealed cavity behind the plate), so nothing resists the
net volume that the in-phase motion pushes:

$$
c_3 = 0
$$

---

## 7. Natural frequencies and damping ratios

$$
\omega_r = \sqrt{\frac{k_1}{m}},\qquad
\omega_t = \sqrt{\frac{k_1 + 2k_3}{m}},\qquad f = \frac{\omega}{2\pi}
$$

$$
\zeta_r = \frac{c_1}{2 m \omega_r},\qquad
\zeta_t = \frac{c_1 + 2c_3}{2 m \omega_t}
$$

$\zeta = 1$ is critical damping. The fly paper quotes the loss factor
$\eta = c/(\omega m) = 2\zeta$ instead.

---

## 8. Sound excitation

A plane wave of amplitude $P$ (1 Pa in all results) arrives at angle $\theta$.

**Delay.** The wing centres are $s$ apart (each centre is $s/2$ from the pivot), so the left
wing hears the sound later than the right wing by

$$
\tau = \frac{s \sin\theta}{c}
$$

where $c$ is the speed of sound (`C_AIR`).

**Force at the tip.** The pressure force on one wing is $PA$. It acts at the wing's middle,
$s/2$ from the pivot, so its moment is $PAs/2$. The same moment is produced by a force
$PA/2$ at the tip:

$$
F = \frac{P A}{2}
$$

Relative to the plate centre, the right wing hears the sound $\tau/2$ early and the left
wing $\tau/2$ late:

$$
f_1 = F e^{+j\omega\tau/2},\qquad f_2 = F e^{-j\omega\tau/2}
$$

---

## 9. Solving for the response

### 9.1 Matrix solve (what the code does)

Substituting $\mathbf{x} = \mathbf{X}e^{j\omega t}$ turns the differential equation into a
2×2 complex linear system at each frequency:

$$
\left(\mathbf{K} - \omega^2 \mathbf{M} + j\omega\mathbf{C}\right)\mathbf{X} = \mathbf{f}
$$

`numpy.linalg.solve` is called once per frequency, for all angles at once.

### 9.2 Why the fly effect happens (modal view)

In modal form the two forcing terms are

$$
\tfrac12(f_1 - f_2) = jF\sin\frac{\omega\tau}{2}\ \ (\text{tiny, because } \omega\tau \ll 1),\qquad
\tfrac12(f_1 + f_2) = F\cos\frac{\omega\tau}{2} \approx F.
$$

So the rocking mode is driven only by the tiny arrival-time difference. For one wing to
become directional, $q_r$ must grow until it is comparable to $q_t$, and the two must be in
phase. Then they **add** on the near wing ($x_1 = q_t + q_r$) and **cancel** on the far wing
($x_2 = q_t - q_r$).

**Approximate rule at the rocking resonance.** At $\omega = \omega_r$ the rocking stiffness
and mass cancel, so $q_r = F\sin(\omega_r\tau/2)/(\omega_r c_1)$. If the in-phase mode is
lightly damped ($\omega_r c_3$ and $\omega_r c_1$ both much smaller than $2k_3$), then
$q_t \approx F\cos(\omega_r\tau/2)/(2k_3)$. Both are real and positive, so they are in
phase, and their ratio is

$$
r = \frac{q_r}{q_t} \approx \frac{2k_3 \tan(\omega_r\tau/2)}{\omega_r c_1} \approx \frac{k_3\,\tau}{c_1},
\qquad
\frac{|x_1|}{|x_2|} = \frac{1 + r}{|1 - r|}.
$$

This shows the two design knobs directly: a **stiff hinge** (large $k_3$) and **low damping**
(small $c_1$). It also shows why *too little* damping hurts: once $r$ passes 1, the far wing
stops cancelling and the ratio falls again. The best case is $r \approx 1$.
Current design: $r = 0.56$, giving 11.1 dB, which matches the full matrix solve.
(For the original design the light-damping condition fails, and the full solve gives 0.01 dB.)

---

## 10. Outputs

**Polar (directivity) plot.** A polar plot is the response vs sound angle at a fixed
frequency (a Bode plot is the response vs frequency at a fixed angle). For each frequency
in {0.5, 1, 2, 5, 10} kHz and each $\theta$ from −180° to 180°:

- right wing alone: $|x_1(\theta)|$
- rocking: $|x_1(\theta) - x_2(\theta)|$

Each curve is divided by its own maximum so the shapes can be compared. The legend gives
that maximum in nm/Pa. File: `figs/directivity_polar.png`.

**Directivity metric.** The near-vs-far difference for one wing at frequency $f$:

$$
\text{IID} = 20\log_{10}\frac{|x_1(\theta = +90°)|}{|x_1(\theta = -90°)|}\ \ [\text{dB}]
$$

By symmetry this equals $20\log_{10}(|x_1|/|x_2|)$ at $\theta = +90°$.

---

## 11. Validation against the fly

The same `modes()` function was run with the fly's published parameters
(Robert, Miles & Hoy 1996, appendix): $m = 2.88\times10^{-10}$ kg, $k_1 = 0.576$ N/m,
$k_3 = 5.18$ N/m, $c_1 = 1.15\times10^{-5}$ N·s/m, $c_3 = 2.88\times10^{-5}$ N·s/m.

| quantity | this model | paper |
|---|---|---|
| rocking frequency | 7118 Hz | 7114 Hz |
| in-phase frequency | 31014 Hz | 31035 Hz |
| rocking loss factor $\eta_r$ | 0.893 | 0.89 |
| in-phase loss factor $\eta_t$ | 1.231 | 1.23 |

With the fly's area ($A = 0.288$ mm²) and delay ($\tau = 2.5$ µs) the model gives a peak
IID of 27 dB at 8.6 kHz.

---

## 12. What-if cases (fly-effect figure)

`figs/fly_effect_polar.png` shows $|x_1(\theta)|$ at the rocking frequency $f_r$ for three
cases, each normalised to its own maximum:

1. **Design as is.**
2. **Fly damping:** damping set to the fly's $\zeta_r = 0.45$:
   $c_1 = 0.45 \cdot 2 m \omega_r$.
3. **Fly damping + rigid plate:** as case 2, with $k_\text{plate} \to \infty$. The V-fold is
   then resisted only by the legs bending, $k_V = k_{z,\text{legs}}/2$, so
   $k_3 = (k_\text{tip} + k_{z,\text{legs}}/2 - k_\text{rock})/2$.

---

## 13. Design tweak study

### 13.1 Method

Only values in `params.py` were changed; the architecture stayed the same. A short
search script (kept outside the project) repeated sections 4–9 for each candidate:

1. **Grid search** over plate width `W_PLATE` (1000–3000 µm), wing length `L_WING`
   (500–1000 µm), spring beam width `SPR_BEAM` (5–20 µm), hole diameter `BP_HOLE_D`
   (12–30 µm) and hole pitch `BP_HOLE_PITCH` (30–40 µm). A second grid also varied plate
   thickness `T_POLY1` (2–4 µm) and air gap `T_OX2` (3–6 µm).
2. **Layout rules** every candidate had to pass. These are the layout script's release rules
   (`LEG_W` ≤ 2·`UNDERCUT`, `BP_HOLE_PITCH` − `BP_HOLE_D` ≤ 2·`UNDERCUT`,
   `SPR_FOLD` ≥ `SPR_BEAM`; `STEM_W` was not changed) plus two geometry checks: hole
   smaller than pitch, and spring arm 1 of positive length.
3. **Score:** the largest IID at $\theta = 90°$ between 300 Hz and 10 kHz, with the peak
   inside 0.5–8 kHz (the audio band of interest).
4. **Choice:** a moderate set (3 µm plate, 4 µm gap) rather than the highest score, because
   thicker films are harder to make and very low damping makes the result fragile
   (section 9.2).

### 13.2 How the knobs work (scaling)

For roughly equal arms ($L_1 \approx L_2 = L$, so $k_\text{tip} \approx E w_b t^3/L^3$):

$$
\frac{k_\text{plate}}{k_\text{tip}} \approx \frac{W L^3}{4\, w_b\, s^3},\qquad L \approx \frac{W}{2}
$$

A wider plate, shorter wings and narrower spring beams all stiffen the hinge relative to
the tip springs (higher $k_3/k_1$). Thickness $t$ cancels out of this ratio.

When gap flow dominates the damping ($R_\text{gap} \gg R_\text{hole}$), $c_1 \propto 1/h^3$.
At fixed layout, $m \propto t$ and $k_1 \propto t^3$, so $\omega_r \propto t$ and

$$
\zeta_r = \frac{c_1}{2 m \omega_r} \propto \frac{1}{t^2 h^3}.
$$

A thicker plate and a bigger gap cut the damping ratio quickly. Bigger holes cut it further
by lowering $B$ and $R_\text{hole}$.

### 13.3 Values changed

| parameter | original | current |
|---|---|---|
| `W_PLATE` (plate width, across the wings) | 1000 µm | 1500 µm |
| `L_WING` (each wing, = $s$) | 1000 µm | 500 µm |
| `SPR_BEAM` (tip spring beam width) | 20 µm | 10 µm |
| `BP_HOLE_D` (acoustic hole diameter) | 12 µm | 30 µm |
| `T_POLY1` (plate thickness) | 2 µm | 3 µm |
| `T_OX2` (air gap) | 3 µm | 4 µm |

### 13.4 Results

| quantity | original | current | fly |
|---|---|---|---|
| arm lengths $L_1$ / $L_2$ | 440 / 450 µm | 690 / 700 µm | – |
| tip mass $m$ | 1.55×10⁻⁹ kg | 1.75×10⁻⁹ kg | 2.88×10⁻¹⁰ kg |
| $k_\text{tip}$ | 0.290 N/m | 0.129 N/m | – |
| leg twist at tip $k_{\theta}/2s^2$ | 0.032 N/m | 0.415 N/m | – |
| $k_\text{plate}$ | 0.320 N/m | 13.0 N/m | – |
| $k_{z,\text{legs}}$ | 46.9 N/m | 158 N/m | – |
| $k_1$ / $k_3$ | 0.322 / 0.142 N/m | 0.544 / 5.36 N/m | 0.576 / 5.18 N/m |
| $k_3/k_1$ | 0.44 | 9.9 | 9.0 |
| $k_\text{plate}/k_1$ (rigid wing if > 10) | 0.99 | 23.8 | – |
| holes per wing $N$, area ratio $A_r$ | 576, 0.065 | 444, 0.42 | – |
| $R_\text{gap}$ / $R_\text{hole}$ | 1.49×10⁻³ / 6.1×10⁻⁵ N·s/m | 4.08×10⁻⁵ / 1.1×10⁻⁶ N·s/m | – |
| $c_1$ | 5.18×10⁻⁴ N·s/m | 1.40×10⁻⁵ N·s/m | 1.15×10⁻⁵ N·s/m |
| rocking $f_r$, $\zeta_r$ | 2292 Hz, 11.6 | 2807 Hz, 0.23 | 7118 Hz, 0.45 |
| in-phase $f_t$, $\zeta_t$ | 3144 Hz, 8.4 | 12778 Hz, 0.05 | 31014 Hz, 0.62 |
| delay $\tau$ at 90° | 2.94 µs | 1.47 µs | 2.5 µs |
| IID (one wing, +90° vs −90°) | 0.01 dB at 2.2 kHz | 11.1 dB at 2.8 kHz | 27 dB at 8.6 kHz |

---

## 14. Layout and figures

- **Orientation.** The DEVICE cell is drawn with the wings along *y*. The TOP cell places it
  rotated 90° clockwise (`db.Trans.R270`), so +y becomes the right wing (C1).
  `preview.py` draws the device as placed in the TOP cell.
- **Design-rule checks** printed by the layout script (all pass for the current design):
  legs and stem narrow enough to release by HF undercut, oxide releases between holes,
  fold block at least as wide as a spring beam, backplate posts placed.
- **Figures.**

| file | content |
|---|---|
| `ormia_mic_topview.png` | top view, all masks, C2 left / C1 right |
| `ormia_mic_slits_zoom.png` | folded tip spring and pivot leg close-ups |
| `ormia_mic_xsections.png`, `ormia_mic_xsection_zoom.png` | cross-sections A–A′ (along the wings) and B–B′ (through the legs) |
| `figs/directivity_polar.png` | polar plots of $\lvert x_1 \rvert$ and $\lvert x_1 - x_2 \rvert$ at 0.5–10 kHz |
| `figs/fly_effect_polar.png` | $\lvert x_1 \rvert$ at $f_r$ for the three what-if cases |

---

## 15. Assumptions and limitations

- Wings treated as rigid plates hinged at the pivot. This is reasonable for the current
  design ($k_\text{plate}/k_1 = 23.8$) but was poor for the original (0.99).
- Springs from simple beam formulas only: no FEA, no stress stiffening, no residual stress.
- Tip-arm twisting and the short tether and stem stubs are ignored.
- Damping from the squeeze-film model only. Hole entrance effects, slit leakage and
  radiation damping are ignored. Open back, so $c_3 = 0$.
- Sound force taken as uniform pressure $P$ on each wing with a pure time delay. Diffraction
  around the chip is ignored. The model is symmetric front-to-back.
- No electrical model: no electrostatic forces, read-out, pull-in or noise.
- The directional effect is narrow-band: strong near $f_r \approx 2.8$ kHz, weaker away from it.
- Fabrication: 30 µm holes on a 40 µm pitch leave 10 µm SiN bridges and about 4 µm of
  electrode between hole cut-outs. A 3 µm plate and a 4 µm gap must be allowed by the process.

---

## 16. References

- Miles, R. N., Robert, D., & Hoy, R. R. (1995). Mechanically coupled ears for directional
  hearing in the parasitoid fly *Ormia ochracea*. *J. Acoust. Soc. Am.*, 98(6), 3059–3070.
- Robert, D., Miles, R. N., & Hoy, R. R. (1996). Directional hearing by mechanical coupling
  in the parasitoid fly *Ormia ochracea*. *J. Comp. Physiol. A*, 179, 29–44.
- Bao, M., & Yang, H. (2007). Squeeze film air damping in MEMS. *Sensors and Actuators A*,
  136, 3–27. (Source of the Škvor perforated-plate model.)
- Senturia, S. D. (2001). *Microsystem Design*. Kluwer. (Beam stiffness.)
- Young, W. C., & Budynas, R. G. (2002). *Roark's Formulas for Stress and Strain* (7th ed.).
  McGraw-Hill. (Torsion constant of a rectangle.)
