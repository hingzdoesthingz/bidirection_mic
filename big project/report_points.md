# Report talking points: every section (updated 2026-12-14, Step 3)

Research notes for writing the report (`report/sections/*.tex`). They are facts, numbers and citations in note form,
not sentences: the course AI policy says you write the prose. Step 4 moves these notes into the .tex files as `%`
comments under each heading.

**Citing.** Write `\cite{key}`. Keys are `author-year-context`.
- **In `refs.tex` now** (numbered by first citation):
  - blauert-spatial, kinsler-acoustics, mason01-accuracy, robert96-fly, miles95-model, middlebrooks91-humancues;
  - zawawi20-micreview, shah19-micreview, beranek-transducers, knowles-micspecs, ifixit-teardown;
  - miles09-optical, kuntzman14-piezo, wilmott16-comb, bruck07-alarmtone, ul217-loudness, jain15-dhh;
  - senturia-mems, roark-torsion, bao07-damping, skfem-fem, leissa-plates, lin26-process.
- **Candidates** (commented out in `refs.tex`; they switch on once cited):
  - products / drones: soundskrit-product, milespatent-hearingaid, alves19-drone, discovair-array, robinradar-range;
  - textbooks for the methods: rao-vibrations, timoshenko-plates, zienkiewicz-fem, bao05-memsbook, gabrielson93-noise;
  - fabrication (Sec. 4): franssila-microfab, koester01-mumps, hwang97-notching.
- Every entry in `refs.tex` has a comment line with its DOI and/or link (not printed).

**Pages** (updated in Step 4).
- Sec. 1 is written and kept short on purpose (space); the old 1.5-page target is dropped.
- With the Step 4 additions (Tab. iter, Ritz / sag / bearing equations, spec bullets, 3.4 prompt), the paper is
  **5 pages with filler on (~1 page over)**. With filler off it is also 5, but only because two figures float to
  page 5 (page 4's right column is empty).
- Suggested cuts (your call): drop Tab. modes (numbers are in Tab. iter); drop Fig. air or fold the 0.8 dB into one
  sentence; merge Tab. results into Tab. iter; shrink Fig. polar (0.78 -> 0.55 columnwidth); trim the 2.2 / 3.2 /
  Sec. 5 budgets.

---

## Abstract (~90 words, write it last)
- **Problem:** telling sound direction with a sub-mm device; the two "ears" are too close for usable ITD/ILD.
- **Idea:** copy the mechanically coupled ears of the fly *Ormia ochracea*; application: alarm-direction sensing for
  deaf / hard-of-hearing users (3.1 kHz alarm tone).
- **Design:** a poly-Si plate rocking on torsion legs, read by a split perforated backplate (C1 | C2), in an 8-mask
  surface-micromachining process. v1 is drawn: 3 µm plate, 2.6 mm die.
- **Method:** a design loop with three models: 2-DOF lumped → FEA → Rayleigh–Ritz → FEA.
- **Result:**
  - 2-DOF predicts 11.1 dB for v1;
  - FEA shows plate sag cuts it to 0.8 dB;
  - the Ritz-sized v2 (6 µm plate, 1250 µm span, narrow legs) meets all seven specs in the Ritz model;
  - FEA confirms the sag fix, with a ~3 dB lower ILD (15.6 → ~12–13 dB).

---

## 1.1 Directional Hearing at Small Scale (written)
- Done: cues, τ_max = d/c, d ≳ λ for shadowing, Tab. cues, Fig. itd, *Ormia* mechanism, 2°.
- Check:
  - the human ILD "~20 dB" in Tab. cues against \cite{middlebrooks91-humancues} or \cite{blauert-spatial}
    (it is frequency dependent: ~20 dB is the high-frequency end);
  - the 2° figure was seen only in secondary quotes of \cite{mason01-accuracy}.
- Could add (one clause): the device's wing centres are 500 µm apart, so τ_max = 1.47 µs, the fly's scale.

## 1.2 MEMS Microphones (written)
- Done: structure, readout, specs, "omnidirectional", Fig. mic (schematic + Knowles die photo at 3/4 size).
  The bracketed definitions were dropped (too long).
- Could add: hearing aids already use 2 mics ~1 cm apart; ~1 mm spacing fails: at 1 kHz kd = 0.018 (−35 dB) against
  a ±1 dB (12 %) part-to-part mismatch \cite{knowles-micspecs}.
- Could add: the commercial die is ~1.1 mm square with a ~0.75 mm diaphragm (from the photo's scale). Compare with S7.

## 1.3 Purpose of Project (written, kept short; S1–S7 drafted as one-line bullets for you to reword)
- Fixed in your text: `${\sim}85$\,dB(A)` (was a LaTeX error), units, *et al.*, "them"; cites added for 3.1 kHz
  (bruck07-alarmtone) and 85 dB(A) (ul217-loudness).
- Check: "piezoelectric ports" (Kuntzman & Hall use piezoelectric *sensing*); spell out NPS; "amplitude" → "level",
  and "at 3 m".
- Remaining notes below are for reference (most are already used in your text).

**Past work** (research only, none in mass-market products):
- optical readout: Miles *et al.* \cite{miles09-optical}, 1 × 2 mm rocking diaphragm, < 36 dBA; optics are bulky and costly;
- piezoelectric see-saw: Kuntzman & Hall \cite{kuntzman14-piezo}, ~2 mm, estimates the angle;
- comb-finger capacitive: NPS group \cite{wilmott16-comb}, later tuned to drone tones \cite{alves19-drone};
- review \cite{shah19-micreview}: all need tuned stiffness/damping ratios, so they are hard to make in volume;
- closest product: Soundskrit SKR0400 (2022) \cite{soundskrit-product}. It is directional but senses air flow,
  not coupled ears. Miles holds a hearing-aid patent \cite{milespatent-hearingaid}; no product found.

**What is new here** (design choices, not "first" claims):
- the standard capacitive-mic process plus a split perforated backplate (C1 | C2): C1 + C2 = pressure,
  C1 − C2 = direction, on one die;
- separate knobs: legs + tip springs set k1; plate + legs set k3; holes + gap set the damping;
- designed against one application's specs, and checked with three models (2-DOF → Ritz → FEA).

**Application: an alarm-direction sensor for sound-awareness wearables** (deaf / hard-of-hearing (DHH) users; also home robots).
- **Need:**
  - hearing aids and implants help recognise sounds but not localise them;
  - DHH users want direction shown on a head-worn display (study with 24 participants) \cite{jain15-dhh};
  - phones already recognise alarms, but without direction.
- **Fit to this device:**
  - alarms are tonal (~3.1–3.2 kHz smoke/CO tone \cite{bruck07-alarmtone}), so a narrow resonance is a feature;
  - they are loud (85 dBA at 3 m \cite{ul217-loudness}), so noise is not the limit;
  - left / right / front is enough; the sensor is mm-size and passive.
- **Why not the other applications** (one line each):
  - drones: tones < 1 kHz need f_r < 1 kHz (k1 ~10× softer, so gravity sag and pull-in in a 4 µm gap), and they
    are quiet at range \cite{robinradar-range};
  - hearing aids / AR speech: need a flat 0.2–8 kHz response and < 30 dBA;
  - birds / ecology: quiet at range, wind outdoors.
- **Caveat:** 520 Hz low-tone alarms (required for hard-of-hearing sleepers) have only their 5th harmonic
  (2.6 kHz) in band \cite{bruck07-alarmtone}.

**Specs** (checked by `spec_check.py`, 2-DOF ballpark, and `ritz_model.py`):

| # | Requirement | What it means | Source |
|---|---|---|---|
| S1 | f_r = 3.1 kHz ± 5 % at bias | the resonance sits on the alarm tone, where the ILD peaks | bruck07-alarmtone |
| S2 | ILD(90°) ≥ 6 dB at f_r | the near wing moves ≥ 2× the far wing, so C1/C2 mismatch can't swamp the cue | compare robert96-fly (≤ 12 dB) |
| S3 | ILD ≥ 3 dB over 2.6–3.6 kHz | covers alarm-to-alarm tone spread (±0.5 kHz **assumed**: check UL 217) and the 520 Hz alarm's 5th harmonic | bruck07-alarmtone |
| S4 | bearing error ≤ 10° for \|θ\| ≤ 60°, at 60 dB SPL, 0.1 s, 2 % C1/C2 mismatch | points the user to a ~30° sector | jain15-dhh; 60 dB = 85 dBA at 3 m minus 25 dB: ~53 m in free field (−20 log r; 10 m gives ~75 dB), or closer with walls in between ul217-loudness, kinsler-acoustics; temporal-3 beep 0.5 s; 2 % is an **assumed** on-die match (part-to-part ±1 dB, knowles-micspecs) |
| S5 | pressure-channel noise ≤ 30 dB SPL in a 1 kHz band | quieter than a quiet room, so the room limits detection | phone mics ~29–35 dBA, knowles-micspecs |
| S6 | no backplate contact up to 110 dB SPL (tip < g/3) | survives an alarm 0.3 m away (~105 dB) | ul217-loudness, kinsler-acoustics |
| S7 | die ≤ 3 mm | fits standard mic packages | knowles-micspecs |

**Results against the specs** (Ritz model, at bias, in air):

| | S1 f_r | S2 ILD | S3 band minimum | S4 error | S5 noise | S6 contact | S7 die | Met |
|---|---|---|---|---|---|---|---|---|
| v1 (drawn) | 2.50 kHz | 0.9 dB | 0.3 dB | 37° | 2.5 dB SPL | 100 dB | 2.61 mm | S5, S7 |
| v2 (proposed) | 3.10 kHz | 15.6 dB | 3.2 dB | 1.9° | 9.6 dB SPL | 123 dB | 2.36 mm | all 7 (Ritz) |

- FEA check of v2:
  - f_r comes out ~3.5 % high, still inside ±5 %, and the bias can trim it;
  - the ILD is ~3 dB lower than Ritz, so S2 still passes but **S3 (0.2 dB margin) is not confirmed**.
- Message:
  - noise is not the limit;
  - plate sag makes C1 − C2 tiny next to C1 + C2, so a 2 % mismatch dominates the bearing error (37° for v1).
    This is the same argument as for two mics in 1.2.

---

## 2.1 Coupled-Ear Model (~90 words) Fig. model, Eqs. eom–modes
- **Model:** each ear (wing tip) is a mass m on k1 and c1 to ground; the bridge is a torsional coupling k3, c3
  \cite{robert96-fly,miles95-model}. Fig. model is redrawn: fulcrum, x1 on the **right**.
- **Forcing:** equal-size forces with phases ±ωτ/2, τ = s·sinθ/c (Eq. modes).
- **Two modes** \cite{rao-vibrations}:
  - **rocking** (x1 = −x2): k1, c1;
  - **in-phase** (x1 = x2): k1 + 2k3, c1 + 2c3.
- Rocking is driven by sin(ωτ/2) ≈ ωτ/2 (tiny); in-phase by cos(ωτ/2) ≈ 1.
- **Near ear = in-phase + rocking (they add); far ear = in-phase − rocking (they cancel).** So the ILD is large even though τ is tiny.
- **Conditions:** a stiff bridge (k3 ≫ k1) and a lightly damped rocking resonance.
  - At f_r the rocking/in-phase ratio r ≈ k3·τ/c1, and the best value is ≈ 1.
  - Overshoot (too little damping) lowers the ILD again.
- **Fly values** \cite{robert96-fly}: k3/k1 = 9.0, f_r = 7.1 kHz, f_t = 31 kHz, ζ_r = 0.45.

## 2.2 Rocking-Plate Device (~140 words) Fig. concept
- **Plate:** one poly-Si plate. Its left and right halves (each 500 µm long) are the two "ears".
- **Pivot:** two torsion legs at the middle of the long edges; the plate rocks like a seesaw.
- **k1:** folded slit springs at each wing tip, plus the leg twist.
- **k3:** what resists the V-shaped in-phase motion, i.e. plate bending + leg bending.
- **Release slits:** 3 µm, narrow to limit air leaking around the plate.
- **Backplate:** 1 µm perforated SiN, 4 µm above the plate. The POLY2 electrode is split at the pivot line:
  **C1 over the right wing, C2 over the left**.
- **Readout:** C1 − C2 = direction (figure-8, `directivity_polar.png`); C1 + C2 = pressure (omni).
  Each wing alone is directional (the fly effect).
- **Open back:** a backside DRIE cavity, so c3 = 0 and no trapped air.
- The same process as a conventional capacitive mic: manufacturable.

---

## 3. Design: suggested structure = the design loop (each model's blind spot sets up the next)
1. **Specs** from the application (1.3, S1–S7).
2. **2-DOF lumped model:** sizes v0 → v1. Fast, explains the physics; blind spot: the plate is rigid.
3. **FEA of v1:** confirms rocking, but finds the **plate sag** (in-phase 4.29 vs 12.78 kHz), so 0.8 dB.
4. **Rayleigh–Ritz:** adds plate bending to the lumped model. It reproduces the FEA (±4 %), runs in < 1 s with bias,
   air damping and readout, and **sizes v2** by sweeping (t, W, spring beams, legs).
5. **FEA of v2:** confirms the sag fix. Blind spot: near-square legs (bracketed). Next would be 3D solid FEA.
- Tell it in the order it happened. The honest "W 1000 → 1500 made the sag worse" is part of the story:
  the 2-DOF model can't see that, because f_sag ∝ t/W².
- Suggested headings:
  - 3.1 Layout (v1 as drawn);
  - 3.2 Hand Calculations (2-DOF, v0 → v1);
  - 3.3 FEA (finds the sag; fold in the 0.8 dB in-air result);
  - 3.4 Rayleigh–Ritz Redesign (v2), replacing "Operation in Air".

**Iteration table** (proposed Tab. iter):

| | v0 | v1 (drawn) | v2 (proposed) |
|---|---|---|---|
| Plate W × 2s × t (µm) | 1000 × 2000 × 2 | 1500 × 1000 × 3 | 1250 × 1000 × 6 |
| Spring beam / leg width (µm) | 20 / 20 | 10 / 20 | 6 / 5.3 |
| Gap / hole (µm) | 3 / 12 | 4 / 30 | 4 / 30 |
| Sized with | first guess | 2-DOF | Ritz |
| f_r / f_t (kHz), model | 2.29 / 3.14, 2-DOF | 2.81 / 12.78, 2-DOF; 2.69 / 4.29, FEA | 3.10 / 10.3, Ritz at bias; 3.71 / 9.92, FEA 0 V |
| k3/k1 | 0.44 | 9.9 (2-DOF); 0.77 (FEA) | 3.8 (Ritz); 3.1 (FEA) |
| ζ_r | 11.6 | 0.23 | 0.11 |
| ILD at 90° | 0.01 dB | 11.1 dB (2-DOF); 0.8 dB (FEA, air) | 15.6 dB (Ritz); ~12–13 dB (Ritz − 3 dB) |
| Die (mm) | 3.16 | 2.61 | 2.36 |
| Specs met | — | S5, S7 | S1–S7 (Ritz), S3 not confirmed |

## 3.1 Layout and Dimensions (~90 words) Fig. layout, Tab. params
- **Die:** 2118 × 2606 µm, drawn in KLayout from a script.
  - All geometry lives in `params.py`, which every model reads, so layout and analysis can't drift apart.
- **Pads:** three 100 µm pads, C1 (right), C2 (left), COM (plate).
- **8 masks:** POLY1, DIMPLE, ANCHOR, SiN, POLY2, CONTACT, METAL, CAVITY.
- **Counts:** 888 holes (30 µm, 40 µm pitch); 116 posts (20 µm, on the anchored frame); 40 dimples (6 µm).
- **Design rules (all pass):**
  - legs and stems ≤ 30 µm wide (2 × the 15 µm HF undercut);
  - 10 µm of oxide between holes;
  - posts only on the frame.
- **Risk:** 10 µm SiN bridges between holes; ~4 µm electrode strips.
- **v2 changes only POLY1 thickness and three in-plane sizes** (W, spring-beam width, leg width): no new masks.
  The 5.3 µm legs pass the design rules.

## 3.2 Hand Calculations: 2-DOF lumped model (~120 words) Eqs. map1–map3
**Equations:**
- Eq. eom: M ẍ + C ẋ + K x = F, with the 2 × 2 Miles matrices.
- Eq. modes: ω_r² = k1/m, ω_t² = (k1 + 2k3)/m.
- Eqs. map1–3 (geometry → parameters):
  - m = ρtWs/3;
  - k1 = k_tip + k_θ,legs/2s²;
  - k3 from plate cantilever bending in series with leg bending;
  - c1 = (R_gap + R_hole)/3.

**Parameter sources:**
- fixed-guided beam k = Ewt³/L³ \cite{senturia-mems};
- rectangular-bar torsion J = ab³[1/3 − 0.21(b/a)(1 − b⁴/12a⁴)] \cite{roark-torsion};
- Škvor perforated squeeze film \cite{bao07-damping,bao05-memsbook}.

**v1 values:** m = 1.75 × 10⁻⁹ kg; k1 = 0.544 N/m (k_tip 0.129 + legs 0.415); k3 = 5.36 N/m (k3/k1 = 9.9);
c1 = 1.4 × 10⁻⁵ N·s/m (97 % gap flow, 3 % holes); c3 = 0.

**Solved:** 2 × 2 eigenproblem plus forced response at each frequency \cite{rao-vibrations}.

**Results:**
- f_r 2.81 kHz (ζ 0.23), f_t 12.78 kHz;
- ILD 11.1 dB (near tip 54.7 nm/Pa, far 15.3), > 3 dB over 2.0–3.9 kHz: narrow-band.

**Check:** the fly's parameters give 7118 / 31014 Hz, against 7114 / 31035 Hz \cite{robert96-fly} (< 0.1 %).

**v0 → v1 (parameter study):**
- shorter wings (1000 → 500 µm), a wider plate (1000 → 1500), narrower spring beams (20 → 10): k3/k1 0.44 → 9.9;
- bigger holes (12 → 30 µm), thicker plate (2 → 3 µm), bigger gap (3 → 4 µm): ζ 11.6 → 0.23;
- result: 0.01 dB → 11.1 dB.

**Assumptions to state:** rigid wings, simple beams, air damping only, open back, no electrostatics.

## 3.3 Finite-Element Modal Analysis (~120 words) Fig. fea (Tab. modes optional)
**Model:**
- the whole released POLY1 (plate, legs, folded springs) as a Kirchhoff plate;
- Morley triangles in scikit-fem \cite{skfem-fem,zienkiewicz-fem};
- mesh 2.5 µm at springs and legs, 20 µm elsewhere; clamped at leg ends and spring stems; vacuum.

**Equation (weak form, if room):**
- ∫ D[(1−ν) w,ij v,ij + ν ∇²w ∇²v] dA = ω² ∫ ρt w v dA, with D = Et³/12(1−ν²) \cite{timoshenko-plates};
- solved as the sparse eigenproblem K φ = ω² M φ.

**Checks:** a clamped square plate vs Leissa \cite{leissa-plates}: −0.22 %; coarse vs fine mesh < 1 %.

**v1 results:**
- **rocking 2.69 kHz** (2-DOF 2.81, −4 %). The plate stays flat (plane fit R² = 1.000), so the rigid-wing assumption holds for rocking.
- **in-phase 4.29 kHz** (2-DOF 12.78): the plate **sags between the two legs**. The pivot line is held only at its ends, 1500 µm apart.
  Effective k3/k1 = **0.77, not 9.9**.
- in air (one line): only **0.8 dB** at 2.61 kHz; the in-phase mode (3.93 kHz) swamps rocking.
- higher modes: spring beams 6.70–7.24 kHz, plate twist 11.89, pitch 12.82 kHz.

**One-line explanation of the sag:**
- treat the pivot strip as a simply supported beam of span W \cite{rao-vibrations}:
  f_sag = (π/2W²)·√(Et²/12ρ) = **5.0 kHz**;
- combine with the rigid in-phase mode by Dunkerley, 1/f_t² = 1/12.78² + 1/5.0², giving **4.66 kHz** (FEA 4.29);
- **f_sag ∝ t/W²**: thicker plate, shorter span. Widening W from 1000 to 1500 in v0 → v1 made it worse.

## 3.4 Rayleigh–Ritz Redesign, v2 (~100 words) Tab. iter, Ritz equations
**Why Ritz:** the 2-DOF model can't see plate bending, and FEA is too slow to iterate with bias, damping and
readout. Ritz is the middle ground: a few assumed shapes, energy → K and M \cite{rao-vibrations,leissa-plates}.

**Equations (main ones for the report):**
- shapes: w(x,y,t) = Σ a_i(t) φ_i(x,y), φ_i = g(x)·h(y). Six shapes:
  - rocking η/s and rocking-with-sag cos(πξ/W)·η/s;
  - even: 1, wing fold ψ(|η|/s), sag cos(πξ/W), and sag × fold;
- strain energy \cite{timoshenko-plates}:
  U = (D/2)∫[(∇²w)² − 2(1−ν)(w_xx w_yy − w_xy²)] dA + ½k_tip Σ w_tip² + ½qᵀK_beam q + ½(GJ/L)θ_leg²;
- kinetic energy: T = (ρt/2)∫ẇ² dA;
- K_ij = ∂²U/∂a_i∂a_j, M_ij = ρt∫φ_iφ_j dA; free vibration det(K − ω²M) = 0;
- forced: (K − K_e − ω²M + jωC) a = F, with
  - C_ij = b∫φ_iφ_j dA (Škvor b per area \cite{bao07-damping});
  - F_i = ∫P e^{−jkx·sinθ} φ_i dA;
  - K_e = electrostatic softening \cite{senturia-mems};
- ILD = 20 log|w̄_C1 / w̄_C2| (averages over the electrode areas).

**Solved:** Gauss–Legendre integration (40 × 40), `scipy.linalg.eigh`, then a 6 × 6 complex solve per frequency.

**Checks:**
- sag shapes removed: 2.81 / 13.5 kHz, back to the 2-DOF result;
- v1 vs FEA: rocking 2.78 vs 2.69 (+3 %), in-phase 4.44 vs 4.29 (+4 %), k3/k1 0.77 vs 0.77, ILD 0.9 vs 0.9 dB.

**Sweep** (legs retuned so f_r = 3.1 kHz at bias):

| t / W (µm) | ILD at f_r | band minimum | Specs met |
|---|---|---|---|
| 3 / 1000 | 2.6 dB | 1.6 dB | S2 and S3 fail |
| 5 / 1250 | 6.9 dB | 2.4 dB | S3 fails |
| 6 / 1500 | 9.1 dB | 2.0 dB | S3 fails |
| **6 / 1250, spring beams 6 µm, legs 5.3 µm (v2)** | 15.6 dB | 3.2 dB | all 7 |

- Damping can't fix S3: smaller holes lower the peak ILD and keep the band ILD ≤ 2.4 dB.

**v2 at bias:** V_b = 6.7 V; f_r 3.10, f_t 10.3 kHz; ζ 0.11; 1.9°; contact at 123 dB.

**Why the legs end up near-square:** for w < t, torsion J ∝ w³t but bending I ∝ wt³. A tall, narrow leg is a hinge
that is soft in twist and stiff in lift, exactly what rocking vs in-phase needs.

**FEA of v2** (`fea_check.py`, fine mesh):
- the plate FEA treats a strip with J = wt³/3 (thin-strip limit), 2.7× Roark's J for a 5.3 × 6 µm leg;
- like-for-like (Ritz with the same J): rocking agrees within 1 %;
- bracketed by two FEA runs:
  - legs at true width (bending right): in-phase **9.92 kHz** (Ritz 10.49, +6 %);
  - legs narrowed to 1.95 µm (torsion = Roark): rocking **3.71 kHz** (Ritz 3.58, −3.5 %);
- Ritz over-predicts the ILD by ~3 dB like-for-like (14.5 vs 11.8 dB at 0 V);
- next check: 3D solid FEA of the legs (the Ansys STEP geometry exists).

**Tolerance:** leg width ±0.6 µm gives f_r ±3 % (inside S1); the bias voltage can trim it.

---

## 4. Fabrication Process (60 + 8 × 20 words) Fig. process, \cite{lin26-process}
**Overview:** 8-mask surface micromachining on a 500 µm Si wafer plus a backside DRIE. It is the same flow as a
conventional capacitive mic. Say which "typical" options (PSG, CPD, ...) your course process uses.

- **i. Isolation oxide:** 1 µm thermal oxide. It isolates POLY1 and is the DRIE etch stop.
- **ii. POLY1:** LPCVD poly-Si, doped and annealed for low stress; 3 µm (v1) or **6 µm (v2; the process allows it)**.
  The POLY1 mask, by **RIE**, defines the plate, legs, springs, frame and 3 µm slits.
  - **v2's 6 µm needs plain anisotropic RIE (ICP, Cl₂/HBr), not DRIE** \cite{franssila-microfab}:
    - the narrowest trenches are the 3 µm slits, so the aspect ratio is 2:1, far below the ~5–10:1 where Bosch
      DRIE becomes necessary (typical rule of thumb, check);
    - it stops on the isolation oxide: poly:oxide selectivity is ~30:1 (Cl₂) to ~100:1 (HBr), so a 20 % over-etch
      (1.2 µm) removes < 0.05 µm of oxide;
    - mask: thick resist, or an oxide (PSG) hard mask as in the MUMPs POLY1 step \cite{koester01-mumps}. MUMPs strips
      the hard mask by RIE after the etch (here it could also go in the HF release); no extra mask layer;
    - RIE sidewalls are ~88–90°. A 1° taper narrows the 5.3 µm leg by ~0.1 µm per side, so f_r changes < 1 %;
  - **why not DRIE for POLY1:**
    - Bosch scallops (~0.1–0.3 µm) on a 5.3 µm leg;
    - **notching**: lateral undercut at the oxide stop, caused by charging \cite{hwang97-notching}. It would eat the
      base of the legs, the most sensitive feature (J ∝ ~w³);
  - **DRIE is still used, but only for step vii** (500 µm through the wafer);
  - check with the process: the deposition time and stress gradient (curl) of 6 µm LPCVD poly.
- **iii. Sacrificial oxide + DIMPLE + ANCHOR:** 4 µm oxide (PSG or LTO) sets the gap. DIMPLE makes anti-stiction
  bumps; ANCHOR opens the frame for the posts.
- **iv. SiN backplate:** 1 µm low-stress LPCVD SiN, which fills the anchors as posts. The mask etches 888 × 30 µm
  holes (acoustic path and HF access).
- **v. POLY2 electrodes:** 0.5 µm poly on the SiN, split at the pivot line (80 µm gap) into C1 / C2, with a
  3 µm clearance around each hole.
- **vi. CONTACT + METAL:** contact down to the POLY1 frame (COM); 0.5 µm Cr/Au (lift-off) for pads C1, C2, COM.
- **vii. Backside DRIE:** a Bosch etch through 500 µm of Si (CAVITY, 1058 × 1506 µm), stopping on the isolation
  oxide. This makes the open back.
- **viii. HF release:** HF clears the gap oxide through the holes and the isolation oxide from the cavity side.
  Legs and stems release by undercut; critical-point drying (CPD), with the dimples as backup.

---

## 5. Expected Results (~180 words) Tab. results, Fig. polar
- **v1, 2-DOF:**
  - f_r 2.81 kHz, ILD 11.1 dB at 90°, > 3 dB over 2.0–3.9 kHz;
  - comparable to the fly's ~12 dB \cite{robert96-fly};
  - polar: at the fly's ζ 0.45 it falls to 5.1 dB; the sweet spot is r = k3·τ/c1 ≈ 1.
- **v1, FEA in air:** 0.8 dB. The plate sag puts the in-phase mode (3.93 kHz) next to rocking.
- **v1 against the specs:** S5, S7 only.
  - bias softening lowers f_r 2.78 → 2.50 kHz (S1);
  - mismatch gives a 37° bearing error (S4);
  - the sag motion touches the backplate at 100 dB (S6).
- **v2 (proposed), Ritz:** S1–S7 met (spec results table in 1.3).
  - FEA: f_r +3.5 % (S1 ok), ILD ~3 dB lower (S2 ok, **S3 not confirmed**).
- **Spec-check equations** (one display equation is enough, the bearing error):
  - bias: V_b = 50 % of min(V_rock, V_pull-in), with V_pull-in = √(8kg³/27ε₀A) \cite{senturia-mems};
  - readout (constant charge): ΔV = κ·w̄, with κ = V_b·η·w̄/g and η = C0/(C0 + C_par) \cite{beranek-transducers};
  - noise: mechanical-thermal force PSD 4k_BT·c \cite{gabrielson93-noise} plus preamp e_n, referred to input
    pressure in a 1 kHz band;
  - bearing: from D/S = (C1 − C2)/(C1 + C2) ≈ r·sinθ, the error is
    σ_θ ≈ [1/SNR + ε/2r] / cosθ (noise term + mismatch term). With ε = 2 % and r = 0.03 (v1) this gives 37°;
    with r = 0.72 (v2), 1.9°.
- **Not analysed (limitations):**
  - diffraction around the die;
  - sound reaching the back of the plate through the open cavity;
  - 3D leg torsion;
  - stress / curl;
  - temperature drift of f_r.
- **Electrostatics (your point from Miles *et al.* \cite{miles09-optical}):** with capacitive sensing the bias voltage
  attracts the membrane, which reduces sensitivity (one reason they chose optical readout).
  - Say what *was* modelled, so the report doesn't contradict itself: Ritz / spec_check include lumped electrostatic
    spring softening (f_r −13 %) and a pull-in margin (bias = 50 % of min(V_rock, V_pull-in)); the 2-DOF hand calc
    and the FEA have none.
  - Not modelled: the static pull of the plate toward the backplate under bias (parallel-plate estimate ~4 % of the
    gap for v1, ~1.5 % for v2; uneven along the sagging pivot line, so a smaller gap and S6 margin), the sensitivity
    loss it causes, fringing fields, SiN charging, a coupled electromechanical FEA.
  - **Electromagnetic effects not considered:** EMI pickup, parasitic coupling and crosstalk between the C1 / C2 traces.
  - Leave as further scope (Sec. 6).

## 6. Conclusion (~90 words)
- **Designed:** an *Ormia*-inspired rocking-plate capacitive mic (v1 drawn, 2.6 mm die, 8 masks) for
  alarm-direction sensing.
- **Loop:**
  - 2-DOF promised 11.1 dB;
  - FEA found the plate sag (0.8 dB);
  - Ritz explained it and sized v2, meeting all seven specs in Ritz;
  - FEA confirmed the sag fix (in-phase 4.3 → 9.9 kHz).
- **Lesson:** stiffness along the pivot line (f_sag ∝ t/W²), not the springs, controls the fly effect. Each model's
  blind spot set up the next.
- **Next:**
  - 3D solid FEA of the near-square legs;
  - widen the band (S3);
  - redraw the layout for v2;
  - fabricate and measure.
- **Further scope:** a coupled electrostatic–mechanical model (bias attraction and the sensitivity it costs
  \cite{miles09-optical}); electromagnetic effects (EMI, C1/C2 crosstalk) → shielding and trace layout.

## AI use (~40 words; required)
- Tool: Claude (Anthropic).
- Used for:
  - the KLayout script and `params.py`;
  - the hand-calc, spec-check, Rayleigh–Ritz and FEA scripts and figures, and the STEP geometry;
  - slide figures;
  - the LaTeX template, the section split and the TikZ figures;
  - the photo scale bar;
  - finding references.
- You checked the results and wrote all the text.

---

## Fabrication references (in `refs.tex` as commented candidates since Step 4)
- franssila-microfab: S. Franssila, *Introduction to Microfabrication*, 2nd ed., Wiley (2010), DOI 10.1002/9781119990413.
- koester01-mumps: D. A. Koester *et al.*, *MUMPs Design Handbook*, rev. 7.0, Cronos (2001), course copy at
  lwlin.me.berkeley.edu/me119/mumps-rule.pdf (POLY1: PSG hard mask, poly etched by RIE). Replaces the PolyMUMPs
  rev. 13 idea (not found online).
- hwang97-notching: G. S. Hwang, K. P. Giapis, *J. Vac. Sci. Technol. B* 15, 70 (1997), DOI 10.1116/1.589258.
**Still to check before submitting:**
- the 3.1 kHz tone and 85 dBA (bruck07-alarmtone, ul217-loudness);
- the human ILD (~20 dB);
- the 2° figure;
- the assumptions: e_n (30 nV/√Hz), C_par (0.5 pF), 2 % mismatch;
- the CHECK flags in `refs.tex`;
- the "~5–10:1" Bosch threshold and the selectivity values (from patents, vendor-reported).
