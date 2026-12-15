"""
spec_check.py: ballpark check of the rocking-plate design against the specs of one
application: an ALARM-DIRECTION SENSOR for sound-awareness wearables
(tells a deaf or hard-of-hearing user which way a beeping smoke/CO alarm is).

AI-assisted (Claude), per course AI policy. Ballpark only: every model below is a
textbook one-liner, and the assumptions are listed in ASSUME. Recheck before use.

STEPS
  1. 2-DOF Miles model from params.py, with the same formulas as hand_calcs.py.
  2. NEW  plate sag: FEA put the in-phase mode at 4.29 kHz, not 12.8 kHz, because the
     plate sags between the two legs. Model: the plate is a simply supported beam of
     span W between the legs; its flexibility is added to the hand-calc one (Dunkerley).
  3. NEW  readout: bias limited by electrostatic softening, sensitivity (constant charge),
     thermal noise of the air damping plus amplifier noise.
  4. NEW  bearing error: angle from the ratio D/S of the direction signal D = (C1-C2)/2
     and pressure signal S = (C1+C2)/2. Error = noise term + C1/C2 mismatch term.
  5. Check every spec for the current design and a few retuned designs.
"""
import numpy as np

import params

UM, KB, EPS0 = 1e-6, 1.380649e-23, 8.854e-12

# ----------------------------------------------------------------------------
# Specs for the application (draft numbers, change freely)
# ----------------------------------------------------------------------------
SPEC = dict(
    f0=3.1e3,              # Hz, smoke/CO alarm tone (typically 3.1-3.2 kHz)
    f_tol=0.05,            # S1: rocking resonance within +-5 % of f0
    ild_peak=6.0,          # S2: near/far difference (ILD) at f_r, sound from 90 deg, dB
    band=(2.6e3, 3.6e3),   # S3: ILD >= ild_band over this band (3.1 +- 0.5 kHz;
    ild_band=3.0,          #     2.6 kHz is also the 5th harmonic of 520 Hz low-tone alarms)
    spl=60.0,              # S4: tone level at the sensor, dB SPL (alarm 85 dBA at 3 m)
    T_obs=0.1,             #     seconds of tone used for one estimate (a T3 beep is 0.5 s)
    theta_max=60.0,        #     angles covered, deg either side of straight ahead
    err_max=10.0,          #     allowed bearing error, deg
    ein_max=30.0,          # S5: pressure-channel noise in a 1 kHz band around f_r, dB SPL
    spl_max=110.0,         # S6: no backplate contact up to this level (alarm at 0.3 m)
    die_max=3000.0,        # S7: die side, um
)

ASSUME = dict(
    mismatch=0.02,         # C1/C2 gain mismatch, uncalibrated (2 %)
    e_n=30e-9,             # V/sqrt(Hz), amplifier input noise per channel (typical mic ASIC)
    C_par=0.5e-12,         # F, parasitic capacitance at each amplifier input
    bias_frac=0.5,         # bias = 50 % of the lowest instability voltage
)


# ----------------------------------------------------------------------------
# 1-3. Model
# ----------------------------------------------------------------------------
def model(sag=True, bias=True, **over):
    """All model numbers for one design. over = params.py overrides (um)."""
    p = params.get(**over)
    E, rho = p.E_POLY, p.RHO_POLY
    G = E / (2 * (1 + p.NU_POLY))
    t, W, s = p.T_POLY1 * UM, p.W_PLATE * UM, p.S_ARM * UM
    A = W * s                                       # one wing (m^2)
    m = rho * t * W * s / 3                         # tip mass of a rigid wing

    # --- springs, exactly as hand_calcs.py ---
    def k_bend(w, L):                               # fixed-guided beam
        return E * (w * UM) * t**3 / (L * UM) ** 3

    def k_twist(w, L):                              # rectangular bar in torsion
        a, b = max(w * UM, t), min(w * UM, t)
        J = a * b**3 * (1 / 3 - 0.21 * (b / a) * (1 - b**4 / (12 * a**4)))
        return G * J / (L * UM)

    k_tip = 2 / (1 / k_bend(p.SPR_BEAM, p.L_ARM1) + 1 / k_bend(p.SPR_BEAM, p.L_ARM2))
    k_leg = 2 * k_twist(p.LEG_W, p.L_LEG) / (2 * s**2)   # leg twist referred to the tip
    kz_legs = 2 * k_bend(p.LEG_W, p.L_LEG)
    k_plate = 3 * E * (W * t**3 / 12) / s**3
    k1 = k_tip + k_leg                              # rocking stiffness
    Kt = k_tip + 1 / (1 / k_plate + 2 / kz_legs)    # in-phase stiffness (= k1 + 2 k3)

    # --- NEW: plate sag between the legs (simply supported beam, span W) ---
    f_sag = np.pi / (2 * W**2) * np.sqrt(E * t**2 / (12 * rho))
    if sag:
        Kt = m / (m / Kt + 1 / (2 * np.pi * f_sag) ** 2)   # Dunkerley: 1/w^2 add

    # --- air damping, exactly as hand_calcs.py (Skvor, Bao & Yang 2007) ---
    holes, *_ = params.hole_grid(p)
    N = sum(1 for (x, y) in holes if y > 0)
    r0, h = p.BP_HOLE_D / 2 * UM, p.T_OX2 * UM
    Ar = N * np.pi * r0**2 / A
    B = Ar / 2 - Ar**2 / 8 - np.log(Ar) / 4 - 3 / 8
    R_gap = 12 * p.MU_AIR * A**2 * B / (N * np.pi * h**3)
    R_hole = 8 * p.MU_AIR * (p.T_SIN * UM) * A**2 / (N * np.pi * r0**4)
    c1 = (R_gap + R_hole) / 3                       # c3 = 0 (open back)

    # --- NEW: electrodes and bias ---
    g = (p.T_OX2 + p.T_SIN / p.EPS_R_SIN) * UM      # air gap + SiN (POLY2 sits on the SiN)
    A_el = (p.A_ELEC_GROSS - N * np.pi * (p.BP_HOLE_D / 2 + p.ELEC_HOLE_CLR) ** 2) * UM**2
    y1, y2 = p.BP_GAP / 2, p.L_WING - p.ELEC_INSET  # electrode spans y1..y2 from the pivot
    w_avg = (y1 + y2) / 2 / p.L_WING                # mean gap change / tip motion
    w_es = (y2**3 - y1**3) / (3 * p.L_WING**2 * (y2 - y1))   # weight for (y/s)^2
    C0 = EPS0 * A_el / g
    ke1 = EPS0 * A_el * w_es / g**3                 # electrostatic softening per V^2 (tip)
    V_rock = np.sqrt(k1 / ke1)                      # rocking stiffness reaches zero
    V_pi = np.sqrt(8 / 27 * Kt / ke1)               # in-phase pull-in (parallel plate)
    V_b = ASSUME["bias_frac"] * min(V_rock, V_pi) if bias else 0.0
    ke = ke1 * V_b**2                               # bias softens both modes by ke

    d = dict(p=p, m=m, A=A, s=s, c1=c1, k_tip=k_tip, k_leg=k_leg, k3=(Kt - k1) / 2,
             k1=k1 - ke, Kt=Kt - ke, k1_mech=k1, f_sag=f_sag, g=g, C0=C0, V_b=V_b,
             V_rock=V_rock, V_pi=V_pi, eta=C0 / (C0 + ASSUME["C_par"]), w_avg=w_avg)
    d["f_r"] = np.sqrt(d["k1"] / m) / (2 * np.pi)
    d["f_t"] = np.sqrt(d["Kt"] / m) / (2 * np.pi)
    d["zeta"] = c1 / (2 * np.sqrt(d["k1"] * m))
    d["kappa"] = V_b * d["eta"] * w_avg / g         # volts per metre of tip motion
    d["die"] = 2 * max(p.FX, p.FY)
    return d


def modal(d, f):
    """Tip responses to a 1 Pa wave: rocking and in-phase transfer functions (m/N)."""
    w = 2 * np.pi * f
    Hr = 1 / (d["k1"] - d["m"] * w**2 + 1j * w * d["c1"])
    Ht = 1 / (d["Kt"] - d["m"] * w**2 + 1j * w * d["c1"])
    return w, Hr, Ht


def tips(d, f, theta_deg, P=1.0):
    """x1 (right tip) and x2 (left tip), same convention as hand_calcs.py."""
    w, Hr, Ht = modal(d, f)
    wt2 = w * d["s"] * np.sin(np.radians(theta_deg)) / d["p"].C_AIR / 2   # w*tau/2
    F = P * d["A"] / 2
    qt = F * np.cos(wt2) * Ht                       # in-phase part
    qr = 1j * F * np.sin(wt2) * Hr                  # rocking part
    return qt + qr, qt - qr


def ild(d, f):
    """Near/far level difference (ILD) for sound from 90 deg (dB)."""
    x1, x2 = tips(d, f, 90.0)
    return 20 * np.log10(np.abs(x1) / np.abs(x2))


# ----------------------------------------------------------------------------
# 4. Noise and bearing
# ----------------------------------------------------------------------------
def bearing_error(d, f, theta_deg):
    """1-sigma bearing error (deg): thermal + amplifier noise, plus C1/C2 mismatch."""
    w, Hr, Ht = modal(d, f)
    P = 20e-6 * 10 ** (SPEC["spl"] / 20)
    wt2 = w * d["s"] / d["p"].C_AIR / 2             # w*tau/2 for 90 deg
    S_F = (2 * KB * d["p"].T_AIR * d["c1"]          # thermal force noise of the rocking mode
           + ASSUME["e_n"] ** 2 / 2 / (d["kappa"] * np.abs(Hr)) ** 2)   # amplifier, as a force
    snr90 = P * d["A"] / 2 * np.sin(wt2) / np.sqrt(S_F / SPEC["T_obs"])
    r = np.tan(wt2) * np.abs(Hr / Ht)               # |D/S| for sound from 90 deg
    c = np.cos(np.radians(theta_deg))
    e_noise = 1 / (snr90 * c)
    e_mis = ASSUME["mismatch"] / 2 / (r * c)
    return np.degrees(np.hypot(e_noise, e_mis)), np.degrees(e_noise), np.degrees(e_mis), r


def pressure_noise(d):
    """Noise of S = (C1+C2)/2 in a 1 kHz band around f_r, as dB SPL."""
    f = np.linspace(d["f_r"] - 500, d["f_r"] + 500, 401)
    _, _, Ht = modal(d, f)
    S_x = 2 * KB * d["p"].T_AIR * d["c1"] * np.abs(Ht) ** 2 + ASSUME["e_n"] ** 2 / 2 / d["kappa"] ** 2
    S_p = S_x / (np.abs(Ht) * d["A"] / 2) ** 2      # Pa^2/Hz
    return 20 * np.log10(np.sqrt(np.trapezoid(S_p, f)) / 20e-6)


def check(d):
    """Value of each spec item, and pass/fail."""
    f0, (fa, fb) = SPEC["f0"], SPEC["band"]
    fb_ = np.linspace(fa, fb, 201)
    th = np.linspace(-SPEC["theta_max"], SPEC["theta_max"], 121)
    err = bearing_error(d, f0, th)[0].max()
    x_max = max(np.abs(tips(d, f, a)[0]).max() for f in [fb_] for a in (0.0, 90.0))
    spl_contact = 20 * np.log10(d["p"].T_OX2 * UM / 3 / x_max / 20e-6)
    rows = [
        ("S1 f_r at bias (kHz)", d["f_r"] / 1e3, abs(d["f_r"] / f0 - 1) <= SPEC["f_tol"]),
        ("S2 ILD at f_r (dB)", ild(d, d["f_r"]), ild(d, d["f_r"]) >= SPEC["ild_peak"]),
        ("S3 min ILD in band (dB)", ild(d, fb_).min(), ild(d, fb_).min() >= SPEC["ild_band"]),
        ("S4 bearing err at 60 deg", err, err <= SPEC["err_max"]),
        ("S5 pressure noise (dB SPL)", pressure_noise(d), pressure_noise(d) <= SPEC["ein_max"]),
        ("S6 SPL at contact (dB)", spl_contact, spl_contact >= SPEC["spl_max"]),
        ("S7 die side (um)", d["die"], d["die"] <= SPEC["die_max"]),
    ]
    return rows


def retune(t_um, **over):
    """Change the leg width so that f_r (at bias) = f0, for plate thickness t_um.
    (Tuning by leg length works too, but long legs grow the die and soften leg bending.)"""
    lo, hi = 1.0, 60.0                              # LEG_W search range (um)
    for _ in range(60):                             # bisection: wider legs -> higher f_r
        w = (lo + hi) / 2
        if model(T_POLY1=t_um, LEG_W=w, **over)["f_r"] > SPEC["f0"]:
            hi = w
        else:
            lo = w
    return model(T_POLY1=t_um, LEG_W=w, **over)


# ----------------------------------------------------------------------------
# 5. Run
# ----------------------------------------------------------------------------
if __name__ == "__main__":
    # --- checks against earlier results ---
    d0 = model(sag=False, bias=False)
    print("Check vs hand_calcs.py : k1 %.3f N/m, k3 %.2f N/m, c1 %.2e N s/m, f_r %.0f Hz, "
          "ILD %.1f dB  (hand calc 0.544, 5.36, 1.4e-5, 2810, 11.1)"
          % (d0["k1"], d0["k3"], d0["c1"], d0["f_r"], ild(d0, d0["f_r"])))
    ds = model(sag=True, bias=False)
    print("Check sag model vs FEA : in-phase %.2f kHz (FEA 4.29), k3/k1 %.2f (FEA 0.77), "
          "ILD %.1f dB (FEA in air 0.8);  beam alone %.2f kHz"
          % (ds["f_t"] / 1e3, ds["k3"] / ds["k1"], ild(ds, ds["f_r"]), ds["f_sag"] / 1e3))

    cases = [("now, rigid", model(sag=False)),
             ("now, sag", model()),
             ("t=3 tuned", retune(3.0)),
             ("t=5 tuned", retune(5.0)),
             ("t=6 tuned", retune(6.0))]

    print("\nAssumptions: %s" % ASSUME)
    print("Bias = %.0f %% of instability voltage; '+sag' = plate sag included; "
          "'tuned' = leg width changed to put f_r at %.1f kHz\n"
          % (100 * ASSUME["bias_frac"], SPEC["f0"] / 1e3))
    print("%-28s" % "" + "".join("%13s" % n for n, _ in cases))
    for i, (name, *_ ) in enumerate(check(cases[0][1])):
        line = "%-28s" % name
        for _, d in cases:
            val, ok = check(d)[i][1:]
            line += "%11.3g %s" % (val, "Y" if ok else "n")
        print(line)

    print("\nDesign numbers")
    for key, fmt, scale in [("LEG_W", "%.1f", None), ("k1", "%.3f", 1), ("k3", "%.2f", 1),
                            ("f_t", "%.2f", 1e-3), ("zeta", "%.2f", 1), ("V_b", "%.1f", 1),
                            ("V_rock", "%.1f", 1), ("V_pi", "%.1f", 1), ("C0", "%.2f", 1e12)]:
        line = "%-28s" % (key + {"f_t": " (kHz)", "C0": " (pF)", "V_b": " (V)",
                                 "V_rock": " (V)", "V_pi": " (V)", "k1": " at bias",
                                 "LEG_W": " (um)"}.get(key, ""))
        for _, d in cases:
            v = d["p"].LEG_W if key == "LEG_W" else d[key] * scale
            line += "%13s" % (fmt % v)
        print(line)
    for name, fn in [("r = |D/S| at f0, 90 deg", lambda d: bearing_error(d, SPEC["f0"], 0.0)[3]),
                     ("sensitivity/wing f0 (dBV/Pa)",
                      lambda d: 20 * np.log10(d["kappa"] * np.abs(tips(d, SPEC["f0"], 0.0)[0]))),
                     ("err: noise only (deg, 60)", lambda d: bearing_error(d, SPEC["f0"], 60.0)[1]),
                     ("err: mismatch only (deg, 60)", lambda d: bearing_error(d, SPEC["f0"], 60.0)[2])]:
        print("%-28s" % name + "".join("%13.3g" % fn(d) for _, d in cases))
