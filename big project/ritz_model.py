"""
ritz_model.py: Rayleigh-Ritz model of the released plate (rocking plus plate bending).

AI-assisted (Claude), per course AI policy. Ballpark design tool; checked against the
hand calc and the FEA below.

WHY
  The 2-DOF hand calc (hand_calcs.py) treats each wing as rigid and the pivot line as rigid.
  FEA showed the plate sags ALONG the pivot line, between the two legs: the in-phase mode is
  4.29 kHz, not 12.8 kHz, and the near/far level difference (ILD) drops from 11.1 to 0.8 dB.
  This model gives the plate that freedom, with a handful of assumed shapes.

METHOD  (Rayleigh-Ritz: Rao, Mechanical Vibrations; plate energy: Timoshenko & Woinowsky-Krieger)
  Coordinates: xi along the pivot line (legs at xi = +-W/2), eta across it (wing tips at eta = +-s).
  Deflection   w(xi, eta, t) = sum_i a_i(t) * phi_i(xi, eta)
  Shapes phi_i = g(xi) * h(eta), with psi(u) = u^2 (3 - u) / 2 (a cantilever's shape under a tip load):
    rocking (odd in eta):  eta/s,   cos(pi xi/W) * eta/s
    in-phase (even in eta): 1 (legs lift),  psi(|eta|/s) (wings fold),  cos(pi xi/W) (sag),
                            cos(pi xi/W) * psi(|eta|/s)
  Sound travelling across the wings loads the plate evenly in xi, so shapes odd in xi
  (plate twist, pitch) are not excited and are left out.
  Energies give the matrices (all integrals done numerically on a Gauss grid):
    plate    K_ij = D * int[ lap(phi_i) lap(phi_j)
                             - (1-nu)(phi_i,xx phi_j,yy + phi_i,yy phi_j,xx - 2 phi_i,xy phi_j,xy) ] dA
    tip springs  K_ij += k_tip * phi_i * phi_j  at (0, +-s)
    legs     cantilever beam on (deflection, slope): EI/L^3 [[12, -6L], [-6L, 4L^2]]  (Senturia)
             plus torsion GJ/L on the twist dw/deta  (Roark)
    mass     M_ij = rho t int phi_i phi_j dA
    damping  C_ij = b int phi_i phi_j dA, b = squeeze-film resistance per area (Skvor, Bao & Yang)
    sound    F_i  = int P exp(+j k eta sin(theta)) phi_i dA   (front face, as in the hand calc)
    bias     K_ij -= (eps0 V^2 / g^3) * (electrode fill) * int_electrodes phi_i phi_j dA
  Solve: modes from det(K - w^2 M) = 0; response from (K - w^2 M + j w C) a = F.
  Readout as spec_check.py: each electrode reads its average deflection; D = (C1-C2)/2, S = (C1+C2)/2.
  Noise: thermal generalized forces with spectral density 4 k_B T C (fluctuation-dissipation,
  Gabrielson 1993), plus amplifier noise.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh

import params
from spec_check import SPEC, ASSUME, UM, KB, EPS0

N_GAUSS = 40
ODD = [0, 1]            # indices of the rocking (odd in eta) shapes
EVEN = [2, 3, 4, 5]     # indices of the in-phase (even in eta) shapes


# ----------------------------------------------------------------------------
# Shapes: each returns value and derivatives (w, w_xi, w_eta, w_xixi, w_etaeta, w_xieta)
# ----------------------------------------------------------------------------
def g_funcs(xi, W):
    """g(xi) and its first two derivatives: 1 and cos(pi xi / W)."""
    k = np.pi / W
    one = (np.ones_like(xi), np.zeros_like(xi), np.zeros_like(xi))
    cos = (np.cos(k * xi), -k * np.sin(k * xi), -k**2 * np.cos(k * xi))
    return one, cos


def h_funcs(eta, s):
    """h(eta) and its first two derivatives: eta/s, psi(|eta|/s) and 1."""
    u = np.abs(eta) / s
    lin = (eta / s, np.ones_like(eta) / s, np.zeros_like(eta))
    psi = (u**2 * (3 - u) / 2, np.sign(eta) * 1.5 * u * (2 - u) / s, 3 * (1 - u) / s**2)
    one = (np.ones_like(eta), np.zeros_like(eta), np.zeros_like(eta))
    return lin, psi, one


def shapes(xi, eta, W, s):
    """List of 6 shapes, each a tuple (w, w_xi, w_eta, w_xixi, w_etaeta, w_xieta)."""
    (g1, g2), (hl, hp, h1) = g_funcs(xi, W), h_funcs(eta, s)
    out = []
    for g, h in [(g1, hl), (g2, hl), (g1, h1), (g1, hp), (g2, h1), (g2, hp)]:
        out.append((g[0] * h[0], g[1] * h[0], g[0] * h[1], g[2] * h[0], g[0] * h[2], g[1] * h[1]))
    return out


def grid(a, b, c, d, n=N_GAUSS):
    """Gauss points and weights on the rectangle [a,b] x [c,d]."""
    x, wx = leggauss(n)
    X = (a + b) / 2 + (b - a) / 2 * x
    Y = (c + d) / 2 + (d - c) / 2 * x
    XI, ETA = np.meshgrid(X, Y, indexing="ij")
    return XI, ETA, np.outer(wx * (b - a) / 2, wx * (d - c) / 2)


def integrate(f, W, s, region):
    """Integral of f(xi, eta) over the given rectangles (split at eta = 0: |eta| has a kink)."""
    return sum((f(XI, ETA) * Wt).sum() for XI, ETA, Wt in (grid(*r) for r in region))


# ----------------------------------------------------------------------------
# Build the model
# ----------------------------------------------------------------------------
def build(strips="beam", **over):
    """Matrices and readout vectors for one design. over = params.py overrides (um).
    strips="beam": legs and spring beams as beams (EI = Ewt^3/12, Roark torsion J; correct for any w/t).
    strips="plate": the values a Kirchhoff plate (the FEA) gives a strip: EI = Dw, J = wt^3/3
    (thin-strip limit, too stiff when w ~ t). Used only to compare like with like against fea_check.py."""
    p = params.get(**over)
    E, nu, rho = p.E_POLY, p.NU_POLY, p.RHO_POLY
    G = E / (2 * (1 + nu))
    t, W, s = p.T_POLY1 * UM, p.W_PLATE * UM, p.L_WING * UM
    D = E * t**3 / (12 * (1 - nu**2))
    plate = [(-W / 2, W / 2, -s, 0), (-W / 2, W / 2, 0, s)]
    n = 6

    # plate stiffness and mass
    K, M = np.zeros((n, n)), np.zeros((n, n))
    for r in plate:
        XI, ETA, Wt = grid(*r)
        S = shapes(XI, ETA, W, s)
        for i in range(n):
            for j in range(n):
                wi, wj = S[i], S[j]
                lap_i, lap_j = wi[3] + wi[4], wj[3] + wj[4]
                integrand = lap_i * lap_j - (1 - nu) * (wi[3] * wj[4] + wi[4] * wj[3] - 2 * wi[5] * wj[5])
                K[i, j] += D * (integrand * Wt).sum()
                M[i, j] += rho * t * (wi[0] * wj[0] * Wt).sum()

    # point values of the shapes
    def at(xi, eta):
        S = shapes(np.array(xi), np.array(eta), W, s)
        return np.array([[float(c) for c in sh] for sh in S])   # rows = shapes

    # tip springs (same k_tip as hand_calcs.py), at the middle of each wing tip
    Ep = E / (1 - nu**2) if strips == "plate" else E            # plate strip is stiffer by 1/(1-nu^2)
    def k_bend(w, L):
        return Ep * (w * UM) * t**3 / (L * UM) ** 3
    k_tip = 2 / (1 / k_bend(p.SPR_BEAM, p.L_ARM1) + 1 / k_bend(p.SPR_BEAM, p.L_ARM2))
    for eta0 in (s, -s):
        v = at(0.0, eta0)[:, 0]
        K += k_tip * np.outer(v, v)

    # legs: cantilever beam (deflection, slope) + torsion, at (+-W/2, 0)
    L = p.L_LEG * UM
    EI = Ep * (p.LEG_W * UM) * t**3 / 12
    Kb = EI / L**3 * np.array([[12, -6 * L], [-6 * L, 4 * L**2]])
    a_, b_ = max(p.LEG_W * UM, t), min(p.LEG_W * UM, t)
    if strips == "plate":
        GJ_L = G * (p.LEG_W * UM) * t**3 / 3 / L
    else:
        GJ_L = G * a_ * b_**3 * (1 / 3 - 0.21 * (b_ / a_) * (1 - b_**4 / (12 * a_**4))) / L
    for xi0, sgn in ((W / 2, -1.0), (-W / 2, 1.0)):            # slope along the leg, away from its anchor
        S0 = at(xi0, 0.0)
        q = np.column_stack([S0[:, 0], sgn * S0[:, 1]])        # (deflection, slope) per shape
        K += q @ Kb @ q.T
        K += GJ_L * np.outer(S0[:, 2], S0[:, 2])               # twist = dw/deta

    # squeeze-film damping per unit area (same Skvor numbers as hand_calcs.py)
    holes, *_ = params.hole_grid(p)
    Nh = sum(1 for (x, y) in holes if y > 0)
    A = W * s
    r0, h = p.BP_HOLE_D / 2 * UM, p.T_OX2 * UM
    Ar = Nh * np.pi * r0**2 / A
    B = Ar / 2 - Ar**2 / 8 - np.log(Ar) / 4 - 3 / 8
    c_wing = 12 * p.MU_AIR * A**2 * B / (Nh * np.pi * h**3) + 8 * p.MU_AIR * (p.T_SIN * UM) * A**2 / (Nh * np.pi * r0**4)
    C = (c_wing / A) / (rho * t) * M                           # b * int phi_i phi_j dA

    # electrodes (C1 over eta > 0, C2 over eta < 0)
    y1, y2 = p.BP_GAP / 2 * UM, (p.L_WING - p.ELEC_INSET) * UM
    x_el = (W / 2 - p.ELEC_INSET * UM)
    A_gross = 2 * x_el * (y2 - y1)
    A_el = (p.A_ELEC_GROSS - Nh * np.pi * (p.BP_HOLE_D / 2 + p.ELEC_HOLE_CLR) ** 2) * UM**2
    fill = A_el / A_gross
    g = (p.T_OX2 + p.T_SIN / p.EPS_R_SIN) * UM
    e1, e2, Ke1 = np.zeros(n), np.zeros(n), np.zeros((n, n))
    for sign, e in ((1, e1), (-1, e2)):
        XI, ETA, Wt = grid(-x_el, x_el, min(sign * y1, sign * y2), max(sign * y1, sign * y2))
        S = shapes(XI, ETA, W, s)
        for i in range(n):
            e[i] = (S[i][0] * Wt).sum() / A_gross
            for j in range(n):
                Ke1[i, j] += EPS0 * fill / g**3 * (S[i][0] * S[j][0] * Wt).sum()
    C0 = EPS0 * A_el / g

    return dict(p=p, K=K, M=M, C=C, Ke1=Ke1, e1=e1, e2=e2, g=g, C0=C0, W=W, s=s, A=A,
                eta_c=C0 / (C0 + ASSUME["C_par"]), m_tip=rho * t * W * s / 3, k_tip=k_tip, at=at)


def modes(K, M, idx):
    """Natural frequencies (Hz) of the shapes in idx."""
    lam = eigh(K[np.ix_(idx, idx)], M[np.ix_(idx, idx)], eigvals_only=True)
    return np.sqrt(np.abs(lam)) / (2 * np.pi)


def bias(d):
    """Bias = 50 % of the lowest instability voltage; returns operating stiffness matrix."""
    def v_lin(idx):                       # K a = V^2 Ke1 a: smallest V that makes K - V^2 Ke1 singular
        lam = eigh(d["Ke1"][np.ix_(idx, idx)], d["K"][np.ix_(idx, idx)], eigvals_only=True)
        return 1 / np.sqrt(lam.max())
    V_rock = v_lin(ODD)
    V_pi = np.sqrt(8 / 27) * v_lin(EVEN)  # parallel-plate pull-in of the in-phase motion
    V_b = ASSUME["bias_frac"] * min(V_rock, V_pi)
    d.update(V_rock=V_rock, V_pi=V_pi, V_b=V_b, Kop=d["K"] - V_b**2 * d["Ke1"],
             kappa=V_b * d["eta_c"] / d["g"])
    d["f_r"] = modes(d["Kop"], d["M"], ODD)[0]
    d["f_t"] = modes(d["Kop"], d["M"], EVEN)[0]
    return d


def respond(d, f, theta_deg, P=1.0, K=None):
    """Shape amplitudes a (complex) for a plane wave of P Pa from theta (deg)."""
    K = d["Kop"] if K is None else K
    w = 2 * np.pi * f
    kx = w / d["p"].C_AIR * np.sin(np.radians(theta_deg))
    F = np.zeros(6, complex)
    for r in [(-d["W"] / 2, d["W"] / 2, -d["s"], 0), (-d["W"] / 2, d["W"] / 2, 0, d["s"])]:
        XI, ETA, Wt = grid(*r)
        S = shapes(XI, ETA, d["W"], d["s"])
        load = P * np.exp(1j * kx * ETA) * Wt
        F += np.array([(sh[0] * load).sum() for sh in S])
    Z = K - w**2 * d["M"] + 1j * w * d["C"]
    return np.linalg.solve(Z, F), Z


def ild(d, f, K=None):
    """Near/far level difference (dB) of the electrode-average deflections, sound from 90 deg."""
    a, _ = respond(d, f, 90.0, K=K)
    return 20 * np.log10(abs(d["e1"] @ a) / abs(d["e2"] @ a))


def noise_D_S(d, f, Z):
    """Noise spectral densities (V^2/Hz) of D and S: thermal (4 kB T C) + amplifier."""
    out = []
    for vec in ((d["e1"] - d["e2"]) / 2, (d["e1"] + d["e2"]) / 2):
        u = np.linalg.solve(Z.T, vec)                     # vec^T Z^-1
        th = 4 * KB * d["p"].T_AIR * np.real(u @ d["C"] @ np.conj(u)) * d["kappa"] ** 2
        out.append(th + ASSUME["e_n"] ** 2 / 2)
    return out


def bearing_error(d, f, theta_deg):
    """1-sigma bearing error (deg) = noise term and C1/C2 mismatch term, as in spec_check.py."""
    P = 20e-6 * 10 ** (SPEC["spl"] / 20)
    a, Z = respond(d, f, 90.0, P=P)
    Dv = d["kappa"] * ((d["e1"] - d["e2"]) / 2) @ a
    Sv = d["kappa"] * ((d["e1"] + d["e2"]) / 2) @ a
    SD, _ = noise_D_S(d, f, Z)
    snr = abs(Dv) / np.sqrt(SD / SPEC["T_obs"])
    r = abs(Dv / Sv)
    c = np.cos(np.radians(theta_deg))
    e_n, e_m = 1 / (snr * c), ASSUME["mismatch"] / 2 / (r * c)
    return np.degrees(np.hypot(e_n, e_m)), np.degrees(e_n), np.degrees(e_m), r


def pressure_noise(d):
    """Noise of S in a 1 kHz band around f_r, as dB SPL."""
    fs = np.linspace(d["f_r"] - 500, d["f_r"] + 500, 101)
    Sp = []
    for f in fs:
        a, Z = respond(d, f, 0.0)
        _, SS = noise_D_S(d, f, Z)
        Sp.append(SS / abs(d["kappa"] * ((d["e1"] + d["e2"]) / 2) @ a) ** 2)
    return 20 * np.log10(np.sqrt(np.trapezoid(Sp, fs)) / 20e-6)


def check(d):
    """Specs S1-S7 (same definitions as spec_check.py), computed with the Ritz model."""
    f0, (fa, fb) = SPEC["f0"], SPEC["band"]
    band = np.linspace(fa, fb, 41)
    ild_band = min(ild(d, f) for f in band)
    err = bearing_error(d, f0, SPEC["theta_max"])[0]
    tips = np.array([d["at"](x, e)[:, 0] for x in np.linspace(-d["W"] / 2, d["W"] / 2, 11)
                     for e in (d["s"], -d["s"])])               # deflection at the wing tips
    x_max = max(np.abs(tips @ respond(d, f, th)[0]).max() for f in band for th in (0.0, 90.0))
    spl_c = 20 * np.log10(d["p"].T_OX2 * UM / 3 / x_max / 20e-6)
    pn = pressure_noise(d)
    die = 2 * max(d["p"].FX, d["p"].FY)
    i_r = ild(d, d["f_r"])
    return [("S1 f_r at bias (kHz)", d["f_r"] / 1e3, abs(d["f_r"] / f0 - 1) <= SPEC["f_tol"]),
            ("S2 ILD at f_r (dB)", i_r, i_r >= SPEC["ild_peak"]),
            ("S3 min ILD in band (dB)", ild_band, ild_band >= SPEC["ild_band"]),
            ("S4 bearing err at 60 deg", err, err <= SPEC["err_max"]),
            ("S5 pressure noise (dB SPL)", pn, pn <= SPEC["ein_max"]),
            ("S6 SPL at contact (dB)", spl_c, spl_c >= SPEC["spl_max"]),
            ("S7 die side (um)", die, die <= SPEC["die_max"])]


def design(**over):
    return bias(build(**over))


def retune(**over):
    """Leg width that puts f_r (at bias) on f0. Returns the design, or None if out of range."""
    lo, hi = 2.0, 30.0                                        # um: lithography / release limits
    if design(LEG_W=hi, **over)["f_r"] < SPEC["f0"] or design(LEG_W=lo, **over)["f_r"] > SPEC["f0"]:
        return None
    for _ in range(40):
        w = (lo + hi) / 2
        if design(LEG_W=w, **over)["f_r"] > SPEC["f0"]:
            hi = w
        else:
            lo = w
    return design(LEG_W=w, **over)


# ----------------------------------------------------------------------------
# Run
# ----------------------------------------------------------------------------
if __name__ == "__main__":
    # --- checks (vacuum, no bias) ---
    d = build()
    fr, ft = modes(d["K"], d["M"], ODD), modes(d["K"], d["M"], EVEN)
    print("Ritz, current design (v1), vacuum, no bias")
    print("  rocking  %.2f kHz   (hand calc 2.81, FEA 2.69)" % (fr[0] / 1e3))
    print("  in-phase %.2f kHz   (hand calc 12.78, FEA 4.29);  k3/k1 = %.2f (hand calc 9.9, FEA 0.77)"
          % (ft[0] / 1e3, ((ft[0] / fr[0]) ** 2 - 1) / 2))
    print("  higher even modes: %s kHz" % ", ".join("%.1f" % (x / 1e3) for x in ft[1:]))
    rigid = [0, 2, 3]                         # drop the sag shapes: rigid along the pivot line
    print("  sag shapes removed: rocking %.2f kHz, in-phase %.2f kHz (hand calc 2.81 / 12.78)"
          % (modes(d["K"], d["M"], [0])[0] / 1e3, modes(d["K"], d["M"], [2, 3])[0] / 1e3))
    d = bias(d)
    print("  in air, at bias %.1f V: f_r %.2f kHz, ILD at f_r %.2f dB (FEA in air, 0 V: 0.8 dB);"
          " ILD with no bias %.2f dB" % (d["V_b"], d["f_r"] / 1e3, ild(d, d["f_r"]),
                                         ild(d, modes(d["K"], d["M"], ODD)[0], K=d["K"])))

    # --- sweep: plate thickness t and span W, legs retuned to f_r = f0 at bias ---
    print("\nSweep (legs retuned so f_r = %.1f kHz at bias).  Specs: S2 ILD@f_r >= %g dB, "
          "S3 ILD >= %g dB over %g-%g kHz, S4 bearing <= %g deg"
          % (SPEC["f0"] / 1e3, SPEC["ild_peak"], SPEC["ild_band"], SPEC["band"][0] / 1e3,
             SPEC["band"][1] / 1e3, SPEC["err_max"]))
    print("%5s %6s %7s %7s %6s %7s %7s %7s %6s %6s  %s" % ("t um", "W um", "LEG_W", "f_t kHz", "zeta",
          "ILD@fr", "ILDband", "err deg", "r", "SPLc", "specs met"))
    results = []
    for t in (3.0, 4.0, 5.0, 6.0):
        for W in (1500.0, 1250.0, 1000.0):
            dd = retune(T_POLY1=t, W_PLATE=W)
            if dd is None:
                print("%5.0f %6.0f   legs out of range" % (t, W)); continue
            rows = check(dd)
            zeta = dd["C"][0, 0] / (2 * np.sqrt(dd["Kop"][0, 0] * dd["M"][0, 0]))
            r = bearing_error(dd, SPEC["f0"], 0.0)[3]
            met = "".join(str(i + 1) for i, row in enumerate(rows) if row[2])
            print("%5.0f %6.0f %7.1f %7.2f %6.2f %7.1f %7.1f %7.1f %6.2f %6.0f  S%s"
                  % (t, W, dd["p"].LEG_W, dd["f_t"] / 1e3, zeta, rows[1][1], rows[2][1], rows[3][1],
                     r, rows[5][1], ",".join(met)))
            results.append((t, W, dd, rows))
