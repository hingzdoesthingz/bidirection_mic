"""
hand_calcs.py: simple 2-DOF model of the Ormia-inspired rocking-plate microphone,
and its directivity (polar) plot.

AI-assisted (Claude), per course AI policy.

THE MODEL (Miles et al. 1995; Robert, Miles & Hoy 1996)
The plate is two rigid wings joined at a pivot (the two torsion legs). Each wing tip
acts as one mass that moves out of plane:  x1 = right wing tip,  x2 = left wing tip.

    M x'' + C x' + K x = f

    M = [[m, 0],     K = [[k1 + k3, k3     ],     C = [[c1 + c3, c3     ],
         [0, m]]          [k3,      k1 + k3]]          [c3,      c1 + c3]]

The plate has two natural motions (modes):
    rocking   (x1 = -x2): stiffness k1,          damping c1
    in-phase  (x1 = +x2): stiffness k1 + 2*k3,   damping c1 + 2*c3
So we work out the rocking and in-phase stiffness from the beams, then get k1 and k3.

Assumptions
  * the wings are rigid plates
  * springs come only from bending or twisting of simple rectangular beams
  * damping comes only from air (squeeze film under the perforated backplate)
  * open back (no sealed back cavity), so c3 = 0
All dimensions come from params.py (in um) and are converted to metres here.
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import params

UM = 1e-6          # um -> m
p = params.get()

# ----------------------------------------------------------------------------
# 1. Geometry and material (SI units)
# ----------------------------------------------------------------------------
E = p.E_POLY                     # Young's modulus (Pa)
G = E / (2 * (1 + p.NU_POLY))    # shear modulus (Pa)
t = p.T_POLY1 * UM               # plate and beam thickness (m)
W = p.W_PLATE * UM               # plate width (m)
s = p.S_ARM * UM                 # pivot -> wing tip (m)
A = W * s                        # area of one wing (m^2)

# ----------------------------------------------------------------------------
# 2. Mass
# A rigid wing rotating about the pivot has moment of inertia I = rho*t*W*s^3/3.
# The equivalent mass sitting at the tip is m = I / s^2.
# ----------------------------------------------------------------------------
m = p.RHO_POLY * t * W * s / 3


# ----------------------------------------------------------------------------
# 3. Springs (simple beams only)
# ----------------------------------------------------------------------------
def k_bend(w_um, L_um):
    """Bending stiffness of a fixed-guided beam (Senturia): k = E*w*t^3 / L^3  (N/m)."""
    w, L = w_um * UM, L_um * UM
    return E * w * t**3 / L**3


def k_twist(w_um, L_um):
    """Twisting stiffness of a rectangular beam (Roark): k = G*J / L  (N*m/rad),
    with J = a*b^3*(1/3 - 0.21*(b/a)*(1 - b^4/(12*a^4))), a = longer side, b = shorter side."""
    a, b = max(w_um, p.T_POLY1) * UM, min(w_um, p.T_POLY1) * UM
    J = a * b**3 * (1 / 3 - 0.21 * (b / a) * (1 - b**4 / (12 * a**4)))
    return G * J / (L_um * UM)


# Folded spring at each wing tip: on each side, arm 1 and arm 2 in series;
# the two halves of the spring (either side of the tether) in parallel.
k_side = 1 / (1 / k_bend(p.SPR_BEAM, p.L_ARM1) + 1 / k_bend(p.SPR_BEAM, p.L_ARM2))
k_tip = 2 * k_side

# The two pivot legs: they twist when the plate rocks, and bend when it moves up.
kth_legs = 2 * k_twist(p.LEG_W, p.L_LEG)     # N*m/rad
kz_legs = 2 * k_bend(p.LEG_W, p.L_LEG)       # N/m

# Each half-plate bending like a cantilever from the pivot: k = 3*E*I/L^3.
k_plate = 3 * E * (W * t**3 / 12) / s**3

# Rocking (x1 = +x, x2 = -x): the plate turns by angle x/s.
#   energy = 2 * (1/2 * k_tip * x^2) + 1/2 * kth_legs * (x/s)^2  =  k_rock * x^2
k_rock = k_tip + kth_legs / (2 * s**2)

# In-phase (x1 = x2 = +x): the plate folds into a V about the pivot. Each wing tip
# pushes with force F: the half-plate bends by F/k_plate and the legs (carrying 2F)
# move up by 2F/kz_legs. Deflections add, so these act in series.
k_V = 1 / (1 / k_plate + 2 / kz_legs)
k_inph = k_tip + k_V

# Miles springs: rocking stiffness = k1, in-phase stiffness = k1 + 2*k3
k1 = k_rock
k3 = (k_inph - k_rock) / 2

# ----------------------------------------------------------------------------
# 4. Air damping: squeeze film through the backplate holes
#    (Skvor model, as given in Bao & Yang 2007)
# ----------------------------------------------------------------------------
holes, *_ = params.hole_grid(p)
N = sum(1 for (x, y) in holes if y > 0)      # holes over one wing
r0 = p.BP_HOLE_D / 2 * UM                    # hole radius (m)
h = p.T_OX2 * UM                             # air gap (m)
mu = p.MU_AIR                                # air viscosity (Pa*s)
Ar = N * np.pi * r0**2 / A                   # fraction of the wing area that is holes
B = Ar / 2 - Ar**2 / 8 - np.log(Ar) / 4 - 3 / 8
R_gap = 12 * mu * A**2 * B / (N * np.pi * h**3)                 # air squeezed sideways to the holes
R_hole = 8 * mu * (p.T_SIN * UM) * A**2 / (N * np.pi * r0**4)   # air pushed through the holes
c_wing = R_gap + R_hole                      # N*s/m if the whole wing moved up evenly

# The wing rotates, so a point at distance y from the pivot moves at v_tip*y/s.
# Averaging (y/s)^2 over the wing gives 1/3, so referred to the tip:
c1 = c_wing / 3
c3 = 0.0                                     # open back: no extra in-phase damping


# ----------------------------------------------------------------------------
# 5. Natural frequencies and damping ratios
# ----------------------------------------------------------------------------
def modes(m, k1, k3, c1, c3):
    """Return f_rock, f_inph (Hz) and zeta_rock, zeta_inph."""
    w_r = np.sqrt(k1 / m)
    w_t = np.sqrt((k1 + 2 * k3) / m)
    return (w_r / (2 * np.pi), w_t / (2 * np.pi),
            c1 / (2 * m * w_r), (c1 + 2 * c3) / (2 * m * w_t))


f_r, f_t, z_r, z_t = modes(m, k1, k3, c1, c3)

# Sanity check: put in the fly's numbers (Robert, Miles & Hoy 1996, appendix);
# the paper gives f_rock = 7114 Hz and f_inph = 31035 Hz.
fly_fr, fly_ft, _, _ = modes(2.88e-10, 0.576, 5.18, 1.15e-5, 2.88e-5)


# ----------------------------------------------------------------------------
# 6. Response to a sound wave from angle theta
# ----------------------------------------------------------------------------
def response(f, theta_deg, k3=k3, c1=c1, P=1.0):
    """Tip displacements x1, x2 (complex, metres) for a 1 Pa plane wave.
    k3 and c1 default to the design values; section 9 passes other values for what-if cases.

    theta = 0   : sound hits the plate face-on (both wings at the same time)
    theta = +90 : sound comes from the right, travels along the plate and reaches the right wing first
    The wing centres are s apart, so the left wing hears the sound later by
    tau = s*sin(theta)/c.
    Force on one wing is P*A, acting at its middle (s/2 from the pivot). Its moment
    P*A*s/2 is the same as a force P*A/2 at the tip.
    """
    w = 2 * np.pi * f
    tau = s * np.sin(np.radians(theta_deg)) / p.C_AIR
    F = P * A / 2
    f1 = F * np.exp(+1j * w * tau / 2)      # right wing: hears it tau/2 early
    f2 = F * np.exp(-1j * w * tau / 2)      # left wing: hears it tau/2 late
    M = np.array([[m, 0], [0, m]])
    K = np.array([[k1 + k3, k3], [k3, k1 + k3]])
    C = np.array([[c1 + c3, c3], [c3, c1 + c3]])
    Z = K - w**2 * M + 1j * w * C           # same 2x2 matrix for every angle
    x = np.linalg.solve(Z, np.vstack([f1, f2]))
    return x[0], x[1]


# ----------------------------------------------------------------------------
# 7. Print the numbers
# ----------------------------------------------------------------------------
print("Mass at the tip          m        = %.3g kg" % m)
print("Tip spring (2 sides)     k_tip    = %.3g N/m" % k_tip)
print("Leg twist (at the tip)   kth/2s^2 = %.3g N/m" % (kth_legs / (2 * s**2)))
print("Plate bending            k_plate  = %.3g N/m" % k_plate)
print("Leg bending              kz_legs  = %.3g N/m" % kz_legs)
print("Miles springs            k1 = %.3g N/m,  k3 = %.3g N/m" % (k1, k3))
print("Air damping              %d holes/wing, R_gap = %.3g, R_hole = %.3g N*s/m" % (N, R_gap, R_hole))
print("Miles dampers            c1 = %.3g N*s/m,  c3 = %g (open back)" % (c1, c3))
print("Rocking mode             f = %.0f Hz, zeta = %.2f" % (f_r, z_r))
print("In-phase mode            f = %.0f Hz, zeta = %.2f" % (f_t, z_t))
print("Fly check                f_rock = %.0f Hz (paper 7114), f_inph = %.0f Hz (paper 31035)"
      % (fly_fr, fly_ft))

# ----------------------------------------------------------------------------
# 8. Polar (directivity) plot: response vs angle, one curve per frequency
# ----------------------------------------------------------------------------
FREQS = [500, 1000, 2000, 5000, 10000]      # Hz
theta = np.linspace(-180, 180, 361)         # deg
colors = plt.cm.Blues(np.linspace(0.45, 1.0, len(FREQS)))

plt.rcParams.update({"font.size": 13})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 8), subplot_kw={"projection": "polar"})
for f, col in zip(FREQS, colors):
    x1, x2 = response(f, theta)
    right_tip = np.abs(x1)            # how much the right wing tip moves
    rock = np.abs(x1 - x2)      # difference between the two tips (the rocking)
    ax1.plot(np.radians(theta), right_tip / right_tip.max(), color=col, lw=2,
             label="%g kHz  (max %.3g nm/Pa)" % (f / 1e3, right_tip.max() * 1e9))
    ax2.plot(np.radians(theta), rock / rock.max(), color=col, lw=2,
             label="%g kHz  (max %.3g nm/Pa)" % (f / 1e3, rock.max() * 1e9))

for ax, title in ((ax1, "Right wing tip  |x1|"), (ax2, "Rocking  |x1 - x2|")):
    ax.set_theta_zero_location("N")         # 0 deg = sound hitting the plate face-on
    ax.set_theta_direction(-1)              # +90 deg (right) = sound from the right-wing side
    ticks = np.arange(-135, 181, 45)
    ax.set_thetagrids(ticks % 360, ["%d°" % v for v in ticks])
    ax.set_rlim(0, 1.05)
    ax.set_title(title + "\n(each curve divided by its own maximum)", pad=20)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.07))

fig.suptitle("Directivity of the wing-tip motion (1 Pa plane wave)", y=1.0)
os.makedirs("figs", exist_ok=True)
fig.savefig(os.path.join("figs", "directivity_polar.png"), dpi=200, bbox_inches="tight")
print("wrote figs/directivity_polar.png")

# ----------------------------------------------------------------------------
# 9. What makes it work like the fly? Right wing alone, three what-if cases
#    (all at the rocking resonance f_r)
#    a) the design as it is
#    b) damping set to the fly's value (zeta_rock = 0.45)
#    c) b) plus a rigid plate: k_plate -> infinity, so the V-fold is resisted
#       only by the legs bending, k_V = kz_legs/2 (a much stiffer hinge)
# ----------------------------------------------------------------------------
c1_fly = 0.45 * 2 * m * (2 * np.pi * f_r)              # c = zeta * 2 m w
k3_rigid = (k_tip + kz_legs / 2 - k_rock) / 2           # same k3 formula, k_V = kz_legs/2
cases = [("design as is (zeta %.2f)" % z_r, k3, c1),
         ("fly damping (zeta 0.45)", k3, c1_fly),
         ("fly damping + rigid plate", k3_rigid, c1_fly)]

fig, ax = plt.subplots(figsize=(8, 9), subplot_kw={"projection": "polar"})
for (name, k3_case, c1_case), col in zip(cases, ["0.6", "#f47230", "#257de0"]):
    x1, x2 = response(f_r, theta, k3=k3_case, c1=c1_case)
    right_tip = np.abs(x1)
    # sound from the right (+90) vs from the left (-90)
    iid = 20 * np.log10(right_tip[theta == 90][0] / right_tip[theta == -90][0])
    ax.plot(np.radians(theta), right_tip / right_tip.max(), color=col, lw=2.5,
            label="%s:  k3/k1 = %.2g,  +90° vs -90° = %.1f dB" % (name, k3_case / k1, iid))
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
ax.set_thetagrids(ticks % 360, ["%d°" % v for v in ticks])
ax.set_rlim(0, 1.05)
ax.set_title("Right wing tip |x1| at f_r = %.2f kHz\n(each curve divided by its own maximum)"
             % (f_r / 1e3), pad=20)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.07))
fig.savefig(os.path.join("figs", "fly_effect_polar.png"), dpi=200, bbox_inches="tight")
print("wrote figs/fly_effect_polar.png")
