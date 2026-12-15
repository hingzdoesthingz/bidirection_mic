"""
params.py: SINGLE SOURCE OF TRUTH for the Ormia-inspired rocking-plate microphone.

Imported by BOTH
  * ormia_mic_layout.py  (KLayout mask layout + cross-sections)
  * hand_calcs.py        (analytical Miles/Robert/Hoy 2-DOF model + figures)

Units
  * geometry and film thicknesses: micrometres (um)   <- layout units
  * material / air / electrical properties: SI
  hand_calcs.py must convert um -> m itself (multiply by 1e-6).

Usage
  import params
  p = params.get()                      # base design
  p = params.get(SPR_BEAM=15, T_POLY1=3) # what-if / parameter sweeps
  centres, nx, ny, x0, y0 = params.hole_grid(p)
Never hard-code a dimension, thickness or property anywhere else.
"""
from types import SimpleNamespace

BASE = dict(
    # ---------------- plate (um) ----------------------------------------------
    W_PLATE=1500.0,      # plate width (x)            [was 1000: wider plate -> stiffer hinge vs tip springs]
    L_WING=500.0,        # [was 1000: shorter wings -> stiffer hinge] each wing length (y) = lever arm s from pivot to tip tether
    SLIT=3.0,            # width of every release slit

    # ---------------- pivot legs: torsion hinges at y = 0 (um) ----------------
    LEG_W=20.0,          # leg width
    LEG_L=100.0,         # leg length beyond the side slit (free length = SLIT + LEG_L)

    # ---------------- folded slit spring at each wing tip (um) ----------------
    SPR_BEAM=10.0,       # width of each spring beam (between slits)  [was 20: softer tip springs]
    SPR_FOLD=40.0,       # width of the end block where beam 1 joins beam 2
    SPR_GAP_IN=40.0,     # tether width plate -> beam 1 (gap in inner slit)
    STEM_W=20.0,         # stem width beam 2 -> frame (gap in outer slit)
    STEM_L=60.0,         # stem length beyond outer slit

    # ---------------- backplate & electrodes (um) -----------------------------
    BP_OVERLAP=80.0,     # SiN extends past the slits onto the frame (posts land here)
    BP_GAP=80.0,         # gap between the two POLY2 electrodes at the pivot line
    ELEC_INSET=10.0,     # electrode inset from plate edge
    BP_HOLE_D=30.0,      # acoustic hole diameter     [was 12: less air damping]
    BP_HOLE_PITCH=40.0,  # acoustic hole pitch (square grid)
    BP_HOLE_KEEP=30.0,   # no holes closer than this to the plate edge
    ELEC_HOLE_CLR=3.0,   # electrode clearance ring around each hole
    POST=20.0,           # backplate post size
    POST_PITCH=100.0,    # post pitch
    POST_CLR=5.0,        # post clearance from released areas
    DIMPLE=6.0,          # anti-stiction dimple size
    DIMPLE_PITCH=200.0,  # dimple pitch

    # ---------------- pads, routing, frame (um) -------------------------------
    PAD=100.0, PAD_SPACE=150.0, TRACE_W=30.0, PAD_P1_CLR=20.0,
    CONTACT_IN=10.0, METAL_IN=5.0,
    FRAME_MARGIN=200.0,
    CAV_MARGIN=0.0,      # back cavity growth beyond outer slit edges

    # ---------------- process film thicknesses (um) ---------------------------
    T_WAFER=500.0,       # real substrate thickness (back-cavity volume)
    T_OX1=1.0,           # isolation / sacrificial oxide 1 (plate-to-substrate)
    T_POLY1=3.0,         # plate + springs + legs (structural poly)  [was 2: lower damping ratio]
    T_OX2=4.0,           # sacrificial oxide 2 = capacitor AIR GAP   [was 3: less air damping]
    T_SIN=1.0,           # SiN backplate (= acoustic hole length)
    T_POLY2=0.5,         # backplate electrode
    T_METAL=0.5,         # Cr/Au pad metal
    UNDERCUT=15.0,       # HF lateral undercut assumed for release

    # ---------------- cross-section drawing only (layout) ---------------------
    T_SUB_DRAW=60.0,     # substrate thickness as drawn in cross-section cells
    Z_EXAG=20.0,         # vertical exaggeration of films in cross-sections
    XSEC_A_X=None,       # cut A-A x position (None = hole column nearest W/4)
    XSEC_B_Y=0.0,        # cut B-B y position (0 = through the legs)

    # ---------------- materials (SI) -------------------------------------------
    E_POLY=160e9,        # Pa, LPCVD poly-Si Young's modulus
    NU_POLY=0.22,        # Poisson ratio
    RHO_POLY=2330.0,     # kg/m^3
    E_SIN=250e9,         # Pa, LPCVD low-stress SiN
    RHO_SIN=3100.0,      # kg/m^3
    EPS_R_SIN=7.5,       # relative permittivity of SiN

    # ---------------- air, ISA sea level (SI) ----------------------------------
    T_AIR=288.15,        # K
    P_AIR=101325.0,      # Pa
    RHO_AIR=1.225,       # kg/m^3
    MU_AIR=1.789e-5,     # Pa s, dynamic viscosity
    C_AIR=340.3,         # m/s, speed of sound
    GAMMA_AIR=1.4,

    # ---------------- operating point / package (SI) ---------------------------
    V_BIAS=1.0,          # V, DC bias on each backplate electrode
    P_TEST=1.0,          # Pa (94 dB SPL) reference excitation
    V_BACK_MM3=None,     # closed back volume in mm^3; None = open back (pressure-gradient)
)


def get(**overrides):
    """Return a namespace with BASE values (+ overrides) and DERIVED geometry (um)."""
    bad = set(overrides) - set(BASE)
    if bad:
        raise KeyError(f"unknown parameter(s): {sorted(bad)}")
    p = SimpleNamespace(**{**BASE, **overrides})

    # ---- derived layout coordinates (um); layout and calcs share these --------
    p.WH = p.W_PLATE / 2                         # plate half-width
    p.YT = p.L_WING                              # plate tip (y of inner slit)
    p.Y0 = p.YT + p.SLIT + p.SPR_BEAM            # middle slit bottom
    p.Y1 = p.Y0 + p.SLIT + p.SPR_BEAM            # outer slit bottom
    p.Y2 = p.Y1 + p.SLIT                         # outer slit top
    p.X_REL = p.WH + p.SLIT + p.LEG_L            # leg ends (anchored)
    p.Y_REL = p.Y2 + p.STEM_L                    # stem ends (anchored)
    p.Y_PAD = p.Y_REL + p.PAD_SPACE + p.PAD / 2  # C1/C2 pad centres (+/-)
    p.X_COM = p.X_REL + p.PAD_SPACE + p.PAD / 2  # COM pad centre x
    p.X_SIN = p.WH + p.SLIT + p.BP_OVERLAP       # SiN half-width
    p.Y_SIN = p.Y_PAD + p.PAD / 2 + 20.0         # SiN half-height
    p.FX = p.X_COM + p.PAD / 2 + p.FRAME_MARGIN  # chip half-width
    p.FY = p.Y_SIN + p.FRAME_MARGIN              # chip half-height

    # ---- derived mechanical lengths (um) used by hand calcs ------------------
    p.S_ARM = p.L_WING                                   # Miles lever arm: pivot -> tip tether
    p.L_ARM1 = p.WH - p.SPR_FOLD - p.SPR_GAP_IN / 2      # beam-1 free arm: tether -> fold block
    p.L_ARM2 = p.WH - p.SPR_FOLD - p.STEM_W / 2          # beam-2 free arm: fold block -> stem
    p.L_TETHER = p.SLIT                                  # tether length (plate -> beam 1)
    p.L_STEM = p.SLIT + p.STEM_L                         # stem length (beam 2 -> frame)
    p.L_LEG = p.SLIT + p.LEG_L                           # torsion leg free length
    p.A_WING = p.W_PLATE * p.L_WING                      # um^2, one wing
    p.A_ELEC_GROSS = (p.W_PLATE - 2 * p.ELEC_INSET) * (p.L_WING - p.ELEC_INSET - p.BP_GAP / 2)
    p.L_SLIT_PERIM = 2 * (2 * p.L_WING) + 2 * p.W_PLATE  # um, slit length around plate (leak path)
    return p


def hole_grid(p):
    """Acoustic-hole centres (um) over the whole plate; identical in layout and calcs.
    Returns (centres, nx, ny, x0, y0)."""
    nx = int((p.W_PLATE - 2 * p.BP_HOLE_KEEP) // p.BP_HOLE_PITCH) + 1
    ny = int((2 * p.L_WING - 2 * p.BP_HOLE_KEEP) // p.BP_HOLE_PITCH) + 1
    x0 = -(nx - 1) * p.BP_HOLE_PITCH / 2
    y0 = -(ny - 1) * p.BP_HOLE_PITCH / 2
    centres = [(x0 + i * p.BP_HOLE_PITCH, y0 + j * p.BP_HOLE_PITCH) for i in range(nx) for j in range(ny)]
    return centres, nx, ny, x0, y0


if __name__ == "__main__":
    p = get()
    c, nx, ny, *_ = hole_grid(p)
    print(f"plate {p.W_PLATE} x {2*p.L_WING} um, holes {len(c)} ({nx} x {ny}), "
          f"arm1 {p.L_ARM1} um, arm2 {p.L_ARM2} um, leg {p.L_LEG} um, chip {2*p.FX:.0f} x {2*p.FY:.0f} um")
