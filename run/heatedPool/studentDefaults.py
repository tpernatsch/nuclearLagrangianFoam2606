"""
studentDefaults.py - suggested answers and fixed settings for setupStudentCase.py.

setupStudentCase.py asks a few questions (geometry, dimensions, cladding, mesh); everything else is set here.
Edit this file to change what is suggested or fixed, or run
    python3 setupStudentCase.py --defaults
to build a case from it directly.  SI units throughout (m, s, K, W, kg) unless the name says otherwise.

Model: steady conjugate heat transfer with chtMultiRegionSimpleFoam (OpenFOAM v2606), laminar natural convection
of an internally heated molten salt in a closed capsule, optionally with the side cladding as a solid region.
"""

# ----------------------------------------------------------------------------- case
GEOMETRY = "A"                 # "A" annulus | "B" cylinder
OUTPUT_DIR = "cases/student"   # relative to this file
CASE_NAME = "{geo}_{dims}_{clad}_{mesh}{bl}_{type}"

# ----------------------------------------------------------------------------- standard dimensions [m]
DIMENSIONS = {
    "A": dict(inner_diameter=5.0e-3, outer_diameter=8.6e-3, height=70.0e-3),   # annulus
    "B": dict(outer_diameter=7.0e-3, height=35.0e-3),                          # cylinder
}
CUSTOM_DIMENSIONS = False      # True: the dimensions below replace the standard ones
CUSTOM = dict(inner_diameter=5.0e-3, outer_diameter=8.6e-3, height=70.0e-3)

# ----------------------------------------------------------------------------- salt (fixed, not asked)
# User data: rho = 5.12 - 7.98e-4 T [g/cm3], mu = 0.307 exp(21138/(R T)) [mPa s], cp = 924 J/kg/K, k = 1.16 W/m/K.
# chtMultiRegionSimpleFoam solves the compressible form, so the density is the full linear law in T
# (icoPolynomial) instead of the Boussinesq approximation; the viscosity is tabulated from the Arrhenius law.
SALT = dict(
    rho_coeffs=(5120.0, -0.798),   # rho = a + b T [kg/m3]
    cp=924.0,                      # [J/kg/K]
    k=1.16,                        # [W/m/K]
    mu0=0.307e-3, Ea=21138.0,      # mu = mu0 exp(Ea/(R T)) [Pa s], Ea [J/mol]
    table_T=(700.0, 1300.0, 31),   # temperature range and points of the mu/k tables [K]
    power=20.0,                    # heat generation per salt mass [W/g]
    T_power=946.15,                # density for the power [K]: q_vol = power x rho(T_power), uniform
)
T_INIT = 946.15                # initial temperature of salt and cladding [K]

# ----------------------------------------------------------------------------- side cladding (Hastelloy N)
MODEL_CLADDING = True          # True: the side cladding is a solid region (no top / bottom cladding)
CLADDING = dict(
    nominal_outer_diameter=17.0e-3,  # A and B: 17 mm OD, where the outer thermocouples sit
    outer_diameter=17.0e-3,          # used when the student types another one
    k_mode="constant",               # "constant" | "table" (k(T), linear between the points, held outside)
    k=22.6,                          # [W/m/K] constant value (~670 C)
    k_table=[(473.15, 13.1), (573.15, 14.4), (673.15, 16.5), (773.15, 18.0), (873.15, 20.3), (973.15, 23.6)],
    generation={"A": 2.0, "B": 2.8},   # heat generated in the cladding [W/g] (0 = none)
    rho=8860.0,                      # [kg/m3]  (needed to turn W/g into W/m3)
    cp=578.0,                        # [J/kg/K] no effect on a steady result (the solver needs a value)
)

# Without the cladding region the salt's outer wall gets the 1D cladding condition of setupCase.py: steady radial
# conduction with generation through a Hastelloy tube from the salt wall to the nominal 17 mm OD, with the
# thermocouple profile on its outer surface (coded Robin condition). Its k(T) is CLADDING k_table.
WALL_1D = dict(generation={"A": 2.0, "B": 2.8}, rho=8860.0)   # [W/g], [kg/m3]

# ----------------------------------------------------------------------------- A inner ring (fixed, not asked)
# The inner Hastelloy ring (ID 2.5 mm, OD = salt ID) is closed inside: its own heat flows into the salt. The inner
# wall is held at the axis thermocouple profile minus the conduction offset through the ring.
RING = dict(inner_diameter=2.5e-3, generation=2.0, rho=8860.0)

# ----------------------------------------------------------------------------- thermocouples [C]
# Steady readings (first plateau).  A: T-1..3 on the axis (inside the inner ring) at top/middle/bottom; T-4..12
# on the cladding outer surface at bottom/middle/top.  B: T-18 bottom, T-19/T-20 middle, T-23 top (outer surface).
TC_READINGS = {"T-1": 711, "T-2": 690, "T-3": 612, "T-4": 554, "T-5": 560, "T-6": 548, "T-7": 572, "T-8": 551,
               "T-9": 571, "T-10": 471, "T-11": 540, "T-12": 570, "T-18": 632, "T-19": 617, "T-20": 618, "T-23": 603}
TC_EXCLUDE = ["T-10"]          # 70-100 K below T-11/T-12 at the same height: cold spot or detached
TC_LAYOUT = {                  # (height fraction, thermocouples averaged), scaled with the capsule height
    "A": dict(axis=[(0.0, ["T-3"]), (0.5, ["T-2"]), (1.0, ["T-1"])],
              outer=[(0.0, ["T-4", "T-5", "T-6"]), (0.5, ["T-7", "T-8", "T-9"]), (1.0, ["T-10", "T-11", "T-12"])]),
    "B": dict(outer=[(0.0, ["T-18"]), (0.5, ["T-19", "T-20"]), (1.0, ["T-23"])]),
}
TC_PROFILE = "clamped_top"     # spline through the readings: "clamped_top" (dT/dz = 0 at the top) | "natural" | "pchip"

# ----------------------------------------------------------------------------- mesh
MESH_TYPE = "wedge"            # "wedge" (axisymmetric, 5 deg, one cell around) | "3D"
WEDGE_ANGLE = 5.0              # [deg] (not asked)
MESH_LEVEL = "medium"          # coarse | medium | fine | xfine | xxfine
MESH_LEVELS = {                # target cell size: h (radial / around), dz (axial)
    "coarse": dict(h=0.35e-3, dz=0.8e-3),
    "medium": dict(h=0.25e-3, dz=0.5e-3),
    "fine":   dict(h=0.18e-3, dz=0.35e-3),
    "xfine":  dict(h=0.125e-3, dz=0.25e-3),
    "xxfine": dict(h=0.09e-3, dz=0.18e-3),
}
BOUNDARY_LAYER = True          # geometric refinement towards the salt walls (both sides of the salt-cladding interface)
BL_FIRST_CELL = 30e-6          # first cell at the medium level [m], scaled with the level's h
BL_GROWTH = 1.15               # cell-to-cell ratio at the medium level, ^ (h/h_medium) at other levels
B_CORE_HALF_SIDE = 0.50        # B, 3D O-grid: core half-side / R
B_CORE_ARC_RADIUS = 0.567      # B, 3D O-grid: core-edge arc midpoint radius / R

# ----------------------------------------------------------------------------- run control (steady only)
ITERATIONS = 4000
WRITE_INTERVAL = 1000
N_PROCS = {"wedge": 1, "3D": 8}   # processors (1 = serial); 3D runs with decomposePar / reconstructPar
