import numpy as np
import spiceypy as spice
import matplotlib.pyplot as plt

from orbit_gen.manifold import Manifold
from orbit_gen.orbit import Orbit
from orbit_gen.setup.presets import PRESETS
from orbit_gen.setup.kernels import ensure_kernels
from orbit_gen.setup.system_config import (
    EM_SYSTEM,
    SE_SYSTEM,
    CanonicalUnits,
)


# ===== USER INPUTS: MODIFY AS WANTED =====

# Orbit parameters
system = "EM"
preset = "Northern_Dragonfly"

# Manifold parameters
kind = "stable"
n_seeds = 100
epsilon = 1e-4
branch = "both"
eigen_index = None
duration = 5.0  # TU


# ===== SYSTEM INITIALIZATION =====

SYSTEMS = {
    "EM": EM_SYSTEM,
    "SE": SE_SYSTEM,
}
sys = SYSTEMS[system]

kernel_paths = ensure_kernels()
for path in kernel_paths.values():
    spice.furnsh(str(path))

# Compute CR3BP mass ratio
gm_primary = spice.bodvrd(sys.primary, "GM", 1)[1][0]
gm_secondary = spice.bodvrd(sys.secondary, "GM", 1)[1][0]

mu_star = gm_secondary / (gm_primary + gm_secondary)

# Compute canonical units
dist_km = sys.canonical_units.dist_km
time_seconds = np.sqrt(dist_km**3 / (gm_primary + gm_secondary))

canonical_units = CanonicalUnits(
    dist_km=dist_km,
    time_days=time_seconds / 86400,
)


# ===== ORBIT GENERATION =====

ic = PRESETS[preset][system]

orbit = Orbit(
    x0=ic.x0,
    z0=ic.z0,
    vy0=ic.vy0,
    period=ic.half_period * 2,
    mu_star=mu_star,
    canonical_units=canonical_units,
)

orbit.propagate(monodromy=True)


# ===== MANIFOLD GENERATION =====

mfd = Manifold(
    orbit=orbit,
    kind=kind,
    n_seeds=n_seeds,
    epsilon=epsilon,
    branch=branch,
    eigen_index=eigen_index,
)


"""
mfd.propagate(duration)


# ===== PLOTTING =====

mfd.plot()
plt.show()
"""