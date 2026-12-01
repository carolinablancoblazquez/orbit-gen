import matplotlib.pyplot as plt
import numpy as np

from orbit_gen.manifold import Manifold
from orbit_gen.orbit import Orbit

# ===== USER INPUTS: MODIFY AS WANTED =====
# Orbit parameters
system = "EM"
preset = "L1_Northern_Halo"

# Manifold parameters
stability = "stable"
n_seeds = 100
seed_offset = 1e-4  # DU, ref 1e-4 for EM
branch = "both"
eigen_index = None
duration = 12  # TU

# ===== MANIFOLD GENERATION =====
orbit = Orbit.from_preset(preset, system, verbose=True)
mfd = Manifold(
    orbit=orbit,
    stability=stability,
    n_seeds=n_seeds,
    seed_offset=seed_offset,
    branch=branch,
    eigen_index=eigen_index,
)

mfd.propagate(duration)

ax = mfd.plot(show_seeds=False)
ax.set_title(f"{mfd.stability.capitalize()} Manifold for {system} {preset}")
plt.show()
