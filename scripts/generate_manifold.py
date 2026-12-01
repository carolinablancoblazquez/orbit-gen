import matplotlib.pyplot as plt
import numpy as np

from orbit_gen.manifold import Manifold
from orbit_gen.orbit import Orbit

# ===== USER INPUTS: MODIFY AS WANTED =====
# Orbit parameters
system = "SE"
preset = "L2_Lyapunov"

# Manifold parameters
stability = "stable"
n_seeds = 100
seed_offset = 1e-4  # DU, ref 1e-4 for EM
branch = "both"
eigen_index = None
duration = 7  # TU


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

# Verbose
print(f"Seed times shape is {np.shape(mfd.seed_times)}")
print(f"Seed states shape is {np.shape(mfd.seed_states)}\n")

mfd.propagate(duration)

# Verbose
print(
    f"Manifold times is a list of {len(mfd.times)} arrays, one for each seed propagated, each of shape {mfd.times[0].shape}"
)
print(
    f"Manifold states is a list of {len(mfd.states)} arrays, one for each seed propagated, each of shape {mfd.states[0].shape}\n"
)

ax = mfd.plot(show_seeds=False)
ax.set_title(f"{mfd.stability.capitalize()} Manifold for {system} {preset}")
plt.show()
