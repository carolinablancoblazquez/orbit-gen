from pathlib import Path

from orbit_gen.family import Family
from orbit_gen.manifold import Manifold
from orbit_gen.setup.config import ManifoldRunConfig

CONFIG_PATH = Path(__file__).resolve().parent.parent / "manifold_config.yaml"

cfg = ManifoldRunConfig.from_yaml(CONFIG_PATH)
family = Family(cfg.family)

if not 0 <= cfg.orbit_index < len(family.orbits):
    raise ValueError(
        f"orbit_index={cfg.orbit_index} is out of range. "
        f"The family generated {len(family.orbits)} orbits."
    )

manifold = Manifold(
    orbit=family.orbits[cfg.orbit_index],
    stability=cfg.stability,
    n_seeds=cfg.n_seeds,
    seed_offset=cfg.seed_offset,
    branch=cfg.branch,
    eigen_index=cfg.eigen_index,
    verbose=cfg.family.verbose,
)
manifold.propagate(cfg.duration)

if cfg.family.show_plots:
    from matplotlib import pyplot as plt

    ax = manifold.plot(show_seeds=False)
    ax.set_title(f"{manifold.stability.capitalize()} Manifold for {family.cfg.ic.name}")
    plt.show()



