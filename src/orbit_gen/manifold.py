import warnings

import astropy.units as u
import numpy as np
import spiceypy as spice

from orbit_gen.orbit import Orbit
from orbit_gen.family import Family
from orbit_gen.setup.config import RunConfig
from orbit_gen.setup.system_config import CanonicalUnits
from orbit_gen.utils import eom, units
from scipy.integrate import solve_ivp


class Manifold:
    """Stable or unstable manifold of a periodic CR3BP orbit.
    
    Generates an approximation of the stable or unstable invariant manifold
    associated with a periodic orbit in the CR3BP.
    
    The manifold is constructed by perturbing points along the parent orbit
    in the direction of a stable or unstable eigenvector of its monodromy
    matrix. The resulting trajectories are propagated backward in time for
    stable manifolds and forward in time for unstable manifolds.
    
    The implementation is initially restricted to real hyperbolic
    eigendirections, corresponding to real monodromy eigenvalues with
    magnitude smaller than 1 (stable) or greater than 1 (unstable).
    Orbits without an eligible eigendirection are not supported.
    
    Args:
        orbit (Orbit):
            Parent periodic orbit from which the manifold is generated.
        stability (str):
            Type of manifold to generate: "stable" or "unstable".
        n_seeds (int):
            Number of points sampled along one period of the parent orbit.
        seed_offset (float):
            Initial perturbation magnitude in canonical distance units (DU), 
            measured using the position components of the eigenvector.
        branch (str, optional):
            Manifold branch to generate: "positive", "negative", or "both".
            Defaults to "both".
        eigen_index (int, optional):
            Index of the monodromy eigenpair to use. If None, one eligible eigenpair
            is selected automatically (strongest stable/unstable mode).
        verbose (bool, optional):
            If True, prints progress messages and intermediate results
            during manifold generation and propagation.

    Attributes:
        orbit (Orbit):
            Parent periodic orbit.
        stability (str):
            Stable or unstable manifold type.
        n_seeds (int):
            Number of sampled points along the parent orbit.
        seed_offset (float):
            Initial spatial perturbation magnitude in DU.
        branch (str):
            Selected manifold branch or branches.
        eigenvalue (float):
            Selected real monodromy eigenvalue.
        eigenvector (ndarray):
            Associated eigenvector of shape (6,).
        verbose (bool):
            Controls whether progress messages and intermediate results 
            are printed.
        seed_states (ndarray or None):
            Perturbed initial states used to generate the manifold,
            with shape (M, 6), where M depends on the selected branches.
            None until seeds are generated.
        _sample_times (ndarray):
            Requested sampling times along the parent orbit in canonical time
            units (TU). Contains one entry per sampled orbit point.
        seed_times (ndarray or None):
            Parent-orbit time in TU for each row of seed_states, in the same order.
            With branch="both", each sampled time appears twice, once for the
            positive seed and once for the negative seed.
        states (list[ndarray] or None):
            Propagated manifold trajectories, each of shape (N_i, 6).
            None until propagation is performed.
        times (list[ndarray] or None):
            Time arrays corresponding to the propagated trajectories.
            None until propagation is performed.
     """

    def __init__(
        self,
        orbit: Orbit,
        stability: str,
        n_seeds: int,
        seed_offset: float,
        branch: str = "both",
        eigen_index: int | None = None,
        verbose: bool = True,
    ):
        if stability not in ("stable", "unstable"):
            raise ValueError("stability must be 'stable' or 'unstable'.")

        if branch not in ("positive", "negative", "both"):
            raise ValueError("branch must be 'positive', 'negative', or 'both'.")

        if (isinstance(n_seeds, (bool, np.bool_))
            or not isinstance(n_seeds, (int, np.integer))
            or n_seeds < 1):
            raise ValueError("n_seeds must be a positive integer.")

        if not np.isfinite(seed_offset) or seed_offset <= 0:
            raise ValueError("seed_offset must be finite and positive.")

        if eigen_index is not None and (isinstance(eigen_index, (bool, np.bool_))
            or not isinstance(eigen_index, (int, np.integer))
            or eigen_index < 0):
            raise ValueError("eigen_index must be a non-negative integer or None.")

        self.orbit = orbit
        self.stability = stability
        self.n_seeds = n_seeds
        self.seed_offset = seed_offset
        self.branch = branch
        self.eigen_index = eigen_index
        self.verbose = verbose

        self.eigenvalue = None
        self.eigenvector = None

        self.seed_states = None
        self.seed_times = None

        self.states = None
        self.times = None
        self.propagation_stops = None

        if self.verbose:
            print(f"\nGenerating {self.stability} manifold from parent orbit.\n")

        self._sample_times = np.linspace(0, self.orbit.period, self.n_seeds, endpoint=False)
        self._setup_eigendirection()
        self._generate_seeds()

    def _setup_eigendirection(self):
        """Identify the requested real stable or unstable eigendirection.

        Propagates the parent orbit with monodromy enabled and includes
        the requested sample times in the output grid. Then selects an
        eigenpair satisfying the requested stability condition.

        Raises:
            ValueError:
                If no suitable real eigendirection exists or
                the selected eigenpair does not satisfy the requested
                stability condition.
        """
        self.orbit.propagate(monodromy=True, sample_times=self._sample_times)

        eigenvalues, eigenvectors = np.linalg.eig(self.orbit.monodromy)

        if self.verbose:
            print(f"Monodromy matrix eigenvalues:\n"
                f"{np.array2string(eigenvalues, precision=6)}\n")

        tol = 1e-8
        real_mask = np.abs(eigenvalues.imag) < tol
        magnitude = np.abs(eigenvalues)

        if self.stability == "stable":
            mask = real_mask & (magnitude < 1 - tol)
        else:
            mask = real_mask & (magnitude > 1 + tol)

        indices = np.where(mask)[0]

        if len(indices) == 0:
            raise ValueError(
                f"No real {self.stability} eigendirection found."
            )

        if self.eigen_index is None:
            # Automatically select the strongest stable/unstable mode
            if self.stability == "stable":
                i = indices[np.argmin(magnitude[indices])]
            else:
                i = indices[np.argmax(magnitude[indices])]
        else:
            i = self.eigen_index
            if i not in indices:
                raise ValueError(
                    "Selected eigen_index is not an eligible "
                    f"{self.stability} eigendirection."
                )

        self.eigenvalue = float(eigenvalues[i].real)
        self.eigenvector = eigenvectors[:, i].real

        if self.verbose:
            print(f"Selected eigenvalue (real part): {self.eigenvalue:.6g}")
            print(f"Corresponding eigenvector (real part) at the parent orbit's initial state:\n"
                f"{np.array2string(self.eigenvector, precision=6)}\n")

    def _generate_seeds(self):
        """Generate perturbed initial states along the parent orbit.

        Samples the parent orbit at n_seeds uniformly spaced
        times, transports the selected eigendirection using
        the state transition matrices, and applies positive
        and/or negative perturbations.

        The transported eigenvectors are normalized using
        their position components so that seed_offset represents
        the initial position displacement in DU.

        Stores results in self.seed_states and self.seed_times.
        """
        indices = np.searchsorted(self.orbit.times, self._sample_times)

        seed_states = []
        seed_times = []

        for i in indices:
            state = self.orbit.states[i]
            stm = self.orbit.stms[i]

            direction = stm @ self.eigenvector
            norm = np.linalg.norm(direction[:3])
            if not np.isfinite(norm) or norm == 0:
                raise ValueError(
                    "Cannot normalize the transported eigendirection."
                )
            direction = direction / norm
            delta_state = self.seed_offset * direction

            # Positive branch
            if self.branch in ("positive", "both"):
                seed_states.append(state + delta_state)
                seed_times.append(self.orbit.times[i])

            # Negative branch
            if self.branch in ("negative", "both"):
                seed_states.append(state - delta_state)
                seed_times.append(self.orbit.times[i])

        self.seed_states = np.array(seed_states)
        self.seed_times = np.array(seed_times)

        if self.verbose:
            print(
                f"Generated {len(self.seed_states)} perturbed "
                f"initial states from {self.n_seeds} points "
                f"along the parent orbit.\n"
            )

    def propagate(
        self, 
        duration: float, 
        *, 
        stop_at_surface: bool = False, 
        min_body_distance: float = 1e-4,
    ) -> None:
        """Propagate each manifold seed for the requested duration.
        There is an always-on numerical cutoff in DU for singularity 
        avoidance. Enable stop_at_surface to also stop at the modeled 
        body surfaces for collision avoidance.

        Stable manifolds are integrated backward in time, and unstable
        manifolds are integrated forward. Each trajectory starts at zero
        TU, measured relative to its seed.
        
        Results are stored in self.states and self.times. The entry at
        index i in each list corresponds to self.seed_states[i].
        Each entry in propagation_stops corresponds to one seed
        and contains (body, reason, signed time in TU), or None.

        Args:
            duration (float):
                Finite, positive propagation duration in canonical
                time units (TU).

        Raises:
            ValueError:
                If duration is non-finite or non-positive.
            RuntimeError:
                If integration fails for any seed.
        """
        if not np.isfinite(duration) or duration <= 0:
            raise ValueError("duration must be finite and positive.")

        end_time = -duration if self.stability == "stable" else duration
        r_primary = None
        r_secondary = None

        if stop_at_surface:
            r_primary = self.orbit.r_primary
            r_secondary = self.orbit.r_secondary
            if r_primary is None or r_secondary is None:
                raise ValueError(
                    "stop_at_surface=True requires both body radii on the parent orbit."
                )

        trajectory_states = []
        trajectory_times = []
        propagation_stops = []

        if self.verbose:
            direction = "backward" if self.stability == "stable" else "forward"
            print(
                f"Propagating {len(self.seed_states)} {self.stability} manifold seeds "
                f"{direction} for {duration:g} TU..."
            )

        for i, seed_state in enumerate(self.seed_states):
            try:
                states, times, stop = eom.propagate_state(
                    seed_state,
                    end_time,
                    self.orbit.mu_star,
                    min_body_distance=min_body_distance,
                    r_primary=r_primary,
                    r_secondary=r_secondary,
                    return_stop=True,
                )
            except RuntimeError as exc:
                raise RuntimeError(f"Propagation failed for seed {i}: {exc}") from exc

            trajectory_states.append(states)
            trajectory_times.append(times)
            propagation_stops.append(stop)

            if self.verbose and stop is not None:
                body, reason, time = stop
                print(f"Seed {i} stopped at the {body} {reason} at {time:.6f} TU.")

        self.states = trajectory_states
        self.times = trajectory_times
        self.propagation_stops = propagation_stops

        if self.verbose:
            print(f"Propagated {len(self.states)} manifold trajectories.\n")

    def plot(self, *, show_seeds: bool = False):
        """Plot the parent orbit, manifold trajectories, and seeds in 3D.

        Returns:
            Axes3D:
                Axes containing the plot in canonical CR3BP coordinates.

        Raises:
            RuntimeError:
                If the manifold trajectories have not been propagated.
            ImportError:
                If matplotlib is not installed (the plotting extra).
        """
        if self.states is None:
            raise RuntimeError("Call propagate() before plotting the manifold.")

        try:
            from matplotlib import pyplot as plt
        except ModuleNotFoundError as e:
            raise ImportError(
                'Plotting requires matplotlib: pip install "orbit-gen[plotting]"'
            ) from e

        fig = plt.figure()
        ax = fig.add_subplot(projection="3d")

        self.orbit.plot(ax=ax)

        for i, trajectory in enumerate(self.states):
            x, y, z = trajectory[:, :3].T
            ax.plot(
                x, y, z,
                color="tab:red",
                alpha=0.5,
                linewidth=0.5,
                label="Manifold trajectories" if i == 0 else None,
            )

        if show_seeds:
            x, y, z = self.seed_states[:, :3].T
            ax.scatter(x, y, z, color="tab:orange", s=8, label="Manifold seeds")

        ax.set_title(f"{self.stability.capitalize()} Manifold")
        ax.legend()
        return ax

    # def intersect_plane(self, axis: str, value: float):
    #     """Find intersections of manifold trajectories with a plane.

    #     Args:
    #         axis (str):
    #             Coordinate defining the plane: "x", "y", or "z".
    #         value (float):
    #             Plane coordinate in canonical distance units (DU).

    #     Returns:
    #         Results containing the intersection states and times.
    #         The output structure remains to be defined.
    #     """
    #     # TODO: Detect plane crossings and interpolate crossing states.
    #     raise NotImplementedError

    # def save(self, path):
    #     """Save manifold configuration and trajectories to an NPZ file.

    #     Args:
    #         path (str or pathlib.Path):
    #             Destination file path for the .npz archive.
    #     """
    #     # TODO: Define the archive structure and save the results.
    #     raise NotImplementedError

    # def __repr__(self):
    #     """Return a summary of the manifold configuration."""
    #     return (
    #         f"Manifold(stability={self.stability}, branch={self.branch}, "
    #         f"n_seeds={self.n_seeds}, seed_offset={self.seed_offset:.2e})"
    #     )

    # def find_transfer_candidates(self):
        