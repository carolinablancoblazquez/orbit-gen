import warnings

import astropy.units as u
import numpy as np
import spiceypy as spice

from orbit_gen.orbit import Orbit
from orbit_gen.family import Family
from orbit_gen.setup.config import RunConfig
from orbit_gen.setup.system_config import CanonicalUnits
from orbit_gen.utils import eom, units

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
        kind (str):
            Type of manifold to generate: "stable" or "unstable".
        n_seeds (int):
            Number of points sampled along one period of the parent orbit.
        epsilon (float):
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
        kind (str):
            Stable or unstable manifold type.
        n_seeds (int):
            Number of sampled points along the parent orbit.
        epsilon (float):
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
        seed_times (ndarray or None):
            Times along the parent orbit corresponding to the seeds.
            None until seeds are generated.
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
        kind: str,
        n_seeds: int,
        epsilon: float,
        branch: str = "both",
        eigen_index: int | None = None,
        verbose: bool = True,
    ):
        if kind not in ("stable", "unstable"):
            raise ValueError("kind must be 'stable' or 'unstable'.")

        if branch not in ("positive", "negative", "both"):
            raise ValueError(
                "branch must be 'positive', 'negative', or 'both'."
            )

        if n_seeds < 1:
            raise ValueError("n_seeds must be positive.")

        if not np.isfinite(epsilon) or epsilon <= 0:
            raise ValueError("epsilon must be finite and positive.")

        self.orbit = orbit
        self.kind = kind
        self.n_seeds = n_seeds
        self.epsilon = epsilon
        self.branch = branch
        self.eigen_index = eigen_index
        self.verbose = verbose

        self.eigenvalue = None
        self.eigenvector = None

        self.seed_states = None
        self.seed_times = None

        self.states = None
        self.times = None

        if self.verbose:
            print(f"\nGenerating {self.kind} manifold from parent orbit.\n")

        self._setup_eigendirection()
        self._generate_seeds()

    def _setup_eigendirection(self):
        """Identify the requested real stable or unstable eigendirection.

        Computes the monodromy matrix if it is not already available,
        then selects an eigenpair satisfying the requested stability
        condition.

        Raises:
            ValueError:
                If no suitable real eigendirection exists or
                the selected eigenpair does not satisfy the requested
                stability condition.
        """
        seed_times = np.linspace(0, self.orbit.period, self.n_seeds, endpoint=False)
        self.orbit.propagate(monodromy=True, sample_times=seed_times)

        eigenvalues, eigenvectors = np.linalg.eig(self.orbit.monodromy)

        if self.verbose:
            print(f"Monodromy matrix eigenvalues:\n"
                f"{np.array2string(eigenvalues, precision=6)}\n")

        tol = 1e-8
        real_mask = np.abs(eigenvalues.imag) < tol
        magnitude = np.abs(eigenvalues)

        if self.kind == "stable":
            mask = real_mask & (magnitude < 1 - tol)
        else:
            mask = real_mask & (magnitude > 1 + tol)

        indices = np.where(mask)[0]

        if len(indices) == 0:
            raise ValueError(
                f"No real {self.kind} eigendirection found."
            )

        if self.eigen_index is None:
        # Automatically select the strongest stable/unstable mode
            if self.kind == "stable":
                i = indices[np.argmin(np.abs(eigenvalues[indices]))]
            else:
                i = indices[np.argmax(np.abs(eigenvalues[indices]))]
        else:
            i = self.eigen_index
            if i not in indices:
                raise ValueError(
                    "Selected eigen_index is not an eligible "
                    f"{self.kind} eigendirection."
                )

        self.eigenvalue = float(eigenvalues[i].real)
        self.eigenvector = eigenvectors[:, i].real

        if self.verbose:
            print(f"Selected eigenvalue (real part): {self.eigenvalue:.6g}")
            print(f"Corresponding eigenvector (real part) at the parent orbit's initial state:\n"
                f"{np.array2string(self.eigenvector, precision=6)}\n")

    def _generate_seeds(self):
        """Generate perturbed initial states along the parent orbit.

        Samples the parent orbit at n_seeds phases, transports the selected
        eigendirection using the state transition matrix, and applies
        positive and/or negative perturbations.

        Stores results in self.seed_states and self.seed_times.
        """
        # TODO: Compute the STM history along the parent orbit.
        # TODO: Sample orbital states and transport the eigenvector.
        # TODO: Normalize the directions and apply epsilon.
        raise NotImplementedError

    def propagate(self, duration: float):
        """Integrate the manifold trajectories for a given duration.

        Stable manifolds are propagated backward in time, while unstable
        manifolds are propagated forward in time.

        Stores results in self.states and self.times.

        Args:
            duration (float):
                Positive propagation duration in canonical time units (TU).
        """
        if not np.isfinite(duration) or duration <= 0:
            raise ValueError("duration must be finite and positive.")

        if self.seed_states is None:
            self._generate_seeds()

        # TODO: Propagate each perturbed initial state.
        # TODO: Support both forward and backward integration.
        # TODO: Store the resulting trajectories and times.
        raise NotImplementedError

    @property
    def n_trajectories(self) -> int:
        """Number of generated manifold trajectories."""
        if self.states is None:
            return 0

        return len(self.states)

    def intersect_plane(self, axis: str, value: float):
        """Find intersections of manifold trajectories with a plane.

        Args:
            axis (str):
                Coordinate defining the plane: "x", "y", or "z".
            value (float):
                Plane coordinate in canonical distance units (DU).

        Returns:
            Results containing the intersection states and times.
            The output structure remains to be defined.
        """
        # TODO: Detect plane crossings and interpolate crossing states.
        raise NotImplementedError

    def plot(self, ax=None, **kwargs):
        """Plot the parent orbit and manifold trajectories in 3D.

        Args:
            ax (mpl_toolkits.mplot3d.Axes3D, optional):
                Existing 3D axes object. If None, new axes are created.
            **kwargs:
                Additional keyword arguments forwarded to ax.plot().

        Returns:
            ax (mpl_toolkits.mplot3d.Axes3D):
                The matplotlib 3D axes containing the trajectories.
        """
        # TODO: Implement visualization of stored trajectories.
        raise NotImplementedError

    def save(self, path):
        """Save manifold configuration and trajectories to an NPZ file.

        Args:
            path (str or pathlib.Path):
                Destination file path for the .npz archive.
        """
        # TODO: Define the archive structure and save the results.
        raise NotImplementedError

    def __repr__(self):
        """Return a summary of the manifold configuration."""
        return (
            f"Manifold(kind={self.kind}, branch={self.branch}, "
            f"n_seeds={self.n_seeds}, epsilon={self.epsilon:.2e})"
        )

    # find_transfer_candidates()