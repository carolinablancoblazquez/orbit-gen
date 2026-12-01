import astropy.units as u
import numpy as np
import spiceypy as spice

from orbit_gen.setup.kernels import ensure_kernels
from orbit_gen.setup.presets import PRESETS
from orbit_gen.setup.system_config import EM_SYSTEM, SE_SYSTEM, CanonicalUnits
from orbit_gen.utils import eom, units


class Orbit:
    """Single corrected periodic orbit in the CR3BP

    Represents a converged periodic orbit obtained from a differential correction
    procedure in the circular restricted three-body problem (CR3BP). The orbit
    is defined at a symmetry-plane crossing and can be numerically propagated to
    recover the full trajectory.

    Args:
        x0 (float):
            x-position at symmetry-plane crossing in canonical distance units (DU).
        z0 (float):
            z-position at symmetry-plane crossing in DU.
        vy0 (float):
            y-velocity at symmetry-plane crossing in canonical units (DU/TU).
        period (float):
            Full orbital period T in canonical time units (TU).
        mu_star (float):
            CR3BP mass ratio (normalized secondary mass parameter).
        r_primary (float or None, optional):
            Physical radius of the primary body in canonical distance units
            (DU). Defaults to None when the radius is unavailable.
        r_secondary (float or None, optional):
            Physical radius of the secondary body in canonical distance units
            (DU). Defaults to None when the radius is unavailable.

    Attributes:
        states (ndarray or None):
            Trajectory array of shape (N, 6) containing
            [x, y, z, vx, vy, vz] along the orbit. None until `propagate()` is called.
        times (ndarray or None):
            Time array of shape (N,) corresponding to `states`. None until
            `propagate()` is called.
        monodromy (ndarray or None):
            Monodromy matrix (state transition matrix over one full period) of
            shape (6, 6). None until `propagate(monodromy=True)` is called,
            unless set by `Family` during continuation.
        stms (ndarray or None):
            State transition matrices of shape (N, 6, 6), mapping
            perturbations from the initial state to each time in `times`.
            None until `propagate(monodromy=True)` is called.
    """

    def __init__(
        self,
        x0: float,
        z0: float,
        vy0: float,
        period: float,
        mu_star: float,
        canonical_units: CanonicalUnits,
        *,
        r_primary: float | None = None,
        r_secondary: float | None = None,
    ):
        self.x0 = x0
        self.z0 = z0
        self.vy0 = vy0
        self.period = period
        self.mu_star = mu_star
        self.canonical_units = canonical_units
        self.r_primary = r_primary
        self.r_secondary = r_secondary

        self.states = None
        self.times = None
        self.monodromy = None
        self.stms = None

    @property
    def period_days(self) -> float:
        """Full orbital period in days."""
        return units.time_to_dimensional(self.period, self.canonical_units).to_value(
            u.day
        )

    @property
    def _free_var(self) -> list:
        """Full-period free variable vector [x0, z0, vy0, T]."""
        return [self.x0, self.z0, self.vy0, self.period]

    @property
    def stability_index(self) -> float:
        """Compute the stability index of the periodic orbit."""
        if self.monodromy is None:
            self.propagate(monodromy=True)

        eigenvalues = np.linalg.eigvals(self.monodromy)
        rho = np.max(np.abs(eigenvalues))

        return 0.5 * (rho + 1 / rho)

    @property
    def jacobi_constant(self) -> float:
        """Jacobi constant of the orbit in canonical units."""
        if self.states is None:
            self.propagate()

        pos = self.states[0, 0:3]
        vel = self.states[0, 3:6]

        return eom.jacobi_constant(pos, vel, self.mu_star)

    def propagate(self, monodromy: bool = False, sample_times=None):
        """Integrate the trajectory for one full period.

        Stores results in self.states and self.times.

        Args:
            monodromy (bool, optional):
                If True, also integrate the state transition matrix and store
                Phi(T, 0) in self.monodromy.
            sample_times (array_like, optional):
                Additional times in TU at which the trajectory and, if requested,
                the STM are evaluated.
        """
        if monodromy:
            stm_identity = np.reshape(np.eye(6), (1, 36))[0]
            states, self.times = eom.propagate(
                np.append(self._free_var, stm_identity),
                self.mu_star,
                sample_times=sample_times,
            )
            self.states = states[:, 0:6]
            self.stms = states[:, 6:].reshape(-1, 6, 6)
            self.monodromy = np.reshape(states[-1, 6:], (6, 6))
        else:
            self.states, self.times = eom.propagate(
                self._free_var, self.mu_star, sample_times=sample_times
            )
            self.stms = None

    def plot(self, ax=None, **kwargs):
        """Plot the orbit in 3D

        Plots the trajectory of the orbit in a 3D matplotlib figure using the
        stored state history.

        Args:
            ax (mpl_toolkits.mplot3d.Axes3D, optional):
                Existing 3D axes object. If None, a new figure and 3D axes are
                created internally.
            **kwargs:
                Additional keyword arguments forwarded directly to `ax.plot()`,
                controlling styling (e.g., color, linewidth, alpha).

        Returns:
            ax (mpl_toolkits.mplot3d.Axes3D):
                The matplotlib 3D axes containing the plotted orbit.

        Raises:
            ImportError:
                If matplotlib is not installed (the `plotting` extra).
        """

        try:
            from matplotlib import pyplot as plt
        except ModuleNotFoundError as e:
            raise ImportError(
                'Plotting requires matplotlib: pip install "orbit-gen[plotting]"'
            ) from e

        if self.states is None:
            self.propagate()

        if ax is None:
            fig = plt.figure()
            ax = fig.add_subplot(projection="3d")

        ax.plot(self.states[:, 0], self.states[:, 1], self.states[:, 2], **kwargs)
        ax.set_xlabel("X [DU]")
        ax.set_ylabel("Y [DU]")
        ax.set_zlabel("Z [DU]")
        ax.set_aspect("equal", adjustable="datalim")

        return ax

    def save(self, path):
        """Save orbit initial conditions, period, stability index and Jacobi constant to an NPZ file

        Serializes the orbit’s defining parameters (initial state and period)
        to a NumPy `.npz` archive for later reuse or reconstruction.

        Args:
            path (str or pathlib.Path):
                Destination file path for the `.npz` archive. If the extension is
                omitted, `.npz` is assumed.
        """

        if self.states is None:
            self.propagate()

        np.savez(
            path,
            ic=self.states[0, :],
            period=self.period,
            mu_star=self.mu_star,
            stability_index=self.stability_index,
            jacobi_constant=self.jacobi_constant,
        )

    def __repr__(self):
        """Return the initial state, x0, z0 and vy0, and the full period."""
        return (
            f"Orbit(x0={self.x0:.6f}, z0={self.z0:.6f}, "
            f"vy0={self.vy0:.6f}, T={self.period:.6f})"
        )

    @staticmethod
    def _correct_symmetric_orbit(
        X, mu_star, r_secondary, *, max_iter, eps, verbose=False
    ):
        """Correct a symmetric CR3BP orbit using single shooting.

        Args:
            X (array_like):
                Initial free variables [x0, z0, vy0, T/2].
            mu_star (float):
                CR3BP mass parameter.
            r_secondary (float):
                Radius of the secondary in canonical distance units (DU).
                Half-period propagation stops within 10% of this radius.
            max_iter (int):
                Maximum number of Newton updates.
            eps (float):
                Convergence tolerance for the half-period residual norm.
            verbose (bool):
                Whether to print the residual and condition number for each update.

        Returns:
            X (ndarray):
                Final free variables [x0, z0, vy0, T/2].
            error (float):
                Residual norm at the returned X, or infinity if propagation
                fails or the residual is non-finite.
            stm_half_T (ndarray or None):
                STM at the returned half-period, or None if evaluation fails.
        """
        X = np.array(X, dtype=float, copy=True)
        stm_identity = np.eye(6).ravel()

        for i in range(max_iter + 1):
            X_full = np.append(X, stm_identity).tolist()

            try:
                Fx, state_half_T, stm_half_T = eom.constraint(
                    X_full, mu_star, r_min=0.1 * r_secondary
                )
            except RuntimeError:
                return X, np.inf, None

            assert stm_half_T is not None
            error = np.linalg.norm(Fx)

            if not np.isfinite(error):
                return X, np.inf, None
            if error < eps or i == max_iter:
                return X, error, stm_half_T

            dFx = eom.jacobian(X, mu_star, state_half_T, stm_half_T)
            normal_matrix = dFx @ dFx.T
            step_factor = 0.3 if error > 1e-4 else 1.0
            X = X - step_factor * dFx.T @ (np.linalg.inv(normal_matrix) @ Fx)

            if verbose:
                print(
                    f"  iter {i + 1:2d} | error = {error:.3e} | "
                    f"cond = {np.linalg.cond(normal_matrix):.2e}"
                )

    @classmethod
    def from_preset(
        cls,
        preset: str,
        system: str,
        *,
        max_iter: int = 100,
        eps: float = 1e-11,
        verbose: bool = False,
    ) -> "Orbit":
        """Create a differentially corrected CR3BP orbit from a preset.

        Args:
            preset (str):
                Name of a preset in PRESETS.
            system (str):
                CR3BP system code, either "EM" or "SE".
            max_iter (int):
                Maximum number of Newton updates during differential correction.
            eps (float):
                Convergence tolerance for the half-period residual norm.
            verbose (bool):
                Whether to print differential correction progress.

        Returns:
            Orbit:
                Orbit with corrected initial conditions and full period in TU.

        Raises:
            ValueError:
                If the system is unsupported or the preset is unavailable
                for that system.
            RuntimeError:
                If differential correction fails or returns an invalid period.
        """
        systems = {"EM": EM_SYSTEM, "SE": SE_SYSTEM}
        if system not in systems:
            raise ValueError(f"Unsupported system {system!r}. Choose 'EM' or 'SE'.")

        try:
            ic = PRESETS[preset][system]
        except KeyError as exc:
            raise ValueError(
                f"Preset {preset!r} is unavailable for system {system!r}."
            ) from exc

        system_config = systems[system]
        for path in ensure_kernels().values():
            spice.furnsh(str(path))

        gm_primary = spice.bodvrd(system_config.primary, "GM", 1)[1][0]
        gm_secondary = spice.bodvrd(system_config.secondary, "GM", 1)[1][0]
        gm_total = gm_primary + gm_secondary
        mu_star = gm_secondary / gm_total

        dist_km = system_config.canonical_units.dist_km
        canonical_units = CanonicalUnits(
            dist_km=dist_km,
            time_days=np.sqrt(dist_km**3 / gm_total) / 86400.0,
        )

        primary_radius_km = spice.bodvrd(system_config.primary, "RADII", 3)[1][0]
        secondary_radius_km = spice.bodvrd(system_config.secondary, "RADII", 3)[1][0]
        r_primary = primary_radius_km / dist_km
        r_secondary = secondary_radius_km / dist_km

        corrected, error, _ = cls._correct_symmetric_orbit(
            [ic.x0, ic.z0, ic.vy0, ic.half_period],
            mu_star,
            r_secondary,
            max_iter=max_iter,
            eps=eps,
            verbose=verbose,
        )

        if not np.isfinite(error) or error >= eps:
            raise RuntimeError(
                f"Differential correction failed for {system}/{preset} "
                f"with residual {error:.3e}."
            )

        x0, z0, vy0, half_period = corrected
        if not np.isfinite(half_period) or half_period <= 0:
            raise RuntimeError(
                f"Differential correction returned an invalid half-period "
                f"for {system}/{preset}."
            )

        return cls(
            x0=x0,
            z0=z0,
            vy0=vy0,
            period=2.0 * half_period,
            mu_star=mu_star,
            canonical_units=canonical_units,
            r_primary=r_primary,
            r_secondary=r_secondary,
        )
