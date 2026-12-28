"""
Time evolution for free fermion systems.

This module provides tools for quantum quench dynamics in free fermion systems.
The time evolution of correlation functions can be computed exactly using the
Bogoliubov transformation.

For a sudden quench from H0 to H1:
|psi(t)> = exp(-i H1 t) |psi_0>

where |psi_0> is the ground state of H0.
"""

import numpy as np
from typing import Optional, List
from tqdm import tqdm
from .core import FermionicHamiltonian
from .correlators import CorrelationFunctions


class SuddenQuench:
    """
    Handle sudden quench dynamics from H0 to H1.

    The system starts in the ground state of H0 and evolves under H1.
    The time-evolved correlation functions are computed exactly.

    Attributes
    ----------
    H0 : FermionicHamiltonian
        Initial Hamiltonian.
    H1 : FermionicHamiltonian
        Final (post-quench) Hamiltonian.
    L : int
        System size.
    correlations : CorrelationFunctions
        Current correlation functions.
    current_time : float
        Current evolution time.
    """

    def __init__(
        self,
        H0: FermionicHamiltonian,
        H1: FermionicHamiltonian,
        parity: Optional[int] = None
    ):
        """
        Parameters
        ----------
        H0 : FermionicHamiltonian
            Initial Hamiltonian (defines initial state).
        H1 : FermionicHamiltonian
            Final Hamiltonian (governs time evolution).
        parity : int, optional
            Fermion parity of the initial state: the lowest state of H0 with
            that parity. If None, it is the Bogoliubov vacuum of H0.
        """
        # Ensure both Hamiltonians are diagonalized
        if H0.U is None:
            H0.diagonalize()
        if H1.U is None:
            H1.diagonalize()

        assert H0.L == H1.L, "Hamiltonians must have the same system size"

        self.H0 = H0
        self.H1 = H1
        self.L = H0.L

        # Full BdG eigendata of H1 for time evolution
        self._eigvals1 = H1.bdg_eigenvalues  # all 2L eigenvalues
        self._eigvecs1 = H1.bdg_eigenvectors  # 2L x 2L

        # Initial Bogoliubov amplitudes (U; V) of the initial state
        self._amplitudes0 = np.vstack(H0.bogoliubov_matrices(parity)).astype(complex)

        # Set to t=0 state
        self.evolve_to(0.0)

    def set_post_quench_hamiltonian(self, H1: FermionicHamiltonian):
        """
        Change the post-quench Hamiltonian.

        Useful for studying response to different final Hamiltonians
        starting from the same initial state.

        Parameters
        ----------
        H1 : FermionicHamiltonian
            New final Hamiltonian.
        """
        if H1.U is None:
            H1.diagonalize()

        assert H1.L == self.L, "New Hamiltonian must have same system size"

        self.H1 = H1
        self._eigvals1 = H1.bdg_eigenvalues
        self._eigvecs1 = H1.bdg_eigenvectors

    def evolve_to(self, t: float) -> CorrelationFunctions:
        """
        Set the state to time t after the quench and return its correlations.

        The time t is absolute (measured from the quench), not an increment:
        the state at any time is obtained directly, without stepping. The
        Bogoliubov amplitudes (U; V) evolve as

            amplitudes(t) = W1 exp(-2i diag(E1) t) W1† amplitudes(0)

        where W1 and E1 are the eigenvectors and eigenvalues of the BdG matrix
        of H1.

        Parameters
        ----------
        t : float
            Time since the quench.

        Returns
        -------
        correlations : CorrelationFunctions
            Correlation functions at time t (a new object on every call).
        """
        self.current_time = t

        # The factor of 2 comes from the BdG doubling
        phases = np.exp(-1j * 2.0 * self._eigvals1 * t)
        amplitudes_t = self._eigvecs1 @ (
            phases[:, None] * (self._eigvecs1.conj().T @ self._amplitudes0)
        )

        U_t = amplitudes_t[:self.L, :]
        V_t = amplitudes_t[self.L:, :]
        self.correlations = CorrelationFunctions.from_bogoliubov(U_t, V_t)
        return self.correlations

    def energy(self, H: Optional[FermionicHamiltonian] = None) -> float:
        """
        Compute energy expectation value at current time.

        Parameters
        ----------
        H : FermionicHamiltonian, optional
            Hamiltonian to compute energy with. Default is H1.

        Returns
        -------
        E : float
            Energy expectation value.
        """
        if H is None:
            H = self.H1
        return self.correlations.energy(H)

    def time_series(
        self,
        times: np.ndarray,
        observables: Optional[List[str]] = None,
        progress: bool = True
    ) -> dict:
        """
        Compute time series of observables.

        Parameters
        ----------
        times : np.ndarray
            Array of times to compute observables at.
        observables : list of str, optional
            List of observables to compute. Options:

            - 'energy': Energy `<H1>`
            - 'occupation': Site occupation `<n_i>`
            - 'entropy': Entanglement entropy profile
            - 'mz': Magnetization `<sigma^z_i>`
            - 'xx': Longitudinal correlation matrix `<sigma^x_i sigma^x_j>` (shape: n_times x L x L)

            Default is ['energy', 'occupation'].
        progress : bool, optional
            Whether to show a progress bar. Default is True.

        Returns
        -------
        results : dict
            Dictionary with observable names as keys and time series as values.
            Each value has shape (len(times), ...) where ... depends on the observable.
        """
        if observables is None:
            observables = ['energy', 'occupation']

        results = {obs: [] for obs in observables}
        results['times'] = times

        for t in tqdm(times, desc="time evolution", disable=not progress):
            self.evolve_to(t)

            if 'energy' in observables:
                results['energy'].append(self.energy())

            if 'occupation' in observables:
                results['occupation'].append(np.diag(self.correlations.G).real.copy())

            if 'entropy' in observables:
                results['entropy'].append(self.correlations.entanglement_entropy_profile())

            if 'mz' in observables:
                results['mz'].append(self.correlations.magnetization_z())

            if 'xx' in observables:
                results['xx'].append(self.correlations.xx_correlator_matrix())

        # Convert lists to arrays
        for key in results:
            if key != 'times':
                results[key] = np.array(results[key])

        return results


class RampEvolution:
    """
    Evolution under a Hamiltonian ramped from H0 to H1 over a time T.

    The Hamiltonian is H(t) = (1 - s) H0 + s H1 with s going from 0 to 1.
    For large T the ramp is adiabatic and can be used to prepare ground
    states; for short T it interpolates towards a sudden quench.
    """

    def __init__(
        self,
        H0: FermionicHamiltonian,
        H1: FermionicHamiltonian,
        total_time: float,
        schedule: str = 'linear',
        parity: Optional[int] = None
    ):
        """
        Parameters
        ----------
        H0 : FermionicHamiltonian
            Initial Hamiltonian at t=0. The state starts in its ground state.
        H1 : FermionicHamiltonian
            Final Hamiltonian at t=T.
        total_time : float
            Total ramp time T.
        schedule : str
            Interpolation schedule: 'linear' or 'cosine'.
        parity : int, optional
            Fermion parity of the initial state: the lowest state of H0 with
            that parity. If None, it is the Bogoliubov vacuum of H0.
        """
        assert H0.L == H1.L

        self.H0 = H0
        self.H1 = H1
        self.total_time = total_time
        self.schedule = schedule
        self.L = H0.L

        # Bogoliubov amplitudes (U; V) of the current state
        self._amplitudes = np.vstack(H0.bogoliubov_matrices(parity)).astype(complex)

        self.current_time = 0.0
        self._update_correlations()

    def _schedule_value(self, t: float) -> float:
        """Get the interpolation parameter s(t) in [0, 1]."""
        s = t / self.total_time
        s = np.clip(s, 0, 1)

        if self.schedule == 'linear':
            return s
        elif self.schedule == 'cosine':
            return (1 - np.cos(np.pi * s)) / 2
        else:
            raise ValueError(f"Unknown schedule: {self.schedule}")

    def _hamiltonian_at(self, t: float) -> FermionicHamiltonian:
        """Get interpolated Hamiltonian at time t."""
        s = self._schedule_value(t)
        A = (1 - s) * self.H0.A + s * self.H1.A
        B = (1 - s) * self.H0.B + s * self.H1.B
        return FermionicHamiltonian(A, B)

    def _update_correlations(self):
        """Update correlation functions from current state."""
        self.correlations = CorrelationFunctions.from_bogoliubov(
            self._amplitudes[:self.L, :], self._amplitudes[self.L:, :]
        )

    def evolve(self, dt: float, num_steps: int = 1) -> CorrelationFunctions:
        """
        Advance the state by num_steps steps of length dt (incremental).

        Each step evolves under the Hamiltonian at the midpoint of the step.

        Parameters
        ----------
        dt : float
            Time step.
        num_steps : int
            Number of steps to take.

        Returns
        -------
        correlations : CorrelationFunctions
            Correlation functions after evolution.
        """
        for _ in range(num_steps):
            # Get Hamiltonian at midpoint
            t_mid = self.current_time + dt / 2
            H_mid = self._hamiltonian_at(t_mid)

            # Evolve by dt under H(t_mid)
            phases = np.exp(-1j * 2.0 * H_mid.bdg_eigenvalues * dt)
            self._amplitudes = H_mid.bdg_eigenvectors @ (
                phases[:, None] * (H_mid.bdg_eigenvectors.conj().T @ self._amplitudes)
            )

            self.current_time += dt

        self._update_correlations()
        return self.correlations
