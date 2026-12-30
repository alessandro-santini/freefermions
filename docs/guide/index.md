---
description: "What you can compute with freefermions, and the function for it: one page for each topic or solver, with examples that run if copied."
---

# Guide

One page for each topic or solver, with examples that run if copied. The notation and the signs are in the [conventions](conventions.md).

| What you want to compute | Function | Page |
|---|---|---|
| Energies of the excitations of a chain | [`XYChain`][freefermions.XYChain], [`IsingChain`][freefermions.IsingChain] or [`LongRangeKitaevChain`][freefermions.LongRangeKitaevChain], then `excitation_energies` | [Models and states](models-and-states.md#excitation-energies-against-the-field) |
| The same for your own quadratic Hamiltonian | [`FermionicHamiltonian`][freefermions.FermionicHamiltonian] | [Models and states](models-and-states.md#write-your-own-hamiltonian) |
| Periodic spin chain with couplings of your own | [`PeriodicSpinChain`][freefermions.PeriodicSpinChain] | [Recipes](recipes.md#periodic-spin-chain-with-your-own-couplings) |
| Ground state, and its energy | [`GaussianState.ground`][freefermions.GaussianState.ground], [`ground_state_energy`][freefermions.FermionicHamiltonian.ground_state_energy], [`expect`][freefermions.expect] | [Models and states](models-and-states.md#ground-state-of-a-chain) |
| Ground state of a periodic spin chain, and its parity | [`GaussianState.ground`][freefermions.GaussianState.ground] of a [`PeriodicSpinChain`][freefermions.PeriodicSpinChain], a chain with `pbc=True` | [Models and states](models-and-states.md#ground-state-of-a-periodic-chain) |
| Lowest levels of a chain, their states, and the state with some excitations | [`eigenenergies`][freefermions.FermionicHamiltonian.eigenenergies], [`eigenstates`][freefermions.FermionicHamiltonian.eigenstates], [`excited_state`][freefermions.FermionicHamiltonian.excited_state] | [Models and states](models-and-states.md#lowest-levels-and-their-states) |
| State with given correlations, as a product state, and mixtures | [`GaussianState.from_correlations`][freefermions.GaussianState.from_correlations], [`from_covariance`][freefermions.GaussianState.from_covariance], [`GaussianSum.mixture`][freefermions.GaussianSum.mixture] | [Models and states](models-and-states.md#start-from-a-product-state), [theory](../theory/gaussian-states.md#sums-of-gaussian-operators) |
| Fermions with chosen momenta | [`GaussianState.from_correlations`][freefermions.GaussianState.from_correlations] | [Recipes](recipes.md#fill-chosen-momenta) |
| XX, YY and ZZ correlations | [`xx`][freefermions.correlators.xx], [`yy`][freefermions.correlators.yy], [`zz`][freefermions.correlators.zz] | [Correlations](correlations.md#xx-correlations-of-a-ground-state) |
| Magnetization along $z$ | [`magnetization_z`][freefermions.correlators.magnetization_z] | [Correlations](correlations.md#zz-correlations-and-magnetization) |
| Magnetization along $x$ and $y$ of an ordered chain | [`magnetization_x`][freefermions.correlators.magnetization_x], [`magnetization_y`][freefermions.correlators.magnetization_y] | [Correlations](correlations.md#magnetization-along-x-and-y) |
| The same, from a state with all the spins along $x$ or $y$ | the same functions, with `H` and `tlist` | [Correlations](correlations.md#start-from-spins-along-x) |
| Thermal state | [`GaussianState.thermal`][freefermions.GaussianState.thermal], for a periodic spin chain [`GaussianSum.thermal`][freefermions.GaussianSum.thermal] | [Thermodynamics](thermodynamics.md#start-from-a-thermal-state) |
| Free energy, energy and entropy of a chain, and specific heat per site, at a temperature | [`free_energy`][freefermions.thermodynamics.free_energy], [`internal_energy`][freefermions.thermodynamics.internal_energy], [`entropy`][freefermions.thermodynamics.entropy], [`specific_heat`][freefermions.thermodynamics.specific_heat], [`log_partition_function`][freefermions.thermodynamics.log_partition_function] | [Thermodynamics](thermodynamics.md#free-energy-energy-and-entropy) |
| The same for a periodic spin chain | the same functions, with a [`PeriodicSpinChain`][freefermions.PeriodicSpinChain] | [Thermodynamics](thermodynamics.md#when-the-parity-of-a-periodic-chain-matters) |
| Entropy of a block of sites, or of the first sites | [`entropy_vn`][freefermions.quantum_info.entropy_vn] of [`GaussianState.ptrace`][freefermions.GaussianState.ptrace], [`entropy_profile`][freefermions.quantum_info.entropy_profile] | [Entropies](quantum-information.md#entropy-of-a-block-in-the-middle), [first sites](quantum-information.md#entropy-against-the-size-of-the-block) |
| Rényi entropy, entanglement spectrum | [`entropy_renyi`][freefermions.quantum_info.entropy_renyi], [`entanglement_spectrum`][freefermions.quantum_info.entanglement_spectrum] | [Entropies](quantum-information.md#renyi-entropies-and-entanglement-spectrum) |
| Rényi entropy of the spins of separate blocks | [`entropy_renyi_spin`][freefermions.quantum_info.entropy_renyi_spin] | [Entropies](quantum-information.md#two-separate-blocks-of-spins) |
| Mutual information of two blocks | [`entropy_mutual`][freefermions.quantum_info.entropy_mutual] | [Entropies](quantum-information.md#mutual-information-in-a-thermal-state) |
| Hamiltonian of the reduced state of a block | [`entanglement_hamiltonian`][freefermions.quantum_info.entanglement_hamiltonian] | [Entanglement Hamiltonian](entanglement-hamiltonian.md) |
| Relative entropy of two states | [`entropy_relative`][freefermions.quantum_info.entropy_relative] | [Distance between states](distance.md#two-temperatures) |
| Fidelity or overlap of two states, purity and parity of one | [`fidelity`][freefermions.quantum_info.fidelity], [`GaussianState.overlap`][freefermions.GaussianState.overlap], [`GaussianState.purity()`][freefermions.GaussianState.purity], `parity_expectation` | [Distance between states](distance.md#fidelity-of-two-ground-states), [theory](../theory/gaussian-states.md#parity-purity-and-overlap) |
| Quantum Fisher information, for a field, a rotation or any parameter | [`quantum_fisher_information`][freefermions.quantum_info.quantum_fisher_information] | [Distance between states](distance.md#quantum-fisher-information) |
| Magic of a state, the stabilizer entropy | [`stabilizer_entropy`][freefermions.quantum_info.stabilizer_entropy] | [Magic](magic.md) |
| Evolution after a quench | [`sesolve`][freefermions.dynamics.sesolve], or [`GaussianState.evolve`][freefermions.GaussianState.evolve] for one time | [Closed chains](dynamics.md#sudden-quench) |
| Evolution with a Hamiltonian that depends on time | [`sesolve`][freefermions.dynamics.sesolve] | [Closed chains](dynamics.md#anneal-across-the-critical-point) |
| Two halves in different states, joined at $t = 0$, and the energy current | [`GaussianState.thermal`][freefermions.GaussianState.thermal] or [`from_covariance`][freefermions.GaussianState.from_covariance], then [`sesolve`][freefermions.dynamics.sesolve] | [Recipes](recipes.md#two-halves-at-different-temperatures) |
| Quasienergies, states that repeat after a period, evolution over many periods | [`Floquet`][freefermions.Floquet], [`eigenstate`][freefermions.Floquet.eigenstate] | [Periodic drives](floquet.md) |
| Loss and gain of fermions, steady state | [`mesolve`][freefermions.dynamics.mesolve], [`steadystate`][freefermions.dynamics.steadystate], with [`fermion_loss`][freefermions.dynamics.fermion_loss] and [`fermion_gain`][freefermions.dynamics.fermion_gain] | [Loss and gain](mesolve.md), [a current](open-systems.md#a-current-between-two-ends) |
| Spins that jump from down to up, dephasing, a detector that clicks | [`mcsolve`][freefermions.dynamics.mcsolve], with [`spin_raising`][freefermions.dynamics.spin_raising] or [`dephasing`][freefermions.dynamics.dephasing] | [Detectors that click](mcsolve.md), [one site observed](open-systems.md#homodyne-detection-of-a-site) |
| Continuous monitoring: trajectories, homodyne current, averages | [`ssesolve`][freefermions.dynamics.ssesolve], with [`dephasing`][freefermions.dynamics.dephasing] | [Continuous monitoring](ssesolve.md), [homodyne detection](open-systems.md#homodyne-detection-of-a-site) |
| Measurement of a site, projective or weak | [`measure_occupation`][freefermions.measurement.measure_occupation] | [Measurements](measurements.md#one-site-of-a-chain) |
| Random configurations of all the sites | [`sample_occupations`][freefermions.measurement.sample_occupations] | [Measurements](measurements.md#samples-of-all-the-sites) |
| Distribution of the number of fermions, or of the magnetization, on some sites | [`full_counting_statistics`][freefermions.measurement.full_counting_statistics] | [Measurements](measurements.md#samples-of-all-the-sites) |

The XXZ chain and a field along $x$ on every site are not in the library: [they are not free fermions](models-and-states.md#good-to-know).
