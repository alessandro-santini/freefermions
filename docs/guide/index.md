# Guide

One page for each topic or solver, with examples that run if copied. The notation and the signs are in the [conventions](conventions.md).

| What you want to compute | Function | Page |
|---|---|---|
| Energies of the excitations of a chain | [`XYChain`][freefermions.XYChain], [`IsingChain`][freefermions.IsingChain] or [`KitaevChain`][freefermions.KitaevChain], then `energies` | [Models and states](models-and-states.md#excitation-energies-against-the-field) |
| The same for your own quadratic Hamiltonian | [`FermionicHamiltonian`][freefermions.FermionicHamiltonian] | [Models and states](models-and-states.md#write-your-own-hamiltonian) |
| Ground state, and its energy | [`GaussianState.ground`][freefermions.GaussianState.ground], [`expect`][freefermions.expect] | [Models and states](models-and-states.md#ground-state-of-a-chain) |
| Ground state of a ring, and its parity | [`ground_state_energy_and_parity`][freefermions.ground_state_energy_and_parity] | [Models and states](models-and-states.md#ground-state-of-a-periodic-chain) |
| State with given correlations, as a product state, and mixtures | [`GaussianState.from_correlations`][freefermions.GaussianState.from_correlations], [`from_covariance`][freefermions.GaussianState.from_covariance], [`GaussianSum.mixture`][freefermions.GaussianSum.mixture] | [Models and states](models-and-states.md#start-from-a-product-state) |
| XX and ZZ correlations | [`xx`][freefermions.correlators.xx], [`zz`][freefermions.correlators.zz] | [Correlations](correlations.md#xx-correlations-of-a-ground-state) |
| Magnetization along $z$ | [`magnetization_z`][freefermions.correlators.magnetization_z] | [Correlations](correlations.md#zz-correlations-and-magnetization) |
| Thermal state | [`GaussianState.thermal`][freefermions.GaussianState.thermal], on a ring [`GaussianSum.thermal`][freefermions.GaussianSum.thermal] | [Thermodynamics](thermodynamics.md#start-from-a-thermal-state) |
| Free energy, energy, entropy and specific heat at a temperature | [`free_energy`][freefermions.thermodynamics.free_energy], [`internal_energy`][freefermions.thermodynamics.internal_energy], [`entropy`][freefermions.thermodynamics.entropy], [`specific_heat`][freefermions.thermodynamics.specific_heat], [`log_partition_function`][freefermions.thermodynamics.log_partition_function] | [Thermodynamics](thermodynamics.md#free-energy-energy-and-entropy) |
| The same for a ring of spins | [`parity_sector_hamiltonians`][freefermions.parity_sector_hamiltonians], then the functions with the prefix [`projected_`][freefermions.thermodynamics.projected_free_energy] | [Thermodynamics](thermodynamics.md#when-the-parity-of-a-periodic-chain-matters) |
| Entropy of a block of sites, or of the first sites | [`entropy_vn`][freefermions.quantum_info.entropy_vn] of [`GaussianState.ptrace`][freefermions.GaussianState.ptrace], [`entropy_profile`][freefermions.quantum_info.entropy_profile] | [Quantum information](quantum-information.md#entropy-against-the-size-of-the-block) |
| Rényi entropy, entanglement spectrum | [`entropy_renyi`][freefermions.quantum_info.entropy_renyi], [`entanglement_spectrum`][freefermions.quantum_info.entanglement_spectrum] | [Theory](../theory/quantum-information.md#entanglement-spectrum-and-renyi-entropies) |
| Mutual information of two blocks | [`entropy_mutual`][freefermions.quantum_info.entropy_mutual] | [Quantum information](quantum-information.md#mutual-information-in-a-thermal-state) |
| Fidelity or overlap of two states, purity and parity of one | [`fidelity`][freefermions.quantum_info.fidelity], [`GaussianState.overlap`][freefermions.GaussianState.overlap], [`GaussianState.purity`][freefermions.GaussianState.purity], `parity_expectation` | [Quantum information](quantum-information.md#distance-between-two-states) |
| Evolution after a quench | [`sesolve`][freefermions.dynamics.sesolve], or [`GaussianState.evolve`][freefermions.GaussianState.evolve] for one time | [Dynamics](dynamics.md#sudden-quench) |
| Evolution with a Hamiltonian that depends on time | [`sesolve`][freefermions.dynamics.sesolve] | [Dynamics](dynamics.md#anneal-across-the-critical-point) |
| Quasienergies, and evolution over many periods of a drive | [`Floquet`][freefermions.Floquet] | [Dynamics](dynamics.md#periodic-drive) |
| Loss and gain of fermions, steady state | [`mesolve`][freefermions.dynamics.mesolve], [`steadystate`][freefermions.dynamics.steadystate], with [`fermion_loss`][freefermions.dynamics.fermion_loss] and [`fermion_gain`][freefermions.dynamics.fermion_gain] | [Open systems](open-systems.md#a-current-between-two-ends) |
| Decay of the spins, dephasing, a detector that clicks | [`mcsolve`][freefermions.dynamics.mcsolve], with [`spin_decay`][freefermions.dynamics.spin_decay] or [`dephasing`][freefermions.dynamics.dephasing] | [Open systems](open-systems.md#homodyne-detection-of-a-site), [theory](../theory/quantum-trajectories.md) |
| Continuous monitoring: trajectories, homodyne current, averages | [`ssesolve`][freefermions.dynamics.ssesolve], with [`dephasing`][freefermions.dynamics.dephasing] | [Continuous monitoring](ssesolve.md), [homodyne detection](open-systems.md#homodyne-detection-of-a-site) |
| Measurement of a site, projective or weak | [`measure_occupation`][freefermions.measurement.measure_occupation] | [Example](../example/monitored_chain.md), [theory](../theory/measurements.md) |
| Random configurations of all the sites | [`sample_occupations`][freefermions.measurement.sample_occupations] | [Theory](../theory/measurements.md#sampling-of-all-the-sites) |
