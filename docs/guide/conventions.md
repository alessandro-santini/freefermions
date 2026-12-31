---
description: "Signs, units and names in freefermions: the Hamiltonians, the parity, the momenta, the correlation matrices and the rates of the jump operators."
---

# Conventions

Everywhere $\hbar = k_B = 1$. $\sigma^x_i$, $\sigma^y_i$ and $\sigma^z_i$ are the Pauli matrices, with eigenvalues $\pm 1$ and no factors 1/2.

| Chain | Hamiltonian |
|---|---|
| `XYChain` | $H = -\sum_i ( J_x \, \sigma^x_i \sigma^x_{i+1} + J_y \, \sigma^y_i \sigma^y_{i+1} ) - h \sum_i \sigma^z_i$ |
| `IsingChain` | $H = -J \sum_i \sigma^x_i \sigma^x_{i+1} - h \sum_i \sigma^z_i$ |
| `LongRangeKitaevChain` | $H = -\sum_{i<j} J_{ij} \, \sigma^x_i ( \prod_{i<k<j} \sigma^z_k ) \sigma^x_j - h \sum_i \sigma^z_i$, with $J_{ij} = J / (N_\alpha \, \text{distance}^\alpha)$, where $N_\alpha$ is the sum of $1 / \text{distance}^\alpha$ from the first site to the others, or 1 with `kac_normalize=False`<br>With `pbc=True` the distance and the product are those of the shorter path |
| `FermionicHamiltonian` | $H = \sum_{ij} A_{ij} ( c^\dagger_i c_j - c_j c^\dagger_i ) + \sum_{ij} ( B_{ij} \, c^\dagger_i c^\dagger_j + B^*_{ij} \, c_j c_i )$ |

- **Fermions.** $\sigma^z_i = 1 - 2 n_i$ with $n_i = c^\dagger_i c_i$: $\sigma^z_i = +1$ is an empty site, and a spin down is a fermion.
- **Energies.** `H.energies` holds $\varepsilon_k \ge 0$, with $H = \sum_k \varepsilon_k (2 n_k - 1)$: one excitation costs $2 \varepsilon_k$, which is in `H.excitation_energies`.
- **Parity.** `parity=0` is an even number of fermions, $\prod_i \sigma^z_i = 1$, and `parity=1` an odd one. The chains are open, unless you pass `pbc=True`: then they return a `PeriodicSpinChain`, with the Hamiltonians of the two parities, `H.even` and `H.odd`. Each of the two has the attribute `parity`, 0 or 1, and acts only on the states of that parity: with the other states there is an error. For all the other Hamiltonians `parity` is `None`.
- **Momenta.** In a uniform periodic spin chain $c_j = \frac{1}{\sqrt{L}} \sum_k e^{i k j} c_k$, with $k = (2n + 1) \pi / L$ for an even number of fermions, $k = 2 \pi n / L$ for an odd one, and $n = 0, \dots, L - 1$: see the [theory](../theory/models.md#momenta-of-the-uniform-chain).
- **Correlation matrices.** `state.G[i, j]` is $\langle c^\dagger_j c_i \rangle$ and `state.F[i, j]` is $\langle c_j c_i \rangle$.
- **Majorana operators.** $\gamma_{2j} = c_j + c^\dagger_j$ and $\gamma_{2j+1} = i \, (c^\dagger_j - c_j)$. `state.covariance` is the [covariance matrix](../theory/gaussian-states.md#covariance-matrix) $M$, with $\langle \gamma_m \gamma_n \rangle = \delta_{mn} + i M_{mn}$.
- **Entropies** use the natural logarithm.
- **Fidelity** is $\mathrm{Tr} \sqrt{ \sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1} }$, without the square: $|\langle \psi_1 | \psi_2 \rangle|$ for pure states.
- **Rates.** A jump operator contains the square root of its rate $g$. `fermion_loss` is $\sqrt{g} \, c_i$, and alone it gives $\frac{d}{dt} \langle n_i \rangle = -g \langle n_i \rangle$. `fermion_gain` is $\sqrt{g} \, c^\dagger_i$, with $\frac{d}{dt} \langle n_i \rangle = g \, (1 - \langle n_i \rangle)$. `spin_raising` is $\sqrt{g} \, \sigma^+_i$, from spin down to spin up, the state of lower energy for a field $h > 0$. `dephasing` is $\sqrt{g} \, n_i$: $\langle c^\dagger_i c_j \rangle$ with another site $j$ decays as $e^{-g t / 2}$.
