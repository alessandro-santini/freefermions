---
description: The quantities that freefermions computes and the derivations of its formulas, with the conventions and a table of the symbols.
---

# Theory

The library computes the ground states and the thermal states of spin chains that map to free fermions, the reduced states of a part of the chain, their spin correlations and entanglement entropy, and the evolution of pure and mixed states, for example after a quench or along a ramp. The states are fermionic Gaussian states, so that every quantity follows from matrices of size $L$ or $2L$, where $L$ is the number of sites. These pages define the quantities and derive the formulas that the library uses.

## Pages

- [Hamiltonians](hamiltonians.md): quadratic Hamiltonians, the Bogoliubov transformation, zero modes, the computation of the modes, and the Jordan-Wigner transformation.
- [Models](models.md): the XY chain, the long-range Kitaev chain, periodic boundaries and parity.
- [Gaussian states](gaussian-states.md): the correlation matrices, the covariance matrix and the Gaussian states, thermal states, parity, purity, overlap and partial trace, and the sums of Gaussian operators, as the thermal state of a periodic chain.
- [Correlations](correlations.md): Wick's theorem and spin correlations.
- [Thermodynamics](thermodynamics.md): partition function, free energy, internal energy, entropy and specific heat, also for periodic spin chains.
- [Quantum information](quantum-information.md): entanglement entropy, spectrum and Hamiltonian, Rényi entropies, mutual information, relative entropy, fidelity, quantum Fisher information and stabilizer entropy.
- [Time evolution](time-evolution.md): quenches and ramps, the evolution of the covariance matrix of any Gaussian state, and Hamiltonians that depend on time.
- [Periodic drives](periodic-drives.md): quasienergies and modes of one period, and evolution over many periods.
- [Lindblad equation](open-systems.md): loss and gain of fermions, the solution and the steady state, and the raising of a spin.
- [Quantum trajectories](quantum-trajectories.md): open systems with the raising of a spin on any site, or with dephasing.
- [Measurements](measurements.md): the state after a measurement of the occupation of a site, projective or weak, the continuous monitoring of the sites, the sampling of all of them, and the distribution of the number of fermions.

## Conventions

- The Hamiltonian is $H = \sum_{ij} A_{ij} (c^\dagger_i c_j - c_j c^\dagger_i)$ $+ \sum_{ij} (B_{ij} c^\dagger_i c^\dagger_j + B^*_{ij} c_j c_i)$, with $A$ Hermitian and $B$ antisymmetric. It is equal to $\sum_k \varepsilon_k (2 n_k - 1)$, where $n_k$ is the number of quasiparticles in the mode $k$: one excitation costs $2 \varepsilon_k$, and the attribute `energies` holds $\varepsilon_k$.
- Spins and fermions are related by $c_i = (\prod_{k<i} \sigma^z_k) \, \sigma^+_i$ and $\sigma^z_i = 1 - 2 c^\dagger_i c_i$: a spin down is a fermion.
- The parity is $P = \prod_i \sigma^z_i$. The argument `parity` is 0 for the even sector, $P = 1$, and 1 for the odd sector, $P = -1$. With periodic boundaries the Hamiltonian depends on the parity.
- The correlation matrices are $G_{ij} = \langle c^\dagger_j c_i \rangle$ and $F_{ij} = \langle c_j c_i \rangle$, in this order of the indices.
- The Majorana operators are $a_j = c_j + c^\dagger_j$ and $b_j = i (c^\dagger_j - c_j)$. We call them $\gamma_0, \gamma_1, \dots$ in the order $a_0, b_0, a_1, b_1, \dots$. Their covariance matrix $M$ is defined by $\langle \gamma_m \gamma_n \rangle = \delta_{mn} + i M_{mn}$.
- In the time evolution $\hbar = 1$.
- The entropies use the natural logarithm.

## Symbols

| Symbol | Meaning | Defined in |
|---|---|---|
| $L$ | number of sites, $i = 0, \dots, L-1$ | [Hamiltonians](hamiltonians.md#quadratic-hamiltonians) |
| $c_i$, $c^\dagger_i$ | fermionic operators on the site $i$ | [Hamiltonians](hamiltonians.md#quadratic-hamiltonians) |
| $H$, $A$, $B$ | quadratic Hamiltonian and its matrices | [Hamiltonians](hamiltonians.md#quadratic-hamiltonians) |
| $\mathcal{H}$ | Bogoliubov-de Gennes matrix of $H$ | [Hamiltonians](hamiltonians.md#quadratic-hamiltonians) |
| $\pm\varepsilon_k$ | eigenvalues of $\mathcal{H}$, with $\varepsilon_k \ge 0$ | [Hamiltonians](hamiltonians.md#quadratic-hamiltonians) |
| $U$, $V$ | blocks of the eigenvectors of $\mathcal{H}$ with the eigenvalues $\varepsilon_k$ | [Hamiltonians](hamiltonians.md#quadratic-hamiltonians) |
| $E_0$ | energy of the vacuum, $-\sum_k \varepsilon_k$ | [Hamiltonians](hamiltonians.md#quadratic-hamiltonians) |
| $\Psi$ | column vector of the $c_i$ and the $c^\dagger_i$ | [Hamiltonians](hamiltonians.md#bogoliubov-transformation) |
| $w_k$, $\bar{w}_k$ | eigenvector of $\mathcal{H}$ with the eigenvalue $\varepsilon_k$, and its partner | [Hamiltonians](hamiltonians.md#bogoliubov-transformation) |
| $R$, $E$ | matrix of all the eigenvectors of $\mathcal{H}$, and diagonal matrix of its eigenvalues | [Hamiltonians](hamiltonians.md#bogoliubov-transformation) |
| $\eta_k$, $n_k$ | quasiparticle operators, and their occupations $\eta^\dagger_k \eta_k$ | [Hamiltonians](hamiltonians.md#bogoliubov-transformation) |
| $\lvert 0 \rangle$ | Bogoliubov vacuum | [Hamiltonians](hamiltonians.md#bogoliubov-transformation) |
| $\phi_k$, $\psi_k$ | sum and difference of the two halves of $w_k$ | [Hamiltonians](hamiltonians.md#computing-the-modes) |
| $\mathcal{C}$ | real $L \times L$ matrix whose singular values are the $\varepsilon_k$, $A - B$ for real $A$ and $B$ | [Hamiltonians](hamiltonians.md#computing-the-modes) |
| $\mathcal{X}$, $O$ | $\mathcal{H}$ as a real antisymmetric matrix, and the orthogonal matrix that gives $\mathcal{C}$ from it | [Hamiltonians](hamiltonians.md#computing-the-modes) |
| $\sigma^x_i$, $\sigma^y_i$, $\sigma^z_i$, $\sigma^\pm_i$ | Pauli matrices of the site $i$, and $\sigma^\pm_i = (\sigma^x_i \pm i \sigma^y_i)/2$ | [Hamiltonians](hamiltonians.md#jordan-wigner-transformation) |
| $K_i$ | Jordan-Wigner string, $\prod_{k<i} \sigma^z_k$ | [Hamiltonians](hamiltonians.md#jordan-wigner-transformation) |
| $J^x_i$, $J^y_i$, $h_i$ | couplings and field of the XY chain | [Models](models.md#xy-chain) |
| $J_{ij}$, $J$, $\alpha$, $d_{ij}$ | long-range couplings, their strength and exponent, and distance of two sites | [Models](models.md#long-range-kitaev-chain) |
| $H_{\text{Ising}}$, $H_{\text{Kitaev}}$ | long-range spin chains without and with the string | [Models](models.md#long-range-kitaev-chain) |
| $P$ | fermion parity, $\prod_i \sigma^z_i$ | [Models](models.md#periodic-boundaries-and-parity) |
| $p$, $H^{(p)}$ | parity sector, 0 or 1, and its quadratic Hamiltonian | [Models](models.md#boundary-bond) |
| $p_0$ | parity of the vacuum, 0 or 1 | [Models](models.md#parity-of-the-eigenstates) |
| $k$, $c_k$ | momentum, and fermionic operator with this momentum | [Models](models.md#momenta-of-the-uniform-chain) |
| $A(k)$, $B(k)$, $\varepsilon(k)$ | elements of $\mathcal{H}$ and energy at the momentum $k$ | [Models](models.md#momenta-of-the-uniform-chain) |
| $G$, $F$ | normal and anomalous correlation matrices | [Gaussian states](gaussian-states.md#correlation-matrices) |
| $C$ | matrix of the correlations of $\Psi$, $\langle \Psi_a \Psi^\dagger_b \rangle$ | [Gaussian states](gaussian-states.md#correlation-matrices) |
| $a_j$, $b_j$, $\gamma_m$ | Majorana operators, and all of them in one list | [Gaussian states](gaussian-states.md#covariance-matrix) |
| $M$, $\Gamma$ | covariance matrix, and $\Gamma = i M$ | [Gaussian states](gaussian-states.md#covariance-matrix) |
| $\rho$, $W$, $Z(W)$ | Gaussian state, the matrix that defines it, and its normalization | [Gaussian states](gaussian-states.md#gaussian-states) |
| $\pm z_q$, $w_q$ | eigenvalues of $W$, and eigenvectors with the eigenvalues $-z_q$ | [Gaussian states](gaussian-states.md#gaussian-states) |
| $d_q$ | fermionic modes of a Gaussian state | [Gaussian states](gaussian-states.md#gaussian-states) |
| $\pm\lambda_q$ | eigenvalues of $\Gamma$, or of $\Gamma_\ell$ for a block; $\lambda_q$ is a singular value of $M$ or of $M_\ell$ | [Gaussian states](gaussian-states.md#covariance-matrices-of-states) |
| $\gamma$, $D$ | column vector of the $\gamma_m$, and matrix of the relation $\Psi = D \gamma$ | [Gaussian states](gaussian-states.md#occupations-of-the-quasiparticles) |
| $y_k$ | components of $w_k$ on the Majorana operators, $2 D^\dagger w_k$ | [Gaussian states](gaussian-states.md#occupations-of-the-quasiparticles) |
| $\beta$ | inverse temperature | [Gaussian states](gaussian-states.md#gaussian-states) |
| $I$, $\gamma_I$, $M_I$ | set of indices of Majorana operators, their ordered product, and block of $M$ | [Gaussian states](gaussian-states.md#overlap) |
| $\mathcal{M}$ | $4L \times 4L$ matrix whose Pfaffian gives the overlap of two states | [Gaussian states](gaussian-states.md#overlap) |
| $\mathcal{S}$, $\rho_{\mathcal{S}}$, $M_{\mathcal{S}}$ | set of sites, their reduced state, and its covariance matrix | [Gaussian states](gaussian-states.md#partial-trace) |
| $a_j$, $b_j$, $\rho_j$ | coefficients and Gaussian states of a sum, whose terms are $a_j \rho_j + b_j P \rho_j$ | [Gaussian states](gaussian-states.md#sums-of-gaussian-operators) |
| $\bar{I}$, $\mathrm{sgn}(\bar{I}, I)$ | the indices that are not in $I$, and sign of the permutation that lists first $\bar{I}$ and then $I$ | [Gaussian states](gaussian-states.md#averages-with-the-parity) |
| $N$ | averages of two Majorana operators with $P$, or derivatives of $\mathrm{Pf} \, M$ | [Gaussian states](gaussian-states.md#two-operators) |
| $K$, $\lambda$, $\lambda'$ | form of $M$ with the singular values $\lambda_q$ in two blocks, their diagonal matrix, and that of the products of all of them but one | [Gaussian states](gaussian-states.md#two-operators) |
| $T(\theta)$, $T_r$, $\rho_\theta$ | average as a function of the factor $\theta$ of each quasiparticle, its part with $r$ quasiparticles, and the Gaussian state that gives it | [Gaussian states](gaussian-states.md#low-temperature) |
| $g$, $\theta_j$ | sum of the $g_k = e^{-2 \beta \varepsilon_k}$, and the four values of $\theta$ | [Gaussian states](gaussian-states.md#low-temperature) |
| $f_r$, $Y$ | linear combinations of the $\gamma_m$, and matrix of their averages | [Correlations](correlations.md#wicks-theorem) |
| $\mathrm{Pf}$ | Pfaffian | [Correlations](correlations.md#wicks-theorem) |
| $d$ | distance $j - i$ of two spins | [Correlations](correlations.md#spin-correlations) |
| $h_x$, $h_y$, $H'$ | field on the last site of a chain, and the Hamiltonian where one more spin replaces it | [Correlations](correlations.md#magnetization-along-x-and-y) |
| $Z$, $\mathcal{F}$, $S$, $C_V$ | partition function, free energy, entropy and heat capacity | [Thermodynamics](thermodynamics.md#quadratic-hamiltonians) |
| $Z_p$ | partition function of the parity sector $p$ of a periodic chain | [Thermodynamics](thermodynamics.md#periodic-spin-chains) |
| $e_k$, $g_k$ | half the energy of an excitation above the lowest state of a sector, and $e^{-2 \beta e_k}$ | [Thermodynamics](thermodynamics.md#projection-on-a-sector) |
| $Z_+$, $Z_-$ | sums of the products of an even and of an odd number of factors $g_k$ | [Thermodynamics](thermodynamics.md#adding-the-modes-one-at-a-time) |
| $S_a$, $u_a$, $v_a$, $r_a$ | entropy, average and variance of the energy, and probability of a set $a$ of states | [Thermodynamics](thermodynamics.md#adding-the-modes-one-at-a-time) |
| $\Delta$ | distance of the lowest energies of the two sectors | [Thermodynamics](thermodynamics.md#degenerate-levels) |
| $\ell$, $S_\ell$ | number of sites of a block, and its entropy | [Quantum information](quantum-information.md#entanglement-entropy) |
| $M_\ell$, $\Gamma_\ell$ | restrictions of $M$ and $\Gamma$ to the block | [Quantum information](quantum-information.md#entanglement-entropy) |
| $p_q$ | probability that the mode $q$ is empty, $(1 + \lambda_q)/2$ | [Quantum information](quantum-information.md#entanglement-entropy) |
| $\rho_\ell$, $W_\ell$ | reduced density matrix of the block, and the matrix that defines it | [Quantum information](quantum-information.md#reduced-density-matrix) |
| $i_0$, $\tilde{c}_i$ | first site of a block, and fermions of the block alone | [Quantum information](quantum-information.md#other-blocks-and-the-string) |
| $H_E$ | entanglement Hamiltonian, $-\ln \rho$ without its constant | [Quantum information](quantum-information.md#entanglement-hamiltonian) |
| $r$, $v$ | distance from the cut, and velocity of the excitations | [Quantum information](quantum-information.md#a-critical-chain-cut-in-two) |
| $S_\alpha$ | Rényi entropy of order $\alpha$ | [Quantum information](quantum-information.md#renyi-entropies) |
| $x_q$ | ratio of the two probabilities of the mode $q$, $(1 - p_q)/p_q$ | [Quantum information](quantum-information.md#renyi-entropies) |
| $\mathcal{S}$, $n$, $o_j$, $x_j$ | sites in $n$ separate blocks, parity of the number of operators in the block $j$, and its sign in a determinant | [Quantum information](quantum-information.md#renyi-entropy-of-separate-blocks-of-spins) |
| $\mathcal{B}_o$, $M_o$, $D_o$, $X$ | sites between the blocks that are in the string, and the matrices of the determinants | [Quantum information](quantum-information.md#renyi-entropy-of-separate-blocks-of-spins) |
| $\mathcal{A}$, $\mathcal{B}$ | two sets of sites | [Quantum information](quantum-information.md#mutual-information) |
| $S(\rho_1 \Vert \rho_2)$, $n_q$ | relative entropy of two states, and occupations in $\rho_1$ of the modes of $\rho_2$ | [Quantum information](quantum-information.md#relative-entropy) |
| $f$, $\mathcal{N}$, $\sigma_j$ | fidelity of two states, the matrix that gives it, and its singular values | [Quantum information](quantum-information.md#fidelity) |
| $F_Q$, $\theta$, $\partial$ | quantum Fisher information, the parameter of a family of states, and the derivative with respect to it | [Quantum information](quantum-information.md#quantum-fisher-information) |
| $g_a$, $\lvert a \rangle$ | the $2L$ eigenvalues and eigenvectors of $\Gamma$ | [Quantum information](quantum-information.md#quantum-fisher-information) |
| $\mathcal{H}_1$ | Bogoliubov-de Gennes matrix of the Hamiltonian $H_1$ that multiplies $\theta$ | [Quantum information](quantum-information.md#quantum-fisher-information) |
| $S^{\mathrm{stab}}_\alpha$, $p_I$ | stabilizer entropy of order $\alpha$, and probability of the string $\gamma_I$ | [Quantum information](quantum-information.md#stabilizer-entropy) |
| $\mathcal{K}$ | matrix that gives the probabilities of the strings, $M (1 + M)^{-1}$ | [Quantum information](quantum-information.md#sampling-of-the-strings) |
| $H_0$, $H_1$ | Hamiltonians before and after a quench, or at the ends of a ramp | [Time evolution](time-evolution.md) |
| $T$, $s(t)$ | duration and schedule of a ramp | [Time evolution](time-evolution.md#ramp) |
| $\mathcal{U}(t)$ | propagator | [Time evolution](time-evolution.md#evolution-of-the-quasiparticles) |
| $Q(t)$ | propagator on the Majorana operators, real and orthogonal | [Time evolution](time-evolution.md#evolution-of-the-covariance-matrix) |
| $N(t)$ | generator of $Q(t)$, real and antisymmetric | [Time evolution](time-evolution.md#equation-for-the-majorana-operators) |
| $dt$, $N_1$, $N_2$, $\Omega_1$, $\Omega_2$, $r_\pm$ | length of a step, values of $N(t)$ in it, exponents of the step, and their coefficients | [Time evolution](time-evolution.md#one-step) |
| $T$, $\mathcal{U}_T$, $Q_T$ | period of a drive, and the propagators $\mathcal{U}$ and $Q$ of one period | [Periodic drives](periodic-drives.md) |
| $\mu_k$, $\theta_k$ | half the quasienergy of an excitation, and its phase $2 \mu_k T$ in one period | [Periodic drives](periodic-drives.md#quasienergies) |
| $\mathcal{V}(t)$, $\mathcal{V}$ | propagator of the many-body states, and its value after one period | [Time evolution](time-evolution.md#evolution-of-the-quasiparticles) |
| $H_F$ | constant Hamiltonian with the modes of a periodic drive | [Periodic drives](periodic-drives.md#phase-of-the-many-body-states) |
| $\theta_h$ | angle $2 h t_2$ of the field in an Ising chain driven in two steps | [Periodic drives](periodic-drives.md#modes-at-0-and-at-pit) |
| $X_0$, $X_\pi$ | Cayley transforms of $Q_T$ | [Periodic drives](periodic-drives.md#computing-the-modes) |
| $L_k$, $u_{kj}$, $v_{kj}$, $l_{km}$ | jump operators, and their components on the $c_j$, on the $c^\dagger_j$ and on the $\gamma_m$ | [Lindblad equation](open-systems.md) |
| $f$, $H_{\text{int}}$ | mode of the environment, and its interaction with the chain | [Lindblad equation](open-systems.md#the-state-stays-gaussian) |
| $\mathcal{J}$ | matrix of the jump operators, $\sum_k l_{km} l^*_{kn}$ | [Lindblad equation](open-systems.md#equation-for-the-covariance-matrix) |
| $X$ | generator of the evolution of $M$ in an open system, $N - 2 \, \mathrm{Re} \, \mathcal{J}$ | [Lindblad equation](open-systems.md#equation-for-the-covariance-matrix) |
| $Q(t) = e^{Xt}$, $M_0(t)$ | propagator of an open system, no longer orthogonal, and covariance matrix that evolves from $M = 0$ | [Lindblad equation](open-systems.md#solution) |
| $M_\infty$, $r$ | covariance matrix of the steady state, and smallest decay rate | [Lindblad equation](open-systems.md#steady-state) |
| $\mathcal{R}$ | sum of the $L^\dagger_k L_k$, whose average is the total rate of the jumps | [Quantum trajectories](quantum-trajectories.md) |
| $\mathcal{E}(t)$ | propagator without jumps, a complex matrix that is not unitary | [Quantum trajectories](quantum-trajectories.md#solution-without-jumps) |
| $\mathcal{Y}_1(t)$, $\mathcal{Y}_2(t)$ | real and imaginary part of $\mathcal{E}(t) \, (1 + iM)$ | [Quantum trajectories](quantum-trajectories.md#solution-without-jumps) |
| $p(t)$, $\xi$ | probability of no jump until the time $t$, and the random number that gives the time of the jump | [Quantum trajectories](quantum-trajectories.md#time-of-the-jumps) |
| $y_m$ | averages $\langle \gamma_m L_k \rangle$ before the jump $k$ | [Quantum trajectories](quantum-trajectories.md#state-after-a-jump) |
| $o_i$ | outcome of the measurement of $\sigma^z_i$, 1 or $-1$ | [Measurements](measurements.md) |
| $\Pi_i$ | projector on the states with $\sigma^z_i = o_i$ | [Measurements](measurements.md#state-after-a-measurement) |
| $\rho'$, $M'$ | state after a measurement, and its covariance matrix | [Measurements](measurements.md) |
| $X(u)$ | matrix with the free element $u$ whose Pfaffian gives the averages in $\rho'$ | [Measurements](measurements.md#state-after-a-measurement) |
| $s$, $\zeta$ | strength of a weak measurement, and $\zeta = o_i s$ | [Measurements](measurements.md#weak-measurements) |
| $\Pi_i(\zeta)$ | operator of a weak measurement, $(1 + \zeta \sigma^z_i)/2$ | [Measurements](measurements.md#weak-measurements) |
| $\rho_+$, $\rho_-$ | parts of $\rho$ that commute and anticommute with $\sigma^z_i$ | [Measurements](measurements.md#average-over-the-outcomes) |
| $y$, $A(y)$ | record of $\sigma^z_i$ for a site that is monitored for the time $dt$, and operator that acts on the state | [Measurements](measurements.md#measurement-for-a-time-dt) |
| $o$, $x$ | value of $\sigma^z_i$ in the average of $y$, and $x = \sqrt{g} \, y$ | [Measurements](measurements.md#measurement-for-a-time-dt) |
| $n_i$, $dY$ | occupation $c^\dagger_i c_i$, and record of the operator $\sqrt{g} \, n_i$ | [Measurements](measurements.md#the-limit-of-short-times) |
| $g_j$, $dW^z_j$, $dW_j$ | rate of the monitoring of the site $j$, and increments of the Wiener processes in the two records | [Measurements](measurements.md#the-limit-of-short-times) |
| $e_m$, $P_j$, $J_j$ | unit vector, projector on the two indices of the site $j$, and the matrix of $\sigma^z_j$ | [Measurements](measurements.md#the-limit-of-short-times) |
| $f(\rho)$, $\mathcal{L}_H$, $\mathcal{L}_g$ | function of the state, and generators of its change due to $H$ and to the measurements | [Measurements](measurements.md#steps-with-the-hamiltonian) |
| $M_o$ | covariance matrix of the state with all the outcomes $o_0, \dots, o_{L-1}$ | [Measurements](measurements.md#sampling-of-all-the-sites) |
| $p_n$, $J$, $\mu_j$ | probability of $n$ fermions on some sites, sum of the $J_j$ of these sites, and eigenvalues of $J^{-1} M_{\mathcal{S}}$, one for each equal pair | [Measurements](measurements.md#number-of-fermions-on-some-sites) |
| $S$, $T$, $\mathcal{Q}$, $\mathcal{D}$ | $1 - 2 G_{\mathcal{S}}$ and $-2 F_{\mathcal{S}}$, change of basis, and the real matrix with the eigenvalues $\mu_j$ | [Measurements](measurements.md#number-of-fermions-on-some-sites) |

Some letters have more than one meaning:

- $\alpha$ is the exponent of the long-range couplings, and the order of a Rényi or stabilizer entropy.
- $\mu_k$ is half a [quasienergy](periodic-drives.md#quasienergies), and $\mu_j$ an eigenvalue in the section on the [number of fermions](measurements.md#number-of-fermions-on-some-sites).
- $\sigma$ with an upper index is a Pauli matrix, and $\sigma_j$ is a singular value of $\mathcal{N}$.
- $p$ is a parity sector, and the probability of an outcome in the page on the [measurements](measurements.md#precision). $p(t)$ is the probability of no jump in an [open system](quantum-trajectories.md#solution-without-jumps). $p_q$, with the index of a mode, $p_I$, with a set of indices, and $p_n$, with a number of fermions, are probabilities too.
- $\xi$ is the random number that gives the time of a [jump](quantum-trajectories.md#time-of-the-jumps), and the noise in the record of a [site that is monitored](measurements.md#measurement-for-a-time-dt).
- $s$ is the schedule of a ramp, the strength of a [weak measurement](measurements.md#weak-measurements), an index in the page on the [correlations](correlations.md), and an auxiliary variable in the section on the [product of Gaussian states](quantum-information.md#product-of-gaussian-states).
- $S$ is an entropy, a symmetric matrix in the section on the [rounding errors](time-evolution.md#rounding-errors), and $1 - 2 G_{\mathcal{S}}$ in that on the [number of fermions](measurements.md#number-of-fermions-on-some-sites).
- $X$ is the generator of an open system, and the matrix of the signs $x_j$ in the entropy of [separate blocks of spins](quantum-information.md#renyi-entropy-of-separate-blocks-of-spins), $X_0$ and $X_\pi$ are Cayley transforms of $Q_T$, and $X(u)$ is a matrix with a free element in the page on the [measurements](measurements.md#state-after-a-measurement).
- $f$ is the fidelity of two states, and a mode of the environment in the page on the [Lindblad equation](open-systems.md#the-state-stays-gaussian). $f_k$ and $g_k$ are singular vectors, and $z$ is an eigenvector, in the section on [computing the modes](hamiltonians.md#computing-the-modes).
- $g$ is a rate in the pages on the [Lindblad equation](open-systems.md) and on the [measurements](measurements.md#continuous-monitoring), and a coupling in the [driven Ising chain](periodic-drives.md#modes-at-0-and-at-pit). In the page on the [thermodynamics](thermodynamics.md#projection-on-a-sector) $g_k = e^{-2 \beta e_k}$, where $e_k$ can be negative. In the section on the [low temperature](gaussian-states.md#low-temperature) of a sum $g_k = e^{-2 \beta \varepsilon_k}$, and $g$ is the sum of the $g_k$. In the section on the [quantum Fisher information](quantum-information.md#quantum-fisher-information) $g_a$ is an eigenvalue of $\Gamma$.
- $r$ is the smallest decay rate of an open system, the distance from the cut of a [critical chain](quantum-information.md#a-critical-chain-cut-in-two), the vector of a reflection in the section on [computing the modes](hamiltonians.md#computing-the-modes), the number of indices of a set $I$, and the rotation of one site in the [driven Ising chain](periodic-drives.md#modes-at-0-and-at-pit). $r_\pm$ and $r_a$ have an index.
- $T$ is the duration of a ramp or of an evolution, the period of a drive, a function of $\theta$ in the section on the [low temperature](gaussian-states.md#low-temperature) of a sum, and a matrix in the sections on the [state after a measurement](measurements.md#state-after-a-measurement) and on the [number of fermions](measurements.md#number-of-fermions-on-some-sites).
- $u$ and $v$ are the halves of a vector $w$. $u_{kj}$ and $v_{kj}$ are the components of a jump operator, $u_a$ and $v_a$ the average and the variance of the energy, and in $X(u)$ they are an element and a block. In the page on the [measurements](measurements.md#precision) $v$ is also a small deviation.
- $w$ is an eigenvector of $\mathcal{H}$, of $W$ and, in the section on the [modes that are not damped](open-systems.md#modes-that-are-not-damped), of $X$.
- $Y$ is the matrix of the averages in [Wick's theorem](correlations.md#wicks-theorem), and $Y_n$ are the terms of the series of $M_0(t)$.
- $O$ is an orthogonal matrix, and an operator in the page on the [Lindblad equation](open-systems.md#equation-for-the-covariance-matrix).
- $y_k$, with the index of a mode, is a vector, and $y_m$ is an average before a [jump](quantum-trajectories.md#state-after-a-jump). $y$ is the record of a [site that is monitored](measurements.md#measurement-for-a-time-dt).
- $P$ is the parity, $J$ a coupling and $e_k$ half an energy. $P_j$, $J_j$ and $e_m$ are matrices and vectors in the equation for the [covariance matrix of a monitored chain](measurements.md#the-limit-of-short-times), and $J$ is the sum of some $J_j$ in the section on the [number of fermions](measurements.md#number-of-fermions-on-some-sites).
- $N$ is the number of operators in [Wick's theorem](correlations.md#wicks-theorem), and the matrix of the averages with $P$ in a [sum](gaussian-states.md#two-operators). $N(t)$ is the generator of $Q(t)$.
- $a_j$ and $b_j$ are Majorana operators, and the coefficients of a [sum of Gaussian operators](gaussian-states.md#sums-of-gaussian-operators).
- $K$ is a matrix in the section on the [averages of two operators](gaussian-states.md#two-operators), and $K_i$ is the Jordan-Wigner string.
- $\theta_k$ is the phase of a mode of a [drive](periodic-drives.md#quasienergies), $\theta_h$ the angle of the field, and $\theta$ and $\theta_j$ are factors of the quasiparticles in the section on the [low temperature](gaussian-states.md#low-temperature) of a sum. In the section on the [quantum Fisher information](quantum-information.md#quantum-fisher-information) $\theta$ is the parameter of a family of states, and $\theta_k$ the angle of a pair of momenta.
- $\Gamma$ is $i M$ for the whole chain, and its block for the operators between two sites in the first formula of the [XX correlations](correlations.md#spin-correlations).
