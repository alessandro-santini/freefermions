# Theory

## Quadratic Hamiltonians

The library treats Hamiltonians of the form

$$
H = \sum_{ij} A_{ij} \left( c^\dagger_i c_j - c_j c^\dagger_i \right)
  + \sum_{ij} \left( B_{ij} c^\dagger_i c^\dagger_j + B^*_{ij} c_j c_i \right),
$$

where $c_i$ are fermionic operators on the sites $i = 0, \dots, L-1$, $A$ is Hermitian and $B$ is antisymmetric. We diagonalize the Bogoliubov-de Gennes matrix

$$
\mathcal{H} = \begin{pmatrix} A & B \\ -B^* & -A^* \end{pmatrix},
$$

whose eigenvalues come in pairs $\pm\varepsilon_k$ with $\varepsilon_k \ge 0$. The eigenvectors with eigenvalues $+\varepsilon_k$ are the columns of the $2L \times L$ matrix with blocks $U$ and $V$. The ground state energy is

$$
E_0 = -\sum_k \varepsilon_k ,
$$

and one excitation costs the energy $2\varepsilon_k$. The attribute `energies` holds $\varepsilon_k$.

<!-- TODO: derive the Bogoliubov transformation and the ground state energy -->

## Jordan-Wigner transformation

We map spins to fermions with

$$
c_i = \Big( \prod_{k<i} \sigma^z_k \Big) \sigma^+_i ,
\qquad
\sigma^z_i = 1 - 2 c^\dagger_i c_i ,
$$

hence a site with spin down holds one fermion. For neighbouring sites we obtain

$$
\sigma^x_i \sigma^x_{i+1} = (c^\dagger_i - c_i)(c^\dagger_{i+1} + c_{i+1}),
\qquad
\sigma^y_i \sigma^y_{i+1} = -(c^\dagger_i + c_i)(c^\dagger_{i+1} - c_{i+1}).
$$

<!-- TODO: derive the two identities -->

## Models

### XY chain

$$
H = -\sum_i \left( J^x_i \sigma^x_i \sigma^x_{i+1} + J^y_i \sigma^y_i \sigma^y_{i+1} \right)
  - \sum_i h_i \sigma^z_i .
$$

The case $J^y = 0$ is the transverse-field Ising chain. The matrices are $A_{ii} = h_i$, $A_{i,i+1} = A_{i+1,i} = -(J^x_i + J^y_i)/2$ and $B_{i,i+1} = -B_{i+1,i} = -(J^x_i - J^y_i)/2$.

<!-- TODO: derive A and B for the XY chain -->

### Long-range Kitaev chain

$$
H = -\sum_{i<j} J_{ij} \sigma^x_i \sigma^x_j - \sum_i h_i \sigma^z_i ,
\qquad
J_{ij} = \frac{J}{d_{ij}^{\alpha}} ,
$$

where $d_{ij} = |i-j|$ with open boundaries and $d_{ij} = \min(|i-j|, L-|i-j|)$ with periodic boundaries. With `kac_normalize=True`, the default, the couplings are divided by $\sum_{j \neq 0} d_{0j}^{-\alpha}$.

For $j > i+1$ the product $\sigma^x_i \sigma^x_j$ contains the string $\prod_{i<k<j} \sigma^z_k$. The library drops the string and uses $(c^\dagger_i - c_i)(c^\dagger_j + c_j)$. The fermionic model is therefore exact only for nearest-neighbour couplings.

<!-- TODO: discuss the validity of dropping the string -->

## Periodic boundaries and parity

The bond between the last and the first site carries the fermion parity $P = \prod_i \sigma^z_i$:

$$
\sigma^x_{L-1} \sigma^x_0 = -P \, (c^\dagger_{L-1} - c_{L-1})(c^\dagger_0 + c_0).
$$

Hence the fermions are antiperiodic in the even sector, $P = 1$, and periodic in the odd sector, $P = -1$. The argument `parity` selects the sector: `parity=0` is even and `parity=1` is odd.

In the long-range Kitaev chain every coupling whose shorter path crosses the boundary takes the same factor: for $i < j$ the library uses $-P \, (c^\dagger_j - c_j)(c^\dagger_i + c_i)$. For even $L$ the coupling at distance $L/2$ is divided equally between the two paths.

!!! warning "Parity sector"

    The Hamiltonian built with a given `parity` coincides with the spin Hamiltonian only on the states of that parity. When its Bogoliubov vacuum has the other parity, the lowest state of the sector holds the quasiparticle of lowest energy. `ground_state_energy_and_parity` takes this into account. Pass `parity` also to `CorrelationFunctions`, `SuddenQuench` and `RampEvolution` to obtain that state: without it they describe the vacuum, as `ground_state_energy` does.

<!-- TODO: derive the boundary term and the allowed momenta in each sector -->

## Correlation matrices

A state is described by the normal and anomalous correlation matrices

$$
G_{ij} = \langle c^\dagger_j c_i \rangle ,
\qquad
F_{ij} = \langle c_j c_i \rangle .
$$

For the vacuum of the Bogoliubov quasiparticles defined by $U$ and $V$ we obtain $G = V^* V^T$ and $F = V^* U^T$.

<!-- TODO: derive G and F from the Bogoliubov transformation -->

## Spin correlations

Since $\sigma^z_i = 1 - 2 c^\dagger_i c_i$, we have $\langle \sigma^z_i \rangle = 1 - 2 G_{ii}$ and, for $i \neq j$,

$$
\langle \sigma^z_i \sigma^z_j \rangle
= (1 - 2 G_{ii})(1 - 2 G_{jj}) + 4 \left( |F_{ij}|^2 - |G_{ij}|^2 \right).
$$

For the XX correlations we use the Majorana operators $a_j = c_j + c^\dagger_j$ and $b_j = i (c^\dagger_j - c_j)$. For $i < j$ and $d = j - i$,

$$
\sigma^x_i \sigma^x_j = (-i)^d \, b_i \, a_{i+1} b_{i+1} \cdots a_{j-1} b_{j-1} \, a_j ,
$$

therefore

$$
\langle \sigma^x_i \sigma^x_j \rangle = (-i)^d \, \mathrm{Pf}\, \Gamma ,
$$

where $\Gamma$ is the antisymmetric $2d \times 2d$ matrix of the two-point functions of the $2d$ operators in the product. The expectation value $\langle \sigma^x_i \rangle$ vanishes, since $\sigma^x_i$ is odd under parity.

<!-- TODO: Wick theorem for Majorana operators and the Pfaffian -->

## Entanglement entropy

For the block of the first $\ell$ sites the entropy is

$$
S_\ell = -\sum_{q=1}^{\ell} \left[ p_q \ln p_q + (1 - p_q) \ln (1 - p_q) \right],
\qquad
p_q = \frac{1 + \lambda_q}{2} ,
$$

where $\pm\lambda_q$ are the eigenvalues of $i$ times the covariance matrix of the $2\ell$ Majorana operators of the block.

<!-- TODO: define the covariance matrix and derive the entropy formula -->

## Time evolution

After a sudden quench from $H_0$ to $H_1$ the state is $|\psi(t)\rangle = e^{-i H_1 t} |\psi_0\rangle$, where $|\psi_0\rangle$ is the ground state of $H_0$ and $\hbar = 1$. The Bogoliubov matrices evolve as

$$
\begin{pmatrix} U(t) \\ V(t) \end{pmatrix}
= W e^{-2 i E t} W^\dagger \begin{pmatrix} U(0) \\ V(0) \end{pmatrix},
$$

where the columns of $W$ are the eigenvectors of the Bogoliubov-de Gennes matrix of $H_1$ and $E$ is the diagonal matrix of its eigenvalues.

For a ramp of duration $T$ the Hamiltonian is $H(t) = (1 - s) H_0 + s H_1$, where $s = t/T$ for the linear schedule and $s = [1 - \cos(\pi t / T)]/2$ for the cosine schedule. Each step of length $dt$ applies the evolution above with the Hamiltonian at the middle of the step.

<!-- TODO: derive the evolution of the Bogoliubov matrices -->
