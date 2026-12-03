# Cold quantum memory with a deterministic syndrome archive

## Result and scope

Independent relaxation to a pure ground state permits a quantum memory with no internal T gates and polynomial physical width. The construction stores the cumulative stabilizer syndrome in classical records on the same noisy hardware, then evaluates the syndrome decoder at the unrestricted endpoint. At fixed weak noise, fixed payload, and fixed accuracy, the required width is $`O(D\log^2 D)`$ for $`D`$ physical noise layers.

This chapter gives a finite-parameter theorem with a deterministic synthesis procedure. The data experiences its native channel with identity Pauli frames. Every classical record uses one fixed CNOT/reset circuit at predetermined times. The error guarantee is in half-diamond distance and includes arbitrary entanglement with an external reference.

The construction uses the [thermal model](thermal_model.md) with **zero equilibrium excitation, $`\tau=0`$**, and ideal control gaps. All persistent data, record, and scratch wires undergo noise. Global Clifford circuits and input-independent resets can be completed within a gap; their depth and duration are not charged. There is no intermediate measurement, feedforward, postselection, or protected classical record. The initial encoder and final decoder are unrestricted. Internally, the construction requires only Clifford gates and resets to computational-basis states.

The [inner-code construction](thermal_inner_codes.md) gives additional zero-T feasibility results outside the quantitative weak-noise range used here. The [converse chapter](thermal_converses.md) separates established lower bounds from the remaining lifetime and gate-count questions. A small, fully specified native-channel quantum circuit is given in [thermal examples](thermal_examples.md).

## 1. A finite deterministic memory theorem

### Channel and conventions

One physical layer has Bloch action

```math
\mathcal E:(x,y,z)\longmapsto(ax,ay,bz+1-b),\qquad
b=e^{-\Delta/T_1},\quad a=e^{-\Delta/T_2},\quad
0\lt a\le\sqrt b.
```

Here $`\Delta\gt 0`$ is the layer duration and $`\tau=0`$. Define

```math
p=1-b,\qquad d_\phi=1-\frac a{\sqrt b},\qquad
g=1-\frac{2a+b}{3}.
```

The channel factors into downward amplitude damping with survival $`b`$, followed by $`(1-d_\phi)\mathrm{id}+d_\phi\Delta_Z`$, where $`\Delta_Z`$ is complete computational-basis dephasing. Noise is independent between physical qubits and between layers.

For the recovered logical channel $`\Lambda`$, write

```math
e_\diamond(\Lambda)=\frac12\|\Lambda-\mathrm{id}_{2^k}\|_\diamond.
```

All logarithms below are natural except $`\log_2`$. The functions $`h_{\mathrm{nat}}`$ and $`h_2`$ denote binary entropy in nats and bits, respectively.

### Parameters

Assume

```math
\tau=0,\qquad 0\lt b\lt 1,\qquad 0\lt g\le\frac1{192},\qquad
k,D\ge1,\qquad 0\lt \epsilon\lt \frac12.
```

Choose data batches of length at most

```math
h_d=\min\!\left\{D,\left\lfloor\frac1{192g}\right\rfloor\right\},
\qquad J=\left\lceil\frac D{h_d}\right\rceil.
```

Put

```math
R_0=1-h_2(1/8)-\frac18\log_2 3\gt 0,
\qquad
c_*=\frac{\ln64}{16}-h_{\mathrm{nat}}(1/16)\gt 0,
```

```math
m=\left\lceil\max\left\{
\frac{k+1}{R_0},\frac{\ln(J/\epsilon)}{c_*}
\right\}\right\rceil,
\qquad w=\lfloor m/16\rfloor.
```

The deterministic code synthesis in Section 4 produces an $`[[m,k]]`$ stabilizer code of distance greater than $`2w`$. The number of archived syndrome bits is

```math
M=(J-1)(m-k).
```

Define

```math
\kappa_*=\frac12\ln(8/5),\qquad
A_D=1+\frac{2pD}{\ln2}.
```

When $`M\gt 0`$, choose

```math
r=\left\lceil\max\left\{
10,\frac{10}{\kappa_*}\ln\frac{2MA_D}{\epsilon}
\right\}\right\rceil.
```

**Theorem 1 — deterministic cold archive.** For these parameters, a fixed Clifford/reset storage circuit and a fixed final recovery satisfy

```math
\boxed{
n=m+2Mr,\qquad m_T=0,\qquad e_\diamond\le\epsilon.
}
```

Exactly $`D`$ physical noise layers occur. The width includes all data, allocated records, and record scratch blocks. Code selection, record-matrix selection, and the gate schedule have finite deterministic synthesis procedures. The data-frame schedule is the identity schedule.

When $`M=0`$, omit the record parameters and use $`n=m`$. At $`b=1`$, computational-basis records are exact, so one wire per stored syndrome bit gives $`n=m+M`$ under the same data-code proof; record batching is unnecessary. At $`g=0`$, the channel is the identity and $`n=k`$ suffices.

At fixed nonzero weak noise the theorem gives

```math
n=O\!\left(
D[k+\ln(D/\epsilon)]
\left[1+\ln\frac{D^2[k+\ln(D/\epsilon)]}{\epsilon}\right]
\right).
```

In particular, $`n=O(D\log^2D)`$ at fixed $`k,\epsilon`$. Retaining the physical parameters gives the more informative bound

```math
n=O\!\left(
m+Jm\left[1+\ln\frac{Jm(1+pD)}{\epsilon}\right]
\right).
```

The cutoff $`g\le1/192`$ is a sufficient range obtained from the elementary norm estimates below. It is not an optimal noise threshold.

## 2. Native data noise and deferred Pauli recovery

### 2.1 Local diamond distance

Let $`\mathcal A_p`$ be downward amplitude damping, with Kraus operators

```math
K_0=\mathrm{diag}(1,\sqrt{1-p}),\qquad
K_1=\sqrt p\,|0\rangle\langle1|.
```

Its exact distance from the identity is

```math
\|\mathcal A_p-\mathrm{id}\|_\diamond=2p.
```

To prove the upper bound, take a pure input with an arbitrary reference and excited-state population $`t`$. Set $`u=1-\sqrt{1-p}`$. The no-jump and jump vectors have squared norms $`1-pt`$ and $`pt`$, and the overlap of the input vector with its no-jump vector is $`1-ut`$. The rank-two trace-norm formula and the triangle inequality give

```math
\|(\mathcal A_p\otimes\mathrm{id})(\psi)-\psi\|_1
\le pt+\sqrt{p^2t^2+4u^2t(1-t)}\le2p.
```

The last inequality follows from $`u\le p`$ and $`t^2+4t(1-t)\le(2-t)^2`$. Convexity covers mixed inputs. The input $`|1\rangle`$ attains $`2p`$.

The pure-dephasing factor has diamond distance $`d_\phi`$ from the identity. Hence

```math
\nu:=\|\mathcal E-\mathrm{id}\|_\diamond\le2p+d_\phi.
```

Moreover,

```math
3g-(2p+d_\phi)
=(1-\sqrt b)^2+d_\phi(2\sqrt b-1)\ge0
```

when $`b\ge1/4`$. The theorem's weak-noise range implies this condition: $`p\le3g\le1/64`$. An unbroken data batch of length $`\ell\le h_d`$ therefore has local distance

```math
\nu_\ell
\le2(1-b^\ell)+1-(1-d_\phi)^\ell
\le\ell(2p+d_\phi)
\le3h_dg\le\frac1{64}.
```

Controls on disjoint archive registers do not interrupt this product data channel.

### 2.2 Product-noise correction without a twirl

Let $`\mathcal V`$ encode a distance-$`\gt 2w`$ stabilizer code, and let $`\mathcal R`$ be its Pauli syndrome recovery. For every syndrome attained by a Pauli of weight at most $`w`$, choose a corresponding correctable representative. For all other syndromes choose any Pauli with the required syndrome. This recovery corrects every CPTP error supported on at most $`w`$ sites.

For product noise $`\mathcal N=\bigotimes_{i=1}^m\mathcal N_i`$ with $`\|\mathcal N_i-\mathrm{id}\|_\diamond\le\nu`$, put $`\Delta_i=\mathcal N_i-\mathrm{id}`$. Multilinear expansion gives

```math
\|\mathcal R\mathcal N\mathcal V-\mathrm{id}\|_\diamond
\le\sum_{j\gt w}\binom mj\nu^j.
```

Every nonempty term supported on at most $`w`$ sites vanishes. To see this for the non-CP maps $`\Delta_i`$, expand each as $`\mathcal N_i-\mathrm{id}`$. Every resulting subset channel is corrected exactly, and the signed coefficients sum to zero. For the remaining terms, diamond-norm contractivity and tensor multiplicativity give the displayed estimate.

For $`w=\lfloor m/16\rfloor`$ and $`\nu\le1/64`$,

```math
\sum_{j\gt w}\binom mj\nu^j\le e^{-c_*m}.
```

Indeed, put $`q=1/16`$ and $`z=q/[\nu(1-q)]\gt 1`$. Since an integer $`j\gt w`$ satisfies $`j\gt qm`$,

```math
\sum_{j\gt w}\binom mj\nu^j
\le z^{-qm}(1+\nu z)^m
=\exp\{m[h_{\mathrm{nat}}(q)+q\ln\nu]\}.
```

This estimate bounds the unnormalized binomial sum directly and includes coherent errors and arbitrary reference systems.

### 2.3 The history-dependent virtual frame

At the end of each of the first $`J-1`$ data batches, the physical circuit copies the current absolute stabilizer syndrome into fresh records and explicitly dephases the copied bits. It applies no syndrome-dependent correction to the data. The final decoder reads the last syndrome directly and differences consecutive absolute syndromes to recover the increments.

Conditioned mathematically on a true syndrome history $`h`$, the data and reference have the exact form

```math
F_hV\rho_hV^\dagger F_h^\dagger,
```

where $`F_h`$ is a tensor-product Pauli and $`\rho_h`$ is a positive, possibly unnormalized logical-reference state. This holds even on uncorrectable histories: every syndrome sector is a Pauli translate of the codespace.

In this virtual frame, the next native batch becomes

```math
\mathcal N_h=\mathrm{Ad}_{F_h^\dagger}\circ
\mathcal N\circ\mathrm{Ad}_{F_h}.
```

It remains a product of local channels with unchanged local diamond distances from the identity. A fixed Pauli representative for the incremental syndrome updates the virtual frame. This update is bookkeeping for the proof and endpoint recovery; no conditional gate is applied during storage.

For each previous history $`h`$, averaging over the next syndrome gives a corrected logical channel $`\Lambda_h`$ with

```math
\|\Lambda_h-\mathrm{id}\|_\diamond\le e^{-c_*m}.
```

Thus, for the current logical-reference marginal $`\rho=\sum_h\rho_h`$,

```math
\left\|\sum_h(\Lambda_h\otimes\mathrm{id})(\rho_h)-\rho\right\|_1
\le e^{-c_*m}\sum_h\mathrm{Tr}\rho_h
=e^{-c_*m}.
```

Telescoping over the $`J`$ batches gives

```math
e_\diamond(\text{ideal-history protocol})
\le\frac J2e^{-c_*m}\le\frac\epsilon2.
```

The syndrome distribution may depend on the logical state. The proof requires positivity of each conditional state and a uniform diamond bound, rather than an input-independent syndrome distribution.

### 2.4 Replacing the ideal history and counting workspace

A copied syndrome bit is dephased by CNOT into a scratch wire followed by resetting that scratch wire. The record is then classical, with arbitrary correlations to the data and reference. Its subsequent operations preserve computational diagonality. Records are never consulted before the endpoint.

Section 3 supplies a uniform loss bound conditional on every true history. Coupling real and ideal records changes the final half-diamond error by at most the probability that any record is wrong. Each of the $`M`$ records fails with probability at most $`\epsilon/(2M)`$, so this contributes at most $`\epsilon/2`$. Together with the data bound, this proves Theorem 1.

Syndrome extraction uses a Clifford decoder on the existing $`m`$ data wires, CNOT copies of its $`m-k`$ syndrome wires, and the inverse decoder. It needs no additional data workspace. Each archive bit has an $`r`$-wire record and an $`r`$-wire scratch block. A scratch wire used for birth dephasing is reset and reused in that record's refresh circuit. The fixed inverse binary map used below is implemented in place.

Old record refreshes, new record births, and data extraction can be interleaved within the ideal gaps. Each record schedule starts at its birth and need not align with data-batch boundaries. All allocated record wires, including unused slots, remain in the width budget and undergo physical noise. At the cold equilibrium, their initial zero states are preserved. The simultaneous width is therefore exactly $`m+2Mr`$.

## 3. A stationary deterministic classical record

### 3.1 Fixed circuit and exact extinction probability

Let $`A`$ be an $`r\times r`$ binary matrix such that

```math
\mathcal C_A=\{(v,Av):v\in\mathbb F_2^r\}
```

has minimum nonzero Hamming weight at least $`d_{\mathrm{rec}}`$. Encode classical zero by $`v=0`$ and one by a specified nonzero word, for example $`e_1`$. A complete refresh repeats these fixed operations:

1. Reset the scratch block to zero.
2. Compute $`Av`$ into scratch using CNOTs, retaining $`v`$ in the record block.
3. Expose both blocks to the prescribed noisy batch.
4. XOR scratch into the record block.
5. Apply $`B=(I+A)^{-1}`$ in place, when this inverse exists.
6. Reset scratch.

Suppose the effective batch survival is $`\beta`$, and put $`q=1-\beta`$. The exact probability that an entering nonzero word becomes zero is

```math
\lambda_A(v)=
q^{\mathrm{wt}(v\oplus Av)}
(q^2+\beta^2)^{\mathrm{wt}(v\wedge Av)}.
```

Each folded coordinate is the XOR of two independently thinned bits. An exclusive one vanishes with probability $`q`$; a pair of ones gives zero with probability $`q^2+\beta^2`$. Distinct coordinates use disjoint pairs of physical noise variables.

Since $`q\le\sqrt{q^2+\beta^2}`$ and

```math
\mathrm{wt}(v\oplus Av)+2\mathrm{wt}(v\wedge Av)
=\mathrm{wt}(v)+\mathrm{wt}(Av)
\ge d_{\mathrm{rec}},
```

the extinction bound is

```math
\lambda_A(v)\le(q^2+\beta^2)^{d_{\mathrm{rec}}/2}.
```

Zero remains zero exactly. An invertible $`B`$ preserves zero versus nonzero. Choosing $`B=(I+A)^{-1}`$ also makes a refresh with no physical losses return the original word. The bound is uniform over the entering nonzero word, so it remains valid after conditioning on any prior record history or reference state.

For any fixed $`0\lt b\lt 1`$, refresh after each physical layer and define

```math
\kappa_b=-\frac12\ln\bigl((1-b)^2+b^2\bigr)\gt 0.
```

The uniform one-step bound gives, over $`L`$ layers,

```math
\Pr(\text{record loss})\le L e^{-\kappa_b d_{\mathrm{rec}}}.
```

Using the matrix family below with $`d_{\mathrm{rec}}\ge r/10`$, a record of width $`2r=O_b(1+\ln(L/\eta))`$ has loss at most $`\eta`$. This fixed-channel bound applies throughout $`0\lt b\lt 1`$; Section 3.3 strengthens its dependence on weak relaxation by predetermined batching.

### 3.2 Deterministic matrix synthesis

Represent $`\mathbb F_{2^r}`$ in a fixed polynomial basis and let $`A_\alpha`$ be multiplication by $`\alpha\notin\{0,1\}`$. Both $`A_\alpha`$ and $`I+A_\alpha`$ are invertible.

For every nonzero $`v`$, the product $`\alpha v`$ ranges without repetition over the field excluding $`0,v`$. Consequently, the average number of nonzero codewords of weight below $`d_{\mathrm{rec}}`$ is at most

```math
\frac{\sum_{j\lt d_{\mathrm{rec}}}\binom{2r}{j}}{2^r-2}.
```

For $`r\ge10`$, choose $`d_{\mathrm{rec}}=\lfloor r/5\rfloor`$. The numerator is at most $`2^{2r h_2(1/10)}`$, and $`h_2(1/10)\lt 0.47`$, so this average is below one. Some $`\alpha`$ therefore gives the required distance. Select the first such element in a fixed enumeration. Also,

```math
d_{\mathrm{rec}}\ge r/10.
```

One can deterministically enumerate an irreducible polynomial, field elements, and nonzero words in $`O(4^r\mathrm{poly}(r))`$ bit operations. This is exponential in record-block length and polynomial in the horizon/error ratio when $`r=O(\log(D/\epsilon))`$ with other parameters fixed. Each refresh uses $`O(r^2)`$ ideal CNOT/SWAP operations and no T gates.

### 3.3 Predetermined batching with uniform weak-relaxation constants

For $`1/2\le b\lt 1`$, set

```math
h_r=\left\lceil\frac{\ln(1/2)}{\ln b}\right\rceil,
\qquad \beta=b^{h_r}\in[1/4,1/2].
```

The two record blocks are encoded at the start of the batch and left under native noise for $`h_r`$ physical layers. Data controls on separate registers may occur during this time. Each complete refresh has extinction probability at most

```math
(5/8)^{d_{\mathrm{rec}}/2}
=e^{-\kappa_*d_{\mathrm{rec}}},
\qquad \kappa_*=\frac12\ln(8/5).
```

For a record of age $`L=qh_r+\ell`$, $`0\le\ell\lt h_r`$, perform $`q`$ complete refreshes. If $`\ell\gt 0`$, encode the final pair and expose it for the remaining $`\ell`$ layers. The endpoint tests whether the entire $`2r`$-wire pair is zero, without XOR-folding this incomplete batch. This nonlinear test belongs to the unrestricted final decoder.

Conditional on a nonzero word before the residual batch, at least $`d_{\mathrm{rec}}`$ bits in its encoded pair were one. Since $`b^\ell\ge1/4`$, residual extinction is at most

```math
(3/4)^{d_{\mathrm{rec}}}
\le(5/8)^{d_{\mathrm{rec}}/2}.
```

If $`\ell=0`$, finish the complete refresh and test the record block; this last processing may take place in the free endpoint. A union bound gives

```math
\Pr(\text{record loss})
\le(q+1)e^{-\kappa_*d_{\mathrm{rec}}}
\le\left(1+\frac{2pL}{\ln2}\right)e^{-\kappa_*d_{\mathrm{rec}}}.
```

The second inequality uses

```math
q\le\frac L{h_r}\le\frac{-\ln b}{\ln2}L
\le\frac{2pL}{\ln2}.
```

Using $`L\le D`$, $`d_{\mathrm{rec}}\ge r/10`$, and the theorem's choice of $`r`$ gives loss at most $`\epsilon/(2M)`$ for every record. This width bound is uniform as weak relaxation tends to zero. Dephasing does not alter the classical transitions.

### 3.4 A small exact record certificate

An eight-bit instance uses the field polynomial $`x^8+x^4+x^3+x+1`$, integer representation 283, and $`\alpha=67`$. The columns of $`A`$, as eight-bit integers, are

```math
[67,134,23,46,92,184,107,214].
```

Its systematic $`[16,8]`$ code has distance four. Multiplication by 55 implements $`B=(I+A)^{-1}`$, with columns

```math
[55,110,220,163,93,186,111,222].
```

At survival $`b=3/4`$, exact enumeration of all 255 nonzero entering words gives

```math
\max_{v\ne0}\lambda_A(v)=\frac5{128}.
```

The [record verifier](../verification/thermal/stationary_record.py) also compares the exact formula with exhaustive physical-thinning enumeration for a smaller four-bit instance. These are certificates for a fixed record circuit. The protected value is zero versus nonzero; the gadget does not preserve every entering word as an independent logical message.

## 4. Deterministic stabilizer synthesis

### 4.1 Conditional-expectation construction

Let $`E`$ be the set of nonzero binary Pauli labels on $`m`$ qubits of weight at most $`2w`$. Suppose

```math
|E|\frac{2^{m+k}-1}{2^{2m}-1}\lt 1.
```

A deterministic algorithm constructs an isotropic stabilizer subspace $`S`$ of dimension $`m-k`$ with $`E\cap S^\perp=\varnothing`$. The resulting stabilizer code has distance greater than $`2w`$.

At a partial isotropic subspace $`S_j`$ of dimension $`j`$, define

```math
q_j=\frac{2^{m+k-j}-1}{2^{2(m-j)}-1},
```

```math
\Phi(S_j)=|E\cap S_j|+
q_j\bigl(|E\cap S_j^\perp|-|E\cap S_j|\bigr).
```

This potential is the expected number of bad labels in the final normalizer under a uniform isotropic extension. Labels already in $`S_j`$ occur in every final orthogonal; labels outside $`S_j^\perp`$ occur in none. The quotient $`S_j^\perp/S_j`$ has symplectic dimension $`2(m-j)`$, and symplectic transitivity gives inclusion probability $`q_j`$ for each other label.

Enumerate $`g\in S_j^\perp\setminus S_j`$ and select the first minimizing

```math
\Phi(\mathrm{span}(S_j,g)).
```

The average over these $`g`$ equals $`\Phi(S_j)`$. Every final extension contains the same number $`2^{m-k}-2^j`$ of eligible vectors, and symmetry gives the same number of final extensions containing each eligible vector. Therefore the chosen potential never increases.

At $`j=m-k`$, the potential is the integer $`|E\cap S^\perp|`$. It is below one, hence zero. Independent commuting Hermitian generators define a valid stabilizer: independence prevents a nonempty product from having the identity label, so the generated group cannot contain $`-I`$. Symplectic elimination supplies Clifford encoding and syndrome extraction.

For the theorem's $`w=\lfloor m/16\rfloor`$,

```math
|E|\le2^{m h_2(1/8)}3^{m/8},\qquad
\Phi(S_0)\le2^{k-mR_0}\le\frac12.
```

This proves the required deterministic code choice. To specify the decoder, enumerate all weight-$`\le w`$ Pauli labels and tabulate their syndromes. Their representatives are unique for this pure code. For other syndromes use a fixed linear right inverse of the syndrome map. Every selected representative has the required syndrome, including on uncorrectable histories.

### 4.2 Exact implementation and complexity

A straightforward enumeration costs $`O(16^m\mathrm{poly}(m))`$. The [included compiler](../verification/thermal/stabilizer_compiler.py) uses exact fast Walsh-Hadamard transforms to count all candidate commutations simultaneously.

Set $`E_j=E\cap S_j^\perp`$. For each candidate $`g`$,

```math
|E_j\cap g^\perp|
=\frac12\left(
|E_j|+\sum_{e\in E_j}(-1)^{\langle e,g\rangle_{\mathrm{symp}}}
\right).
```

In the convention $`g=(x_g,z_g)`$, the sum is the ordinary Walsh transform evaluated at $`(z_g,x_g)`$. Exclude candidates in $`E+S_j`$, so no bad label enters the stabilizer. This leaves a nonincreasing choice: a candidate introducing such a label would have potential at least one. Among the remaining candidates, minimizing the commuting count minimizes the new potential.

Updating the forbidden set by its XOR translate after each extension gives $`O(m^2 4^m)`$ integer arithmetic operations and $`O(4^m)`$ integer words of memory. A sufficient elementary bit-operation bound is $`O(m^3 4^m)`$. The algorithm is exponential in block length; at fixed payload, channel, and accuracy, $`m=O(\ln D)`$ makes synthesis polynomial in the requested storage horizon. The finite NumPy verifier guards its fixed-width label and arithmetic ranges.

### 4.3 A compiled code certificate

For $`m=10,k=1,w=1`$, the compiler produces an $`[[10,1,3]]`$ code with generators

```text
XXXXXXXIII
ZZXXIIIXXX
XXZZZZIXXI
IIZZXXIZZX
XIYIXIZXII
ZIXIYIIYIZ
XXIIXXIIII
IIIXXIIXII
XXIXXIIIXI
```

The initial potential is exactly $`59363/69905\lt 1`$. The [certificate](../verification/thermal/expected/stabilizer_10_1_3_certificate.json) verifies rank nine, pairwise commutation, and detection of all 435 weight-one and weight-two Pauli labels. The weight-three normalizer element `ZZIIIIXIII` lies outside the stabilizer span, so the logical distance is exactly three.

## 5. Resource consequences

The theorem gives the zero-T quantum lifetime lower bound

```math
D_0(n)=\Omega\!\left(\frac n{\ln^2 n}\right)
```

at fixed nonzero weak cold noise, fixed payload, and fixed accuracy. A single classical record lasts exponentially long in its own width; the quantum construction allocates many records and therefore has the polynomial lifetime above.

Zero T count does not make the circuit passive. The protocol repeatedly extracts syndromes, applies CNOT networks, and resets scratch blocks. The pure ground-state fixed point preserves the distinction on which its classical records rely. A positive thermal population changes that transition rule; the relevant lower bounds and finite-temperature regimes are treated in [thermal converses](thermal_converses.md).

The total width retains two logarithmic factors at fixed payload. The stationary record and deterministic compiler make the control schedule explicit; they do not establish a matching lifetime upper bound for pure amplitude damping or a bounded-depth, noisy-gate implementation. Further feasible zero-T regimes are developed in [thermal inner codes](thermal_inner_codes.md), while [thermal examples](thermal_examples.md) provides an exact small native-channel benchmark.
