# Relaxation, dephasing, and the role of the equilibrium state

The cost of measurement-free quantum memory depends on the channel acting on its records. Independent depolarization destroys both classical and quantum information. Cold amplitude damping preserves a computational-basis zero exactly. That distinction permits a noisy syndrome archive with polynomial physical width and zero internal T gates.

This chapter defines the thermal extension of the [common circuit model](model.md), transfers constructive upper bounds, proves the minimum-width order, and identifies the cold arbitrary-accuracy feasibility boundary. The [cold archive](cold_archive.md), [finite inner codes](thermal_inner_codes.md), [thermal converses](thermal_converses.md), and [exact finite example](thermal_examples.md) supply the remaining proofs.

## 1. Channel and resource conventions

Fix a step duration $`\Delta>0`$, relaxation and pure-dephasing times $`T_1,T_\phi\in(0,\infty]`$, and equilibrium excited-state population $`\tau\in[0,1]`$. Set

```math
T_2^{-1}=(2T_1)^{-1}+T_\phi^{-1},\qquad
b=e^{-\Delta/T_1},\qquad
a=e^{-\Delta/T_2},\qquad
p=1-b,\qquad d=1-e^{-\Delta/T_\phi}.
```

Thus $`a=\sqrt b(1-d)`$, $`0\le a^2\le b\le1`$, and the rotating-frame channel is

```math
\mathcal E:
\begin{pmatrix}1-u&v\\v^*&u\end{pmatrix}
\longmapsto
\begin{pmatrix}1-u'&av\\av^*&u'\end{pmatrix},
\qquad u'=bu+(1-b)\tau.
```

Its Bloch action is $`(x,y,z)\mapsto(ax,ay,bz+c)`$, where $`c=(1-b)(1-2\tau)`$. The cold case is $`\tau=0`$; $`\tau=1`$ is its bit-flip conjugate. A nonpure equilibrium has $`0\lt \tau\lt 1`$. The two time constants alone do not specify $`\tau`$.

A product noise layer applies $`\mathcal E^{\otimes n}`$, independently across sites and time. An uninterrupted batch of $`\ell`$ layers has parameters $`a^\ell,b^\ell,\tau`$. The physical interpretation of the time constants is standard; see [Krantz et al.](https://arxiv.org/abs/1904.06560).

The common circuit assumptions are unchanged: at most $`n`$ live physical qubits, including every data, syndrome, resource and scratch register; arbitrary ideal global Clifford gates and input-independent fixed-state replacements in the gaps; counted physical $`T/T^\dagger`$ slots; arbitrary fixed encoder and final decoder. Fresh states can be nonstabilizer or entangled within one preparation. A source retaining input-dependent or cross-time memory is not free. Intermediate measurement feedforward, postselection, and protected persistent records are absent.

Write $`K=2^k`$, $`k\ge1`$, and

```math
e_\diamond=\tfrac12\|\Lambda-\mathrm{id}_K\|_\diamond,\qquad
F_e=\langle\Omega_K|(\mathrm{id}\otimes\Lambda)(\Omega_K)|\Omega_K\rangle,
\qquad
g=1-\frac{2a+b}{3}.
```

The reference-stable error and endpoint conventions agree with [the baseline model](model.md#2-transmission-criterion-and-endpoints). Natural logarithms are denoted $`\ln`$. Entropies explicitly written $`h_2,H`$ use base two. Symbols $`a,b`$ in this thermal route denote channel retentions; the baseline depolarizing chapters sometimes use these letters for local scalar fidelity parameters.

The physical noise factors as thermal amplitude damping followed by $`(1-d)\mathrm{id}+d\Delta_Z`$. Thermal damping is the mixture of downward damping and its bit-flip conjugate, with weights $`1-\tau,\tau`$. Downward damping has Kraus operators

```math
K_0=\mathrm{diag}(1,\sqrt b),\qquad K_1=\sqrt p\,|0\rangle\langle1|.
```

Applying the maps to the matrix units verifies the factorization. Pure dephasing does not change computational-basis populations.

## 2. Why a different converse is necessary

A complete depolarizing replacement annihilates all nonidentity local Pauli observables. Ground-state replacement instead maps $`Z`$ to $`I`$ in the adjoint; it can send $`Z_1Z_2`$ to $`Z_2`$, retaining information on the second site. The baseline expected-rank contraction therefore does not extend by changing its replacement state.

Pure amplitude damping has a stronger obstruction to that transfer. If it contained a positive fixed-state replacement component, the fixed pure output on input $`|0\rangle`$ would force replacement by $`|0\rangle`$. For any weight $`s>0`$, the principal block of the unnormalized Choi matrix of $`\mathcal A_p-s\mathcal R_0`$ on $`\{|00\rangle,|11\rangle\}`$ is

```math
\begin{pmatrix}1-s&\sqrt b\\\sqrt b&b\end{pmatrix},
\qquad \det=-sb\lt 0
```

when $`0\lt b\lt 1`$. Such a CP decomposition is impossible.

Nelson, Rajakumar, and Gullans discuss amplitude damping in [Section 1.3](https://doi.org/10.4230/LIPIcs.CCC.2026.38).

### Changing only the replacement state

Store one qubit for $`D`$ waits with half-diamond error at most $`0.1`$, under the common width ceiling $`n\le D^2`$. In each wait each site is independently replaced with probability $`\gamma=1/256`$ and otherwise left alone. The two channels have the form

```math
\mathcal N_{\sigma}(X)=(1-\gamma)X+\gamma\,\sigma\,\mathrm{Tr}(X).
```

For $`\sigma=I/2`$, the minimum total internal T count is $`\Theta(D\log D)`$ for all sufficiently large $`D`$. In the [weak-noise gate bound](weak_noise_tradeoff.md#3-gate-lower-bound-and-matching-scale), take $`x=D/256`$, $`k=1`$ and $`L=\ln(10(1+x))`$. Then $`D^2\le e^{x/8}(1+L)`$ eventually, so the lower bound $`\Omega(x(1+L))`$ applies throughout the width budget. The matching recovery circuit uses $`O(1+L)`$ width.

For $`\sigma=|0\rangle\langle0|`$, the minimum is zero for all sufficiently large $`D`$. The Bloch map has $`a=b=255/256`$ and $`\tau=0`$, giving $`g=1/256\lt1/192`$. The [deterministic cold archive](cold_archive.md#1-a-finite-deterministic-memory-theorem) therefore has one-wait batches, $`O(\log D)`$ data qubits, $`O(D\log D)`$ syndrome bits and $`O(\log D)`$ wires per protected bit. Its total width $`O(D\log^2D)`$ fits the same ceiling. The stable ground state lets the circuit preserve syndrome information until the final decoder. Here $`a=b`$ includes dephasing in addition to damping. Pure amplitude damping at the same population retention has $`a=\sqrt b`$.

## 3. Fixed-schedule transfer of constructive upper bounds

**Clifford averaging lemma.** Any depolarizing-memory protocol at strength $`g=1-(2a+b)/3`$ can be implemented on the thermal channel with the same width and T count and at least its Bell fidelity, for one preselected sequence of local Clifford frames.

**Proof.** Place a uniformly chosen single-qubit Clifford and its inverse around each physical site/layer in the design ensemble. Averaging the signed coordinate permutations cancels the affine displacement and makes the linear Bloch part $`(2a+b)I_3/3`$. This is exactly $`(1-g)\mathrm{id}+g\mathcal R_{I/2}`$. Independence and linearity of composition give the baseline recovered channel after averaging complete gate lists. Bell fidelity is linear, so one list attains its mean or better. Endpoint frames can be absorbed into the endpoints. No random key is retained during execution.

For any recovered $`K`$-dimensional logical channel,

```math
1-F_e\le e_\diamond\le K\sqrt{1-F_e}.
```

The lower inequality tests the Bell projector. For the upper inequality, write any purified input as $`(A\otimes I)|\Omega_K\rangle`$ with $`\|A\|_\infty\le\sqrt K`$. Sandwiching the normalized Choi difference costs at most $`K`$ in trace norm, and the pure-state trace-distance bound finishes the estimate. Thus a baseline diamond target $`(\epsilon/K)^2`$ suffices for thermal half-diamond target $`\epsilon`$. This selects by fidelity, without interchanging averaging and the diamond norm.

For $`0\lt g\le1/20`$, $`D\ge1`$, and integer

```math
1\le h\le\min\{D,\lfloor1/(20g)\rfloor\},\qquad J=\lceil D/h\rceil,
```

the [depolarizing batch construction](weak_noise_tradeoff.md) transfers to

```math
n=O\!\left(k+\frac{\ln(2J/\epsilon)}{\ln(1/(gh))}\right),\qquad
m_T=O\!\left((J-1)
\left[k+\frac{\ln(2J/\epsilon)}{\ln(1/(gh))}\right]\right),
\qquad e_\diamond\le\epsilon.
```

The Bell-selection penalty adds $`O(k)`$ to the numerator and changes the reliability logarithm by a constant factor. The last recovery is at the free endpoint. At fixed weak noise this is $`n=O(k+\ln(D/\epsilon))`$, $`m_T=O(D[k+\ln(D/\epsilon)])`$.

This is an upper-bound transfer. An optimized thermal protocol may exploit channel bias, so a lower bound for the averaged channel does not restrict every native thermal protocol.

## 4. Minimum width with unrestricted processing

**Theorem.** Fix $`0\lt \epsilon_0\lt 1/2`$. Uniformly over $`k,D\ge1`$, $`0\lt \epsilon\le\epsilon_0`$, $`\tau\in[0,1]`$, and $`0\lt g\le1/20`$,

```math
n_{\min}
=\Theta_{\epsilon_0}\!\left(
k+\frac{\ln(D/\epsilon)}{\ln(1/g)}
\right).
```

The upper bound attains half-diamond accuracy using the inherited code family. The lower bound requires only $`F_e\ge1-\epsilon`$ and allows arbitrary intermediate CPTP controls inside the width budget.

**Relaxation lower bound.** The Hilbert–Schmidt frame with vectors $`K_i^\dagger K_j`$ has diagonal matrix-unit block

```math
\begin{pmatrix}1&b\\b&b^2+p^2\end{pmatrix}
```

and off-diagonal block $`pI_2`$. The first block has determinant $`p^2`$ and trace at most two, so the full frame lower bound is at least $`p^2/2`$. Tensoring gives, for any pure physical states $`u,v`$,

```math
\mathrm{Tr}\!\left[
\mathcal A_p^{\otimes n}(|u\rangle\langle u|)
\mathcal A_p^{\otimes n}(|v\rangle\langle v|)
\right]\ge(p^2/2)^n.
```

Convexity extends this to mixed inputs. Fidelity and trace distance imply an output trace-distance bound
$`s_n=\sqrt{1-(p^2/2)^n}`$. Applying that bound to the normalized positive and negative parts of an arbitrary input difference gives a multiplicative contraction factor $`s_n`$. Every fixed downward/upward pattern is unitarily equivalent to downward damping, so the same contraction holds for the thermal mixture. Dephasing and controls are contractive.

To connect Bell fidelity with distinguishability, measure reference and output in the computational basis. The projector onto equal strings contains the Bell vector, so equality probability is at least $`F_e`$. First-bit equality has probability at least $`1-\epsilon`$. Pooling the logical inputs by their first bit gives two equiprobable ensembles whose recovered outputs have trace distance at least $`1-2\epsilon`$. Hence

```math
1-2\epsilon\le s_n^D,\qquad
D(p^2/2)^n\le-2\ln(1-2\epsilon).
```

This argument permits arbitrary encoder and decoder.

**Dephasing lower bound.** In each round all $`n`$ sites are completely dephased with probability $`d^n`$. Any such cut makes the full channel entanglement-breaking, giving Bell fidelity at most $`K^{-1}`$. Therefore

```math
(1-K^{-1})[1-(1-d^n)^D]\le\epsilon,\qquad
Dd^n\le-\ln\!\left(1-\frac{\epsilon}{1-K^{-1}}\right).
```

Now $`1-a\le p+d`$ and $`g\le p+d`$. At least one of $`p,d`$ is at least $`g/2`$, so
$`\max\{p^2/2,d\}\ge g^2/8`$. Both right sides above are $`O_{\epsilon_0}(\epsilon)`$. Thus $`D(g^2/8)^n\le C_{\epsilon_0}\epsilon`$. The logarithm of $`8/g^2`$ is within a universal factor of $`\ln(1/g)`$ in the stated range. A width-$`n`$ bottleneck also gives $`F_e\le2^{n-k}`$ for $`n\lt k`$, forcing $`n\ge k`$. These bounds combine to give the theorem; Section 3 gives the upper bound.

The [finite channel checks](../verification/thermal/channel_algebra.py) verify the small Kraus-frame instances. The proof, rather than finite enumeration, supplies the arbitrary-width result.

## 5. Cold feasibility at arbitrary internal gate count

**Theorem.** For a fixed cold channel with $`0\le a^2\le b\le1`$, arbitrarily accurate nontrivial quantum storage through at least one physical layer is possible at some finite width and internal gate budget if and only if

```math
a^2+b>1.
```

The identity channel is included on the feasible side and is trivial. For a fixed feasible nonidentity channel, one can attain

```math
n=O_{a,b}(k+\ln(D/\epsilon)),\qquad
m_T=O_{a,b}(D[k+\ln(D/\epsilon)]).
```

The width order is also necessary for $`0\lt \epsilon\le\epsilon_0\lt 1/2`$. Constants need not be uniform near the boundary, and this statement does not assert efficient inner-code search.

### Two-output obstruction

If $`a^2+b\le1`$, choose orthonormal environment vectors $`e_0,e_1,e_2`$ and the isometry

```math
|0\rangle\longmapsto|00\rangle e_0,\qquad
|1\rangle\longmapsto
a(|10\rangle+|01\rangle)e_0
+\sqrt{b-a^2}|11\rangle e_1
+\sqrt{1-b-a^2}|00\rangle e_2.
```

Tracing either output and the environment gives the required cold channel on the other output. Conversely, an equal-marginal extension must map the pure output on input $`|0\rangle`$ to $`|00\rangle e_0`$ in a dilation. The second marginal's coherence forces amplitude of modulus $`a`$ on $`|01\rangle e_0`$ for input $`|1\rangle`$. The first marginal is zero with probability $`1-b`$, forcing $`a^2\le1-b`$.

An equal-marginal extension tensorizes and composes with arbitrary prefix and suffix channels. Feed half a Bell state through one physical cut and decode both outputs. If $`P,Q`$ project onto a Bell pair with the first and second logical output, then $`PQP=P/K^2`$ and $`\|P+Q\|=1+1/K`$. Consequently

```math
F_e\le\frac{1+K^{-1}}2,\qquad
e_\diamond\ge\frac{1-K^{-1}}2.
```

One obstructing layer suffices. For an uninterrupted interval of $`\ell`$ physical layers, substitute $`a^\ell,b^\ell`$. The qubit loss-dephasing antidegradability boundary is established prior work; see [Mele et al., Appendix B.2](https://arxiv.org/html/2401.15634v3#A2.SS2.SSS2). The time-cut argument applies it to this controlled-memory model.

### Construction on the feasible side

Use a dilation

```math
|0\rangle\mapsto|0\rangle e,\qquad
|1\rangle\mapsto|1\rangle v+|0\rangle w,
```

with $`\|v\|^2=b`$, $`\|w\|^2=1-b`$, $`\langle e,v\rangle=a`$, and $`w\perp e,v`$.
For input $`\mathrm{diag}(1-t,t)`$, as $`t\downarrow0`$,

```math
S(\text{output})=bt\ln(1/t)+O(t),\qquad
S(\text{environment})=(1-a^2)t\ln(1/t)+O(t).
```

For the second formula, the environment's largest eigenvalue is
$`1-(1-a^2)t+O(t^2)`$, and the remaining eigenvalues have total weight
$`(1-a^2)t+O(t^2)`$ in fixed dimension. Therefore one-use coherent information is positive when $`a^2+b>1`$.

[Devetak's direct coding theorem](https://arxiv.org/abs/quant-ph/0304127) provides a finite inner block transmitting one qubit with arbitrarily high constant Bell fidelity. A high-rate entanglement-transmission code can be reduced to one logical qubit by filling other logical inputs with maximally mixed states and discarding their outputs; its marginal Bell fidelity is at least the joint Bell fidelity.

For a fixed channel and a fixed target inner accuracy, the inner block and all its ancillas have finite size independent of $`k,D,\epsilon`$. Stinespring dilation, fixed-precision Clifford+T approximation, and resets implement its encoder and decoder in each ideal gap. Choose the target small enough that a Clifford twirl of the recovered inner qubit has depolarizing strength below $`1/20`$. Apply the outer Tanner construction and Section 3's offline frame selection. Protect every outer persistent wire, including its scratch and syndrome wires, with the same inner block. Inner decoding and re-encoding are paid at every physical round; fixed-precision errors are part of the memoryless effective inner channel. Every inner gate and scratch wire contributes only a fixed multiplicative overhead, giving the stated width and gate orders.

The finite inequalities of Section 4, before imposing the weak-noise range, give the matching width lower order for every fixed nonidentity channel.

For pure amplitude damping $`a^2=b`$, the feasibility boundary is $`b>1/2`$. The [repetition inner archive](thermal_inner_codes.md) already achieves zero internal T count throughout this pure-damping region. With extra dephasing its sufficient zero-T boundary is different; failure of that construction does not imply infeasibility.

## 6. Explicit native coherent recovery

The [five-qubit node](coherent_recovery.md) corrects the linear span of all weight-one Pauli errors using at most 42 T/T-dagger gates. Consequently it corrects every single-site CPTP error exactly, including native thermal noise.

Let $`\eta=\|\mathcal F-\mathrm{id}\|_\diamond`$ for one independent physical batch. Expanding $`(\mathrm{id}+\Delta)^{\otimes5}`$, where $`\Delta=\mathcal F-\mathrm{id}`$, and cancelling the constant and linear terms after recovery gives

```math
\|R\mathcal F^{\otimes5}V-\mathrm{id}\|_\diamond
\le\sum_{j=2}^{5}\binom5j\eta^j
\le26\eta^2,\qquad 0\le\eta\le1.
```

For disjoint children, concatenation therefore obeys
$`\eta_{\ell+1}\le26\eta_\ell^2`$. Put

```math
\nu=\Delta(2/T_1+1/T_\phi)\le1/52,\qquad
h=\min\{D,\lfloor1/(52\nu)\rfloor\},\qquad J=\lceil D/h\rceil.
```

Each Lindblad dissipator for $`A`$ has diamond norm at most $`2\|A\|^2`$; integrating the thermal semigroup gives $`\eta_0\le h\nu\le1/52`$. Hence

```math
\eta_L\le\frac{(26\eta_0)^{2^L}}{26}
\le\frac{2^{-2^L}}{26}.
```

Use one $`L`$-level block per logical qubit and choose $`kJ\eta_L/2\le\epsilon`$.
The native circuit then has

```math
n=k5^L,\qquad
m_T\le42k(J-1)\frac{5^L-1}{4},\qquad e_\diamond\le\epsilon.
```

The final correction is outside the charged interval. When $`\nu=0`$, storage is noiseless and this batching formula is unnecessary. These are explicit sufficient resources, with no optimality claim for the 42-T node.

## 7. Reading the comparison

| Noise family | Established conclusion at fixed payload and accuracy |
|---|---|
| Independent depolarization | Zero-T lifetime logarithmic in width; continuing processing bounds and matching regimes are proved in the baseline chapters |
| Cold weak relaxation and dephasing | Deterministic zero-T archive of width $`O(D\log^2D)`$ |
| Cold finite-inner-code region | Same archive order whenever the conditional logical Pauli entropy criterion is positive; repetition suffices for $`a^4>b(1-b)`$ |
| Pure amplitude damping | Zero-T polynomial-width feasibility exactly for $`b>1/2`$; the gate law at logarithmic width remains open for unrestricted encodings. The [one-excitation-per-group construction](linear_rail_processing.md) reaches the sharp excitation count with linear processing per gap. |
| Pure dephasing | Sharp zero-T width order $`D[k+\ln(D/\epsilon)]`$, proved in the thermal converse chapter |
| Nonpure thermal equilibrium | Universal Pauli-norm gate lower bound; stronger lifetime orders require the stated transfer regimes |

All rows use ideal processing gaps and count every persistent wire. Elementary gate noise, geometric routing, finite-speed resets, correlated baths, and practical constants require further analysis.
