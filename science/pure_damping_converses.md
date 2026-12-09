# Lifetime, processing and occupation bounds under pure amplitude damping

Under independent pure amplitude damping, an unknown qubit stored with zero internal T gates has lifetime at most quadratic in the number of physical qubits. The bound permits complex Clifford controls, arbitrary fixed preparations, and unrestricted encoding and decoding. Together with the [cold archive](cold_archive.md) and its [pure-damping inner codes](thermal_inner_codes.md), it gives, at fixed $`1/2\lt b\lt 1`$ and fixed half-diamond error $`0\lt\epsilon\lt1/2`$,

```math
c_{b,\epsilon}\frac{n}{\log^2 n}\ \le\ D_0(n)\ \le\ C_{b,\epsilon}n^2
```

for sufficiently large $`n`$. Here $`D_0(n)`$ is the maximum lifetime for one qubit at zero internal T count and $`b`$ is the survival probability of an excitation. The upper bound needs only a recovered Bell fidelity above one half by a fixed margin. The general lifetime exponent remains open.

| Additional hypothesis | Consequence at fixed noise and fidelity |
|---|---|
| $`k`$ logical qubits and an interval of $`L`$ rounds containing $`t`$ charged gates | $`kL=O((n+t)^2)`$ |
| Real Clifford controls and real resets in the interval | Zero-T interval length $`O(n)`$ |
| One excitation per quantum rail block, with jointly classical side records | Zero-T lifetime $`O(n/\log n)`$. At sufficiently large logarithmic width the optimal gate order is $`\Theta(D\log D)`$ for $`b>1/2`$. |
| One quantum block with exactly two excitations | $`F_e\le 1/K+(1-1/K)b^D`$ for a $`K`$-dimensional payload, even with arbitrary gap controls |
| Coherent superpositions of occupations up to $`r`$ | A qubit memory needs $`r=\Omega_b(\ln(D/\epsilon))`$. Section 10 gives a finite lower bound on its leading coefficient. |

The [thermal model](thermal_model.md) gives the channel and feasibility assumptions. The [thermal converses](thermal_converses.md) establish interval and rank methods for other parameter regimes. [Fixed excitation counts](rail_excitations.md), [sharp-count processing costs](linear_rail_processing.md) and [local repair](rail_repair_locality.md) develop the corresponding rail-memory results.

## 1. Finite-interval bound

Let $`K=2^k`$ be the dimension of the logical system, let $`F_e`$ be the fidelity with the normalized logical Bell state after encoding, storage and recovery, and suppose $`\delta=F_e-1/K>0`$. Let $`D`$ be the total number of independent noise layers and $`m_T`$ the total number of charged gates strictly between them. Throughout, $`0\lt b\lt 1`$, $`p=1-b`$, and logarithms without a base are natural. A half-diamond error of at most $`\epsilon`$ implies $`F_e\ge1-\epsilon`$. All persistent information and workspace occupy at most $`n`$ qubits. Each noise layer independently applies pure amplitude damping at every site. Its transverse attenuation is $`a=\sqrt b`$. Ideal gaps may contain arbitrary global Cliffords, replacement of a subsystem by an arbitrary fixed state independent of the retained system, and prescribed, counted $`T`$ or $`T^\dagger`$ gates. The fixed reset states can themselves be entangled or nonstabilizer. There is no protected record, postselection, or external measurement feedback. Initial encoding and final decoding may be arbitrary quantum channels.

For any contiguous interval of $`L\ge1`$ complete noise layers containing $`t`$ charged gates between its layers, set

```math
s=\mathrm{arcosh}(2/a-1)>0.
```

Then

```math
\boxed{\displaystyle
 L\delta\leq
 \frac{4e}{s^2}
 \big[1+(n+t/2)\ln 2\big]^2 .}
\qquad\text{(PD1)}
```

The circuit before the interval is an arbitrary channel from the logical input to the $`n`$ physical slots. The circuit after the interval is an arbitrary channel from those slots to the logical output. This convention allows all gates in either boundary gap to be absorbed into the corresponding endpoint. An untouched purifying reference is permitted throughout.

### Sensitivity to dephasing at a single cut

Let $`\Delta`$ dephase the entire physical register in its joint computational basis. Immediately after each of the $`L`$ selected noise layers insert the linear map

```math
G_z=\Delta+z(\mathrm{id}-\Delta).
```

Let $`F(z)`$ be the Bell overlap through this modified circuit. It is a polynomial of degree at most $`L`$. On the real segment $`0\le z\le1`$, the circuit is physical and $`0\le F(z)\le1`$. Its original value is $`F(1)=F_e`$.

Let $`F_j`$ be the fidelity when dephasing occurs at cut $`j`$ alone. Complete dephasing is a measure-and-prepare channel on the entire memory. The reference and the retrieved system are consequently separable across that cut. The overlap of any separable state with a normalized $`K`$-dimensional Bell state is at most $`1/K`$. Thus $`F_j\le1/K`$. The product rule at $`z=1`$ gives

```math
F'(1)=\sum_{j=1}^L (F_e-F_j)\ \geq\ L\delta .
\qquad\text{(PD2)}
```

### Complex disk bound from the physical width

Expand an operator in the unnormalized Hermitian Pauli basis as $`O=\sum_Q x_Q Q`$, and write $`\|O\|_{\mathcal P,1}=\sum_Q |x_Q|`$. Backward propagation below uses the trace dual, extended linearly in $`z`$. This convention keeps $`F(z)`$ holomorphic.

One-site damping has the backward action

```math
I\mapsto I,\qquad X\mapsto aX,\qquad Y\mapsto aY,\qquad
Z\mapsto bZ+(1-b)I .
```

On an $`I,Z`$-only Pauli string, the modified layer has absolute coefficient sum at most one. On a string containing $`X`$ or $`Y`$, $`G_z`$ supplies a factor $`z`$, and damping supplies at least one factor $`a`$. Each remaining site has coefficient sum at most one. Therefore the product layer with its probe is nonexpansive in $`\|\cdot\|_{\mathcal P,1}`$ throughout $`|z|\le1/a`$. The complex maps occur only in the polynomial estimate.

A Clifford permutes signed Pauli strings. A fixed-state replacement on subsystem $`A`$ sends $`Q_A\otimes Q_B`$ backward to $`\mathrm{Tr}(\sigma Q_A)\,I_A\otimes Q_B`$, whose coefficient magnitude is at most one. A T gate sends each Pauli to an expansion of coefficient sum at most $`\sqrt2`$. These bounds apply to each prescribed operation independently.

For the suffix channel $`\mathcal S`$ and a logical Pauli $`P`$, the observable $`\mathcal S^\dagger(P)`$ has operator norm at most one. Pauli orthogonality gives $`\sum_Q |x_Q|^2\le1`$ for this observable, and the $`4^n`$ physical Pauli strings give initial coefficient sum at most $`2^n`$. After propagating backward through the interval its operator norm is at most $`M=2^{n+t/2}`$, since operator norm is bounded by Pauli coefficient sum.

For clarity, with prefix $`\mathcal C`$ and deformed interval $`\mathcal A_z`$, the Pauli formula for normalized Bell overlap is

```math
F(z)=K^{-3}\sum_{P}
\mathrm{Tr}\big[\mathcal C(P)\,
     \mathcal A_z^{\mathrm{dual}}(\mathcal S^\dagger(P))\big].
```

Here $`P`$ ranges over the $`K^2`$ Hermitian logical Paulis. Each satisfies $`\|\mathcal C(P)\|_1\le K`$, because $`\mathcal C`$ is trace-norm contractive on Hermitian inputs. This proves

```math
|F(z)|\le M=2^{n+t/2}\quad (|z|\le1/a).
\qquad\text{(PD3)}
```

In particular, the disk radius exceeds one for every fixed, nonzero damping strength. This is the step that uses the restricted internal gate set.

### Bounding the derivative

Define $`H(w)=F((1+\cos w)/2)`$. On the real axis $`|H|\le1`$. Also

```math
\left|\frac{1+\cos(x+iy)}2\right|
=\left|\cos\!\left(\frac{x+iy}2\right)\right|^2
\le \frac{1+\cosh y}{2}.
```

It follows from (PD3) that $`|H|\le M`$ on the closed strip $`|\mathrm{Im} w|\le s`$. Applying the [three-lines theorem](https://www.ms.uky.edu/~rbrown/courses/ma773.s.08/notes.pdf) to the upper and lower halves separately gives

```math
|H(x+iy)|\le M^{|y|/s}.
```

The function is entire and bounded on each strip, as the theorem requires. On the circle of radius $`r=s/(1+\ln M)`$ centered at zero, the last bound is at most $`e`$. Cauchy's estimate gives $`|H''(0)|\le 2e/r^2`$. The chain rule gives $`H''(0)=-F'(1)/2`$. Combining with (PD2) proves (PD1).

### Lifetime and gate consequences

**Zero internal T gates.** Setting $`t=0,L=D`$ gives $`D=O_{b,\delta}((n+1)^2)`$. Equivalently, storage for $`D`$ rounds at fixed noise and accuracy requires $`\Omega(\sqrt D)`$ physical qubits at zero T count. As $`b\uparrow1`$, $`s^2\sim4(1-a)\sim2(1-b)`$, so the finite bound explicitly accounts for the weakening of the noise.

**Charged processing.** At fixed $`b,\delta`$, write $`C=4e/(\delta s^2)`$. For $`n\ge1`$, any interval with fewer than $`n`$ charged gates obeys $`L\le C(1+\tfrac32 n\ln 2)^2`$. Partition the circuit into full blocks of $`L_n=1+\lfloor C(1+\tfrac32 n\ln2)^2\rfloor`$ noise layers. Their interiors are disjoint, and each full block requires at least $`n`$ gates. Thus

```math
m_T\ge n\left\lfloor\frac{D}{L_n}\right\rfloor
=\Omega_{b,\delta}(D/n)-O(n).
```

In particular $`n=\Theta(\log D)`$ forces $`m_T=\Omega(D/\log D)`$ at fixed noise and target accuracy. The sharp gate count at that width remains open.

**Cost of deferring recovery.** The width factor in (PD3) came only from bounding the Pauli coefficient sum of the suffix's logical readouts. Suppose one elects to implement final recovery by a fixed, measurement-free Clifford/T/reset circuit using $`t_{\mathrm{end}}`$ T gates, with arbitrarily many fresh endpoint ancillas. Propagating each logical output Pauli backward through that implementation gives coefficient sum at most $`2^{t_{\mathrm{end}}/2}`$. The full-storage proof then works with $`M=2^{(m_T+t_{\mathrm{end}})/2}`$, irrespective of width. At fixed damping and fidelity gap, $`m_T+t_{\mathrm{end}}=\Omega(\sqrt D)-O(1)`$. In particular, an archive with zero internal T gates under these extra endpoint conventions requires $`\Omega(\sqrt D)`$ T gates in its final decoder. The main theorem imposes no such implementation restriction on the decoder.

**Classical and quantum lifetimes.** The [cold archive](cold_archive.md) stores a classical record with failure probability at most $`D\exp(-c_b r)`$ on $`O(r)`$ wires. This gives an exponential lifetime for one classical bit. Equation (PD1) gives an at-most-quadratic lifetime for an unknown qubit with the same allowed operations and physical noise. The argument charges the loss of entanglement at a complete dephasing cut, which is why it distinguishes the two tasks.

## 2. Dependence on the logical payload

At fixed $`b\in(0,1)`$ and $`F_e\ge f>1/2`$, any interval of $`L`$ rounds with $`t`$ internal T gates satisfies

```math
 kL=O_{b,f}\big((n+t)^2\big).
\qquad\text{(PD4)}
```

Use the same dephasing polynomial as in Section 1. For $`0\le z\le1`$, at least one of the $`L`$ dephasings occurs with probability $`1-z^L`$. Every such branch is entanglement breaking. Thus $`F(z)\le K^{-1}+z^L`$. Set $`z_0=K^{-1/L}`$. The bound on $`[0,z_0]`$ is now $`2/K`$. Define

```math
H_0(w)=F\big(z_0(1+\cos w)/2\big),\qquad
u=\mathrm{arcosh}(2/z_0-1),\qquad
v=\mathrm{arcosh}(2/(az_0)-1).
```

On the real axis $`|H_0|\le2/K`$, and on the strip of half-width $`v`$, $`|H_0|\le M=2^{n+t/2}`$. At $`w=iu`$, the argument of $`F`$ is one. The three-lines theorem yields

```math
 v\ln(Kf/2)\le u\ln(KM/2).
```

For $`k\ge3`$, $`\ln(Kf/2)\ge(k/3)\ln2`$, and $`v\ge s>0`$. When $`L\ge k`$, writing $`z_0^{-1}=\exp(k\ln2/L)`$ gives $`u=O(\sqrt{k/L})`$. High fidelity implies $`n\ge k`$ because factoring through a system of dimension $`2^n\lt 2^k`$ gives Bell overlap at most $`2^{n-k}\le1/2`$. These observations give (PD4). For $`L\lt k`$ the inequality follows from $`n\ge k`$. For $`k=1,2`$ use (PD1).

At zero T count this yields $`D=O(n^2/k)`$. In particular, a memory carrying a fixed positive fraction of a logical qubit per physical qubit has at most linear lifetime, even with complex Clifford gates and arbitrary fresh states. Partitioning into blocks of a sufficiently large constant times $`n^2/k`$ also gives $`m_T=\Omega_{b,f}(kD/n)-O_{b,f}(n)`$.

## 3. Transpose-preserving controls

Suppose the Clifford gates in an interval are real up to global phase in the damping basis and all replacements there prepare real density matrices. Encoding and final decoding may be complex. For zero internal T gates in this interval,

```math
 L\le\frac{n\ln2+\ln(2/\delta)}{-\ln a},
 \qquad \delta=F_e-1/K>0 .
\qquad\text{(PD5)}
```

Let $`\tau`$ be full matrix transposition in the computational basis of the memory and insert $`J_z=(\mathrm{id}+\tau)/2+z(\mathrm{id}-\tau)/2`$ after each selected layer. This is a linear proof device. The damping and every real control channel commute with transposition. Expanding the product, every term containing an even number of transposes gives the original fidelity $`F_e`$. Every odd term gives the same score $`F_-`$, with one transpose between two quantum channels. Moving that transpose through the final channel conjugates its Kraus operators and transposes its logical output. Consequently the logical Choi matrix is the output partial transpose of a density matrix. Since the partially transposed Bell projector equals the swap divided by $`K`$, $`F_-\le1/K`$, including for complex endpoints.

The polynomial is therefore exactly

```math
F_J(z)=\frac{F_e+F_-}{2}+\frac{F_e-F_-}{2}z^L.
```

Transposition is diagonal on Pauli strings, and each transpose-odd string has an odd number of $`Y`$ factors. Its image under damping has absolute coefficient sum at most $`a`$. The disk bound of Section 1 holds for the new probe as well. Cauchy's coefficient estimate gives $`(F_e-F_-)/2\le 2^n a^L`$, proving (PD5). A complex reset state can supply an internal phase reference, so the real-state hypothesis is material.

The same polynomial identity holds whenever each *complete control gap*, as a channel, commutes with transposition. If their implementations use a total of $`t`$ T gates, Section 1 bounds the disk norm by $`2^{n+t/2}`$. Thus $`L\ln(1/a)\le(n+t/2)\ln2+\ln(2/\delta)`$. At logarithmic width a circuit with these real gap channels needs $`\Omega(D)`$ internal T gates.

## 4. A rank bound for one-excitation rail blocks

Fix $`p=1-b\in(0,1)`$. Immediately before each physical noise layer suppose the wires have a prescribed partition into quantum blocks and classical records. The partition may change between rounds. Each quantum block is supported on its one-excitation subspace. The records are diagonal in the joint computational basis, including their correlations with data and reference. Quantum blocks may have different sizes and be entangled with each other or the reference. All Clifford controls may be complex. The following argument still works if a block can be in the vacuum, provided it has no coherence between vacuum and one excitation at a noise entrance.

**Exact block channel.** On the one-excitation space the no-jump Kraus operator is $`\sqrt b I`$. A jump at site $`i`$ maps $`|i\rangle`$ to the block vacuum with amplitude $`\sqrt p`$. Summing over the unobserved loss location gives exactly $`b\,\mathrm{id}+p\mathcal R_{\rm vac}`$, including when the block has a reference. Here $`\mathcal R_{\rm vac}`$ traces out the block and supplies the vacuum. On a classical site the same formula with a one-site reset holds after computational dephasing. Thus for the purposes of this protocol we can use a globally defined extension with independent whole-block reset masks, plus deterministic dephasing on the classical sites. The averaged circuit agrees on every reachable input at each noise entrance. A sampled mask is a proof variable. The circuit itself may use any erasure flag physically present in its output.

**Rank accounting.** Work backward on a specified interval of $`L`$ layers. Enclose all Pauli labels in the range of the suffix's adjoint in a binary linear space $`V`$, initially of dimension at most $`2n`$. A Clifford permutes labels symplectically. An input-independent fixed reset removes the label on the replaced subsystem and multiplies by a scalar. A T gate adds at most one generator since the two possible labels in its image differ by the same single-site Pauli. These statements hold even with nonstabilizer reset states.

On a live branch, first remove labels with an $`X`$ component on any classical site by the deterministic dephasing. For the remaining space let $`h`$ be the rank of its $`X`$ projection onto the quantum sites, counting $`Y`$ as having an $`X`$ component. Choose $`h`$ coordinate functionals giving a pivot set. A reset of a quantum block kills every term with a transverse factor there. Each selected pivot on an erased block therefore imposes an independent linear constraint. Further label deletions can only reduce dimension. The expected rank loss is at least $`ph`$, even if several pivots share one block. With probability at least $`p^h`$ all distinct pivot blocks are erased. All remaining labels are then diagonal. The suffix adjoint takes values in a commuting algebra, so the suffix factors through full computational dephasing and is entanglement breaking. Stop the branch on that event.

Let $`P_{\rm stop}`$ be the probability of ever stopping. Stopped trajectories have Bell fidelity at most $`1/K`$, giving $`P_{\rm stop}\le d=(1-F_e)/(1-1/K)`$. For $`0\lt d\lt 1`$, write $`A=\sum_j\Pr(\mathrm{live}_j)`$, $`H=\sum_j\mathbb E[\mathbf 1_{\mathrm{live}_j}h_j]`$. Counting rank across all layers, disjoint first-stop events, and Jensen's inequality give

```math
A\ge L(1-d),\qquad 2n+t\ge pH,\qquad
d\ge A p^{H/A}.
```

Hence, with $`[x]_+=\max(x,0)`$,

```math
 2n+t \ge
 pL(1-d)\,
 \frac{[\ln(L(1-d)/d)]_+}{\ln(1/p)}.
\qquad\text{(PD6)}
```

One may use a guaranteed fidelity $`1-\epsilon`$ in $`d`$, which also covers perfect fidelity by using any valid positive error allowance. The proof adapts the repository's rank and stopping argument for other thermal regimes to the exact whole-block channel induced by the rail promise. At fixed $`b`$ and fixed error below the entanglement-breaking threshold, zero internal T gates imply $`n=\Omega(D\log D)`$, or $`D=O(n/\log n)`$. In the dual-rail architecture, the known construction therefore comes within one logarithmic factor of optimal zero-T lifetime.

**Stabilizer codes of fixed excitation number.** The rail obstruction also covers a predetermined stabilizer code space of fixed total excitation, even if the description specifies no physical rail pairs. The computational diagonal of its code projector is supported on an affine binary space cut out by its diagonal stabilizers. Parametrize the supported strings by $`x_j(u)=v_j\cdot u+c_j`$ over the binary field. Constancy of Hamming weight makes $`\sum_j(-1)^{c_j}(-1)^{v_j\cdot u}`$ constant in $`u`$. Independence of the binary characters implies that for each nonzero $`v`$, the number of coordinates with $`(v,0)`$ equals that with $`(v,1)`$. Pair those opposite coordinates. Exactly one bit in each pair is one on every supported string. The remaining coordinates are fixed. Consequently a protocol supported on such prescribed spaces at every noise entrance satisfies the physical hypothesis of (PD6), with fixed coordinates counted as classical.

**Where the extension fails.** Consider all three weight-two strings on three qubits. They span a qutrit, and this subspace has fixed excitation number. It cannot be modeled exactly by a distribution over predetermined subsets of sites to reset to zero, with identity on other sites. Label the three strings by their two-site supports $`A`$. Each has no-loss probability $`b^2`$. For $`|A\rangle\langle B|`$, preserving that matrix unit under a reset mask $`S`$ requires missing both $`A`$ and $`B`$. Its required coefficient is also $`b^2`$. All three no-hit events must therefore agree almost surely. A nonempty mask must hit all three edges of the triangle. Further, for $`A=\{i,j\}`$ and $`B=\{i,k\}`$, producing $`|j\rangle\langle k|`$ requires $`S\cap(A\cup B)=\{i\}`$, with coefficient $`pb>0`$. That mask misses $`\{j,k\}`$, contradicting the no-hit condition. Thus even this small example lies beyond the sampled site-reset reduction.

## 5. Optimal gate order at logarithmic rail width

For every fixed $`1/2\lt b\lt 1`$, a fixed payload and a fixed small half-diamond error, the minimum gate order in the rail architecture at a sufficiently large constant times $`\log D`$ physical width is

```math
 m_T=\Theta_b(D\log D).
\qquad\text{(PD7)}
```

The lower bound follows from (PD6). For the upper bound, encode each qubit of an outer memory into a constant-size stabilizer code and dual-rail encode every physical qubit of that inner code. Each rail pair exposes its erasure flag after its inverse Clifford encoder. Erasure probability is $`p\lt 1/2`$, independent across pairs and rounds.

Here is an existence argument for the fixed inner code. For a uniformly random $`[[q,1]]`$ stabilizer code and an erased set of $`e`$ sites, the probability that some nonidentity Pauli supported there commutes with the stabilizer is at most $`(4^e-1)(2^{q+1}-1)/(4^q-1)`$. This overcounts failures by including harmless stabilizers. Choose $`p\lt \alpha\lt 1/2`$. For $`e\le\alpha q`$ the bound decays exponentially in $`q`$, and the binomial probability of $`e>\alpha q`$ does as well. Fix a finite code whose uncorrectable-mask probability $`\eta`$ is at most $`1/20`$. The required block size can grow as $`b`$ approaches $`1/2`$.

The erasure flags allow exact recovery on every correctable mask. For example, conditionally replace erased inner sites by maximally mixed qubits, extract a fixed stabilizer syndrome, and apply the correction from a finite mask/syndrome lookup. On an uncorrectable mask conditionally replace the decoded qubit by $`I/2`$. All masks and syndromes can be used coherently with reversible Boolean gates, controlled Paulis, controlled swaps and resets in a fixed finite Clifford+T circuit. The resulting logical channel is exactly $`(1-\eta)\mathrm{id}+\eta\mathcal R_{I/2}`$, with all trials included. Different inner blocks and uses give independent replacement noise.

For a concrete instance take $`b=7/8`$. Encode one qubit in the five-qubit distance-three code, then dual-rail encode each of its five qubits on ten physical rails. Correct all masks with at most two erased pairs and deliberately return $`I/2`$ on every other mask. The effective depolarizing strength is exactly $`\Pr[\mathrm{Bin}(5,1/8)\ge3]=263/16384\lt 1/20`$.

Now run the [counted depolarizing-memory construction](weak_noise_tradeoff.md) on these effective qubits with batch size one. It uses $`O(\log D)`$ virtual width and $`O(D\log D)`$ gates at fixed payload and error. Each virtual wire has constant physical overhead for this fixed $`b`$, and implementing the inner maps adds $`O(\log D)`$ gates per round. All quantum wires can be dual-rail encoded before the next physical layer, with gap-only scratch reset to computational basis states. This proves the claimed upper bound. For unrestricted pure-damping protocols at this width, (PD1) gives a one-qubit lower bound of $`\Omega(D/\log D)`$.

## 6. One layer with exactly two excitations

Let one unknown qubit be encoded in the weight-two subspace of $`m`$ physical sites. Only those sites cross the noise layer. The encoder and decoder may be arbitrary quantum channels. The environment is inaccessible. The receiver can distinguish how many excitations survived by their orthogonal output sectors. All loss outcomes contribute to the score.

| Sites | Best Bell fidelity after exactly one loss | Best Bell fidelity over all trials |
|---|---:|---:|
| $`3`$ | $`5/8`$ | $`(1+3b)/4`$ |
| $`m\ge4`$ | $`3/4`$ | $`1/4+b-b^2/4`$ |

Two sites have a one-dimensional weight-two subspace. In both rows the best half-diamond error for the full layer is exactly one minus its listed fidelity. The constructions give depolarizing logical channels, for which this identity holds. Conversely, a Bell input and a projection onto its original Bell state lower-bound the half-diamond error by $`1-F_e`$.

### The loss channel and its cloning bound

Write $`|st\rangle`$ for occupation of sites $`s\lt t`$. Zero, one, and two losses have respective probabilities $`b^2,2bp,p^2`$, where $`p=1-b`$, for every encoded state. Zero losses preserve the state. Two losses leave the vacuum. Conditional on one loss, encode the basis into two formal particle labels by the isometry

```math
 W|st\rangle=(|s\rangle|t\rangle+|t\rangle|s\rangle)/\sqrt2 .
```

The channel to the surviving excitation is $`\mathrm{Tr}_2(W\rho W^\dagger)`$. In fact $`(I\otimes\langle j|)W`$ deletes $`j`$ from each occupied pair containing $`j`$, with factor $`1/\sqrt2`$, precisely the normalized physical Kraus operators. Either label has the same marginal. Applying the same receiver to each of the two labels therefore makes two equally good copies of the logical state, including their correlations with a reference.

Let $`P_{RB}`$ denote the normalized $`K`$-dimensional Bell projector. On a reference and $`N`$ receiver outputs,

```math
 \left\|\sum_{i=1}^N P_{RB_i}\otimes I_{\ne i}\right\|_\infty
 \le 1+(N-1)/K .
 \qquad\text{(PD8)}
```

To see this, let $`A_i`$ insert the Bell vector on $`RB_i`$ into a tensor product of the other outputs. The sum is $`AA^\dagger`$ for the block row $`A=[A_1,\ldots,A_N]`$. The diagonal Gram blocks $`A_i^\dagger A_i`$ are identities. For $`i\ne j`$, contracting two normalized Bell vectors gives $`A_i^\dagger A_j`$ equal to a relabeling of one tensor factor divided by $`K`$. For any block vector with component norms $`v_i`$, the Gram quadratic form is thus bounded by $`\sum_i v_i^2+\sum_{i\ne j}v_i v_j/K`$, proving (PD8). Equal marginals have Bell fidelity at most $`1/K+(1-1/K)/N`$. For two qubit outputs the ceiling is $`3/4`$. Across all outcomes the upper bound is

```math
 b^2+\tfrac34(2bp)+\tfrac14p^2
 =\tfrac14+b-\tfrac14 b^2.
 \qquad\text{(PD9)}
```

### Why three sites fall short

Label a three-site weight-two basis vector by its empty site. The normalized one-loss channel from this hole basis to the surviving-site basis has Kraus operators $`(|j\rangle\langle k|+|k\rangle\langle j|)/\sqrt2`$, one for each unordered pair $`j,k`$. Its unnormalized Choi matrix in input–output order is

```math
 J=(I+\mathsf S_3)/2-\sum_i |ii\rangle\langle ii|,
```

where $`\mathsf S_d`$ swaps two $`d`$-dimensional factors. For any trace-preserving qubit-to-qutrit encoder $`E`$ and qutrit-to-qubit receiver $`R`$, put $`H=(\bar E\otimes R^\dagger)(P_2)/2`$, where the bar conjugates Kraus matrices and $`P_2`$ is the normalized two-qubit Bell projector. Expansion in input matrix units gives $`F_e=\mathrm{Tr}(JH)`$. Positivity and trace preservation imply $`H\ge0`$, $`\mathrm{Tr}_1H=I_3/4`$ and $`\mathrm{Tr}H=3/4`$.

Write $`\Gamma`$ for transpose on the second factor and $`\rho=\bar E(I_2/2)`$. From $`P_2^\Gamma=\mathsf S_2/2\le I/2`$ and unitality of the conjugated $`R^\dagger`$, one gets $`H^\Gamma\le\rho\otimes I_3/2`$. Hence

```math
 \mathrm{Tr}(\mathsf S_3 H)
 =3\langle\Omega_3|H^\Gamma|\Omega_3\rangle\le 1/2 .
```

Dropping the nonpositive diagonal term of $`\mathrm{Tr}(JH)`$ gives $`F_e\le 3/8+1/4=5/8`$. The bound includes noisy encoders and every two-dimensional encoding plane. To attain it, store the qubit as one excitation on two sites, and prepare the third site excited. Conditional on one loss, the survivor's location tells whether the logical qubit survived. It survives with probability $`1/2`$. After loss of the logical excitation return $`I/2`$. Over all trials this returns the qubit with probability $`b`$ and $`I/2`$ otherwise.

### A four-site code attaining the ceiling

Number the sites $`0,1,2,3`$ around a square and set $`t_s=i^s`$. The coefficients $`c_{st}`$ are $`1/\sqrt{12}`$ on adjacent pairs and $`2/\sqrt{12}`$ on opposite pairs. The two logical basis states are

```math
 |0_L\rangle=\sum_{s\lt t}c_{st}|st\rangle,\qquad
 |1_L\rangle=\sum_{s\lt t}t_s t_t c_{st}|st\rangle .
 \qquad\text{(PD10)}
```

For an explicit decoder, label four internal basis vectors $`a=(0,0),\,e=(0,1),\,c=(1,0),\,d=(1,1)`$. The first digit is an auxiliary system and the second is the clone. Consider the two symmetric tensors

```math
 |\psi_0\rangle=(2|aa\rangle+|cd\rangle+|dc\rangle)/\sqrt6,\qquad
 |\psi_1\rangle=(2|dd\rangle+|ae\rangle+|ea\rangle)/\sqrt6 .
```

They are orthonormal. Use the unitary $`U`$ with row $`s`$ equal to $`(1,-t_s^2,-t_s^{-1},t_s)/2`$ in the displayed basis order. Both transformed tensors $`(U\otimes U)|\psi_\ell\rangle`$ have zero amplitude for equal site labels, as follows from $`U_{sa}^2+U_{sc}U_{sd}=U_{sd}^2+U_{sa}U_{se}=0`$. Their amplitudes on distinct unordered pairs are exactly (PD10) under $`W`$. Thus the implementation uses ordinary qubit sites with at most one excitation at each site.

Upon one loss, apply $`U^\dagger`$ on the single-survivor space and discard its auxiliary digit. Tracing either tensor label and that auxiliary digit sends logical $`|0\rangle\langle0|`$ to $`\mathrm{diag}(5/6,1/6)`$, interchanges those populations for $`|1\rangle\langle1|`$, and multiplies $`|0\rangle\langle1|`$ by $`2/3`$. The recovered map is $`\rho\mapsto (2/3)\rho+I_2/6`$. Decode the undamaged subspace isometrically and return $`I/2`$ on vacuum. This attains (PD9) and leaves the logical qubit in a depolarizing channel with visibility $`b^2+4bp/3`$. Additional sites can remain unoccupied. Four is the smallest width attaining (PD9) at $`0\lt b\lt 1`$.

For example, at $`b=7/8`$ the exact all-trial scores are $`29/32`$ and $`239/256`$. Their difference is $`7/256`$. A single unencoded damping qubit with the identity receiver scores $`(1+\sqrt b)^2/4`$, which exceeds (PD9) by $`\sqrt b(1-\sqrt b)^2(2+\sqrt b)/4`$ throughout $`0\lt b\lt 1`$. The gain quantified here comes from the fourth site under the fixed-two-excitation constraint.

The representation extends to a payload $`K=2^k`$. With $`K^2`$ sites, label a single particle's internal basis by $`(j,c)`$ and use the symmetric isometry

```math
 |\ell\rangle\longmapsto
 \frac{\sum_{j=0}^{K-1} \bigl(|j,\ell\rangle|j,j\rangle+
                |j,j\rangle|j,\ell\rangle\bigr)}{\sqrt{2(K+1)}} .
```

Use $`U^{\otimes k}`$ on each label, grouping the binary digits of $`j,c`$ in pairs. The equal-site amplitude is proportional to $`\sum_j (U^{\otimes k})_{s,(j,\ell)}(U^{\otimes k})_{s,(j,j)}`$, a product of vanishing one-digit sums by the two identities above. Tracing the lost label and the survivor's $`j`$ register after undoing the rotation gives $`\rho\mapsto[(K+2)\rho+I_K]/[2(K+1)]`$. Its Bell fidelity $`(K+1)/(2K)`$ reaches (PD8). Here $`K^2`$ is a sufficient site count. Minimality was proved above for $`K=2`$.

## 7. Repeated loss from a two-excitation block

Before every damping layer, suppose all quantum data are held in a single block with exactly two excitations. Its site count and placement may vary. All other persistent registers, if present, are jointly diagonal in the computational basis, also in their correlations with the block and reference. Control between layers can be any quantum channel consistent with this entrance condition. For a $`K`$-dimensional payload and $`D`$ layers,

```math
 \boxed{\displaystyle F_e\le \frac1K+\left(1-\frac1K\right)b^D.}
 \qquad\text{(PD11)}
```

In particular a qubit target $`F_e\ge 1/2+\delta`$ requires $`D\le \ln(1/(2\delta))/\ln(1/b)`$, independently of site count, processing cost and record size. For $`b=7/8`$ and target $`F_e\ge0.9`$, even the second layer is excluded, since (PD11) then gives $`113/128\lt 0.9`$.

To prove this, condition on the sequence of loss **counts** in the block. Their probabilities $`b^2,2bp,p^2`$ are independent of the logical state and the past, since the excitation count is fixed at each entrance. Conditional on one loss, the isometry $`W`$ supplies two equal receiver marginals. Classical records can be copied in their known basis, including when they are correlated with the input. Apply each record's noise and each later control to the appropriate copies. A zero-loss layer continues one receiver. At a subsequent single loss, split each current receiver into two by the same construction. By induction, after $`h`$ single losses and no double loss there is a joint state with $`2^h`$ receiver marginals, each equal to the actual conditional reference–output state. The proof constructs a mathematical extension for each specified sequence. Averaging over sequences gives the physical score. Positivity ensures that conditioning on earlier counts preserves the promised support. A deterministic dephasing of the classical registers at each entrance also ensures the argument applies when the classicality promise was made for the averaged state. This insertion preserves the actual averaged circuit and makes every conditional branch classical there.

A double loss leaves only the classical records and the vacuum, making the branch entanglement breaking. Its Bell score is at most $`1/K`$. On the other branches apply (PD8) with $`N=2^h`$. The excess above $`1/K`$ is bounded by $`1-1/K`$ times the expectation of $`2^{-h}`$ on histories without a double loss. This expectation equals $`(b^2+(2bp)/2)^D=b^D`$, which proves (PD11).

If the block is the entire persistent state across each layer, a double loss erases every correlation with the reference. That branch scores $`1/K^2`$. Writing $`P_{\rm live}=(1-p^2)^D`$ gives the stronger bound

```math
 F_e\le \frac{1-P_{\rm live}}{K^2}+\frac{P_{\rm live}}{K}
       +\left(1-\frac1K\right)b^D .
 \qquad\text{(PD12)}
```

For $`D=1,K=2`$, this recovers the attainable four-site bound (PD9). The large-$`D`$ leading term in (PD12) is also attainable with arbitrary control gaps, even at fixed width. Use $`2K`$ sites and encode each computational symbol into its own pair of excited sites. After zero losses keep the encoded state. A single survivor identifies its pair perfectly but dephases that logical basis. Reprepare the identified pair. On vacuum prepare a fixed pair. These are prescribed recovery channels with no external record. The all-no-loss history is quantum identity, histories with at least one single loss and no double loss are computational dephasing, and histories with a double loss are replacement. The achieved score is

```math
 \frac{1-P_{\rm live}}{K^2}+\frac{P_{\rm live}}{K}
       +\left(1-\frac1K\right)b^{2D}.
```

Since $`b\lt 1-p^2`$ for $`0\lt b\lt 1`$, the upper and lower bounds give the exact asymptotic at fixed $`K,b`$ and width at least $`2K`$, with arbitrary gaps and no additional persistent records,

```math
 \lim_{D\to\infty}\frac{F_{\rm opt}(D)-1/K^2}{(1-p^2)^D}
 =\frac1K-\frac1{K^2}.
 \qquad\text{(PD13)}
```

The leading term measures the classical basis information surviving above the replacement baseline. The finite-$`D`$ quantum optimum beyond one round remains open. The [many-excitation benchmark](rail_benchmark.md) treats the higher-count regime. Equation (PD11) counts two excitations across all quantum sites together. If the memory holds additional quantum data elsewhere, those sites must be included and the total excitation count recalculated.

The same proof gives a charge-dependent bound for a single block with exactly $`q`$ excitations. Represent each occupied set by the normalized symmetric tensor on its $`q`$ distinct site labels. Conditional on $`j`$ survivors, the physical channel traces out $`q-j`$ labels, as can be checked on a pair of occupation basis vectors by summing over common lost subsets. For $`j\ge1`$, partition the labels into $`\lfloor q/j\rfloor`$ disjoint groups of $`j`$ and discard any leftover labels. Each group has the required survivor marginal. The factor $`b`$ in (PD11) is therefore replaced by

```math
 B_q(b)=\sum_{j=1}^{q}\binom qj b^j p^{q-j}
                 \frac{1}{\lfloor q/j\rfloor}.
```

In particular $`B_1=B_2=b`$. This bound addresses a single block with prescribed total excitation, at arbitrary width.

## 8. Clifford encoding and exact refresh

The four-site optimum admits unrestricted endpoints. Internal Clifford recovery has a further constraint.

**A six-site Clifford encoder reaches the same one-loss fidelity.** Use a two-site one-excitation block $`A`$ and a four-site one-excitation block $`B`$ with basis $`I,X,Y,Z`$. Prepare $`B`$ in a fixed superposition with squared amplitudes $`p_I=3/4`$ and $`p_X=p_Y=p_Z=1/12`$. On the input apply $`X,Z`$ controlled by their respective flag bits in $`B`$, using CNOT and controlled-$`Z`$. A fixed flag phase accounts for $`Y`$. Then dual-rail encode the input into $`A`$ with a Clifford. The isometry is

```math
 |\psi\rangle\longmapsto\sum_{\mu}\sqrt{p_\mu}\,
             \sigma_\mu|\psi\rangle_A|\mu\rangle_B .
```

The $`A`$ marginal is the depolarizing clone of visibility $`2/3`$. The $`B`$ marginal contains another such clone accessible to a fixed receiver. Indeed the symmetric construction in Section 6 dilates this same channel to $`A`$, with its other clone in the dilating environment. The four independent Pauli Kraus operators above give a minimal dilation, so an isometry from $`B`$ into that environment followed by the other clone's receiver achieves the same marginal. Upon one loss the surviving block is distinguishable and the appropriate receiver is used. The encoder uses only Clifford gates and an input-independent nonstabilizer preparation of the kind allowed by the model. Extraction of the clone is an unrestricted endpoint operation.

**An exact return to the four-site code erases the state.** Let $`S`$ be the two-dimensional space in (PD10). Suppose the only input carrying information into a control gap is that four-site block immediately after damping, with $`0\lt b\lt 1`$. The gap consists of fixed Cliffords and fixed-state replacements or discards. It may use fresh joint ancillas. Its only retained output is a four-site block, and it must put that output inside $`S`$ with certainty for every encoded input. Then the gap is a replacement channel on the entire physical input space.

First, every physical Pauli mapping $`S`$ onto itself acts as a scalar there. Its bit flip must translate the set of all six weight-two words onto itself, since $`|0_L\rangle`$ has full support on that set. The only possible translations are the zero string and the all-ones string. To see this, a translation preserving weight must intersect each pair in exactly half the translation's weight, forcing all four of its bits to agree. Put $`r_A=i^{s+t}`$ for the pair $`A=\{s,t\}`$. The values of $`r_A`$ cover all fourth roots of unity. On each supported word a Pauli supplies a sign $`s_A=\pm1`$, up to a common phase. With zero translation, preservation of both basis vectors requires $`s_A=\alpha+\beta r_A`$ and $`s_A r_A=\gamma+\eta r_A`$. Equating the quadratic polynomial on four roots forces $`\beta=\gamma=0`$, giving a scalar. With all bits flipped, $`c_{A^c}=c_A`$ and $`r_{A^c}=-1/r_A`$. Relabeling the signs then requires $`s_A=\alpha+\beta r_A`$ and $`s_A/r_A=\gamma+\eta r_A`$. This forces $`\alpha=\eta=0`$ and $`s_A\propto r_A`$, incompatible with real signs.

Second, the gap channel $`G`$ has Pauli covariance. For every input Pauli $`P`$ there is an output Pauli $`Q_P`$ with $`G(P\rho P^\dagger)=Q_P G(\rho)Q_P^\dagger`$. A Clifford transports the Pauli, and discarding or replacing a subsystem deletes its Pauli factor. This argument works for arbitrary fresh states.

The damped maximally mixed code state has support on the vacuum and on the whole one-survivor space. In the internal basis used for (PD10), its normalized one-survivor branch has eigenvalues $`5/12,1/12,1/12,5/12`$. By positivity, the vacuum and each singleton must separately map into $`S`$. Put $`\omega=G(|0000\rangle\langle0000|)`$. Each $`Q_{X_j}`$ sends its support into $`S`$. If $`\omega`$ has rank two, that Pauli preserves $`S`$ and acts scalarly. If $`\omega`$ has rank one, its spanning vector and the Pauli image must be proportional. Otherwise they would span $`S`$, which the Pauli would preserve because its square is a scalar. In either case $`Q_{X_j}\omega Q_{X_j}^\dagger=\omega`$.

Covariance now gives $`G(|x\rangle\langle x|)=\omega`$ on every computational basis word, hence $`G(I/16)=\omega`$. Positivity puts every output on the support of $`\omega`$. Every $`Q_P`$ preserves that support by covariance of $`I/16`$, so it acts there as a scalar, either by dimension one or by the result for $`S`$. Averaging over all input Paulis then gives $`G(\rho)=\omega`$ for every density matrix $`\rho`$. This proof concerns an exact unflagged return to this particular code. Extra retained syndrome or Pauli-frame registers can hold correlations with the block and change the conclusion.

## 9. Coherence between occupation numbers

Suppose the quantum register is supported on occupations $`0,\ldots,r`$ at each noise entrance. Amplitudes on different total excitation numbers may interfere. There may be arbitrary additional jointly classical registers, including classical correlations with the reference and quantum data, and arbitrary ideal gap controls. For one logical qubit the dimension-independent bound is

```math
 F_e\le \frac12+\frac12
     \left[1-\left(\frac{p}{2-p}\right)^{2r}\right]^{D/2}.
 \qquad\text{(PD14)}
```

For $`p\lt 1/2`$, the [fixed-count construction](rail_excitations.md) and (PD14) give the matching order $`\Theta_p(\ln(D/\epsilon))`$ for the minimum hard cutoff at half-diamond accuracy $`0\lt \epsilon\le\epsilon_0\lt 1/2`$. The constants can depend on $`\epsilon_0`$. Equation (PD14) assumes a hard cutoff. At loss probability one eighth, a [mean total excitation bound](#mean-total-excitation-at-loss-probability-one-eighth) also covers states with tails above any proposed cutoff.

**Distinguishability in the environment.** Denote product damping at survival $`s`$ by $`\mathcal A_s`$. Its complementary channel for physical survival $`b`$ is $`\mathcal A_p`$, by the sitewise isometry $`|1\rangle\mapsto\sqrt b|10\rangle+\sqrt p|01\rangle,\ |0\rangle\mapsto|00\rangle`$. On a matrix unit labeled by occupied subsets $`x,y`$,

```math
 \mathcal A_s(|x\rangle\langle y|)
 =\sum_{T\subseteq x\cap y}(1-s)^{|T|}
 s^{(|x|+|y|)/2-|T|}|x\setminus T\rangle\langle y\setminus T|.
```

This algebraic formula extends to $`s>1`$. The composition law $`\mathcal A_s\mathcal A_t=\mathcal A_{st}`$ follows sitewise, so $`\mathcal A_{1/p}`$ is the linear inverse of $`\mathcal A_p`$. Write the extended formula at $`s=1/p`$ as a signed sum of completely positive jump maps, each sign being $`(-1)^{|T|}`$. Their unsigned sum has adjoint value on the identity equal to $`(s+|1-s|)^w`$ on a weight-$`w`$ word. Consequently the signed map on a Hermitian operator of support at weight at most $`r`$ has induced trace norm at most $`M_r=(2/p-1)^r`$. Indeed apply the triangle inequality to the positive and negative parts of that operator and take the trace of the unsigned sum. Damping preserves the cutoff. For orthogonal unit vectors $`u,v`$ within it, the environment states $`\mathcal A_p(|u\rangle\langle u|)`$ and $`\mathcal A_p(|v\rangle\langle v|)`$ therefore have trace distance at least $`M_r^{-1}`$. Here trace distance includes the factor $`1/2`$.

**Contraction of entanglement.** For a pure state of a qubit reference and the memory let $`C=2\sqrt{\det\rho_R}`$, and for mixed states take the minimum ensemble average of this quantity (the convex-roof concurrence). Local processing on the memory cannot increase it on average. For a pure input, conditioning on Kraus outcomes decomposes the original reference marginal and $`2\sqrt{\det\rho_R}`$ is concave. The mixed-state statement follows by refining an optimal ensemble. For jointly classical flags this also gives equality between the flagged concurrence and the probability-weighted branch concurrences, by convexity in one direction and by reading the flag in the other.

For a pure input in Schmidt form $`\sqrt\lambda|0,u\rangle+\sqrt{1-\lambda}|1,v\rangle`$, use a distinguishing measurement on the environment for the two states above and refine it to rank-one outcomes $`j`$. Their two probability laws $`x_j,y_j`$ have total variation at least $`M_r^{-1}`$. Conditional on the outcome, the reference and receiver are pure. The contribution to average concurrence is at most $`2\sqrt{\lambda(1-\lambda)}\sqrt{x_j y_j}`$, by bounding the determinant of the unnormalized reference state by the product of its diagonal entries. Cauchy–Schwarz gives $`\sum_j\sqrt{x_jy_j}\le\sqrt{1-\mathrm{TV}(x,y)^2}`$. This environment ensemble supplies an upper bound on the convex roof. Thus each quantum noise layer contracts concurrence by a factor at most $`\sqrt{1-M_r^{-2}}`$. Apply this on each classical flag, and use local monotonicity for the classical register noise and the gap controls. Iteration from a Bell input gives $`C_{\rm out}\le(1-M_r^{-2})^{D/2}`$.

For a recovered two-qubit state $`F_e\le(1+C_{\rm out})/2`$ by the Schmidt decomposition on pure states and convexity on an optimal ensemble. This proves (PD14). In particular $`F_e\ge1-\epsilon`$ requires $`D(p/(2-p))^{2r}\le -2\ln(1-2\epsilon)`$. The lower and upper logarithmic coefficients afforded by (PD14) and the [fixed-count construction](rail_excitations.md) can differ. Closing that gap requires more than the norm estimate used here.

### Mean total excitation at loss probability one eighth

Let $`p=1/8`$, $`b=7/8`$, and let $`N=\sum_i |1\rangle\langle1|_i`$ count occupied sites across the entire live memory, including records and scratch. In the one-qubit Bell experiment write $`E_j=\operatorname{Tr}(N\rho_j)`$ immediately before wait $`j`$. Allow arbitrary encoders, gap channels and recovery, and coherent superpositions of all occupation numbers. If the final Bell infidelity is at most $`0\lt\epsilon\lt1/2`$, put $`k_0=1-2\epsilon`$. Then

```math
 E_j\ge\frac{[\log_2(1/\epsilon)-2]_+}{112}\quad\text{for every }j.
```

```math
 \frac1D\sum_{j=1}^{D}E_j\ge
 \frac{k_0^2}{224}\left[\log_2\frac{Dk_0^2}{4\epsilon}\right]_+ .
```

For $`0\lt\epsilon\le\epsilon_0\lt1/2`$ and growing $`D/\epsilon`$, the minimum time-averaged mean total occupation therefore has order $`\Theta_{\epsilon_0}(\ln(D/\epsilon))`$. The same order holds for the minimum possible maximum of the $`E_j`$. The upper bound follows from the one-qubit rail construction at total live width $`O(\ln(D/\epsilon))`$, since the number of occupied sites in any state is bounded by its width. Its separate fixed quantum-rail excitation count has a sharper coefficient under that architecture's assumptions. [Linear-width rail construction](linear_rail_processing.md) · [Fixed quantum-rail count](rail_excitations.md)

**Bath distinguishability.** Let $`u,v`$ be orthonormal vectors on the memory and an optional unchanged auxiliary system. Put $`X=|u\rangle\langle u|-|v\rangle\langle v|`$, $`Y=(\mathcal A_p^{\otimes n}\otimes\mathrm{id})(X)`$, and $`E=(\langle N\rangle_u+\langle N\rangle_v)/2`$. We show that $`\|Y\|_1/2\ge2^{-56E}`$.

Set $`g=p/2=1/16`$, $`G=g^{N/2}`$, and $`H=\operatorname{sign}(GXG)`$. For a site subset $`T`$, let $`L_T`$ lower each site in $`T`$ and act identically elsewhere. Define

```math
 \Psi_z(X)=\sum_T z^{|T|}L_TX L_T^\dagger,\qquad
 f(z)=\operatorname{Tr}[H G\Psi_z(X)G] .
```

The positive map obtained by taking coefficient magnitudes has adjoint effect $`(g+|z|)^N`$. Hence $`|f(z)|\le2`$ for $`|z|\le1-g`$. With $`G'=(g/p)^{N/2}`$, the sitewise damping formula gives $`G\Psi_{b+pz}(X)G=G'\Psi_z(Y)G'`$. The same effect bound gives $`|f(z)|\le\|Y\|_1`$ on $`|z-b|\le p-g`$.

At zero, $`f(0)=\|GXG\|_1\ge2g^E`$. Indeed, the difference of the two rank-one positive operators has trace norm at least twice the square root of their vectors' Gram determinant. That determinant equals the determinant of the compression of $`g^N`$ to the span of $`u,v`$. Apply scalar Jensen to each normalized eigenvector of the compression and multiply the bounds. The tangent disks above map under $`w=(1-g+z)/(1-g-z)`$ to half-planes with boundary real parts zero and $`b/(p-g)`$. The origin maps to $`w=1`$. Three-lines interpolation gives $`\|Y\|_1/2\ge g^{bE/(p-g)}=2^{-56E}`$. [Three-lines theorem used in Section 1](#bounding-the-derivative)

**Application at each wait.** Purify the prefix. Its images of the two logical basis vectors provide $`u,v`$, with earlier environments as the unchanged auxiliary system. Their equally weighted occupation is $`E_j`$. After the final decoder the global purification has trace distance at most $`\sqrt\epsilon`$ from a Bell pair tensored with an environment state, by Uhlmann's theorem. Testing the reference $`Z`$ and the sign of $`Y`$ on the earlier and current environments gives $`\|Y\|_1/2\le2\sqrt\epsilon`$. This proves the first inequality.

For the time average, choose a concurrence-minimizing pure ensemble at the entrance of a wait. Write $`w_i,C_i,E_i`$ for its weights, concurrences and occupations. For $`C_i>0`$, the smaller Schmidt probability is at least $`C_i^2/4`$, so the equally weighted occupation of the two receiver Schmidt vectors is at most $`2E_i/C_i^2`$. The bath distinguishes these vectors with trace distance $`d_i\ge2^{-112E_i/C_i^2}`$. The Helstrom-measurement argument for (PD14) bounds their output concurrence by $`C_i\sqrt{1-d_i^2}`$. The drop is at least $`C_i^2 2^{-224E_i/C_i^2}/2`$.

Let $`Q=\sum_i w_i C_i^2\ge k_0^2`$, since the original concurrence at this cut is at least $`k_0`$. Jensen with weights $`w_i C_i^2/Q`$ for $`C_i>0`$ gives a drop of at least $`(Q/2)2^{-224 E_j/Q}\ge(k_0^2/2)2^{-224 E_j/k_0^2}`$. The total drop over the waits is at most $`1-k_0=2\epsilon`$ by receiver-side monotonicity. Jensen over time gives the claimed average.

## 10. Symmetric subchannels at a coherent cutoff

There is a sharper fixed-accuracy converse for the coherent cutoff of Section 9. If $`b>p=1-b>0`$ and the quantum register has support on occupations $`0,\ldots,r`$, let $`\alpha=(p/b)^r`$. The native channel has a subchannel with two identical receiver marginals and success probability at least $`\alpha`$ on every input. This is the largest possible worst-case success probability for any such subchannel on the full cutoff space, assuming the register contains at least $`r`$ sites.

**Construction.** Put $`F=\sqrt{\alpha}(2b)^{\hat N/2}`$ on the cutoff, where $`\hat N`$ counts excitations. A loss Kraus operator for a set of $`\ell`$ lost sites can be assigned a success weight $`(p/b)^{r-\ell}\le1`$. The sum of those weighted Kraus terms is $`\mathcal A_{1/2}(F\rho F)`$. To verify the identity, on a weight-$`w`$ input the original Kraus amplitude is $`p^{\ell/2}b^{(w-\ell)/2}`$. Multiplying by the square root of the success weight gives $`\sqrt\alpha\,b^{w/2}`$, exactly the balanced splitter amplitude after $`F`$. Equality of amplitudes also verifies off-diagonal terms between different weights. The balanced splitter has identical receiver and environment marginals. Its success effect satisfies $`\alpha I\le F^2\le(2p)^r I`$. The complementary Kraus weights define the failure subchannel. The proof averages both branches for a receiver with no success flag.

**Optimality.** Let $`J`$ be any completely positive subchannel dominated by $`\mathcal A_b`$ on the cutoff, with a two-output extension whose two marginals equal $`J`$. Write $`|v\rangle`$ for vacuum and $`a_0`$ for the vacuum success probability. Domination forces $`J(|v\rangle\langle v|)=a_0|v\rangle\langle v|`$. For any fully occupied $`r`$-site word $`X`$,

```math
 \langle X|J(|X\rangle\langle v|)|v\rangle=a_0 b^{r/2}.
```

Indeed the Choi matrix of $`J`$ is bounded by the Choi matrix of $`\mathcal A_b`$, so $`J`$ is a Kraus sum in the original loss operators with a positive contraction as its coefficient matrix. Only the no-loss operator contributes to the displayed matrix element, with coefficient $`a_0`$. In a Stinespring representation $`V`$ of the extension, $`V|v\rangle=\sqrt{a_0}|v,v\rangle|z\rangle`$ for a unit environment vector if $`a_0>0`$. Equality of the two marginals then gives $`|\langle v,X,z|V|X\rangle|=\sqrt{a_0}b^{r/2}`$. The first output's vacuum probability on $`X`$ is consequently at least $`a_0 b^r`$. Its native vacuum probability is $`p^r`$, an upper bound by domination. Hence $`a_0\le(p/b)^r`$. This also bounds the worst-case success of $`J`$, proving the claim.

**Repeated damping.** Use squashed entanglement $`E_{\rm sq}`$ between the reference and everything accessible to the memory, in bits. It is convex, nonincreasing on average under local instruments, and monogamous. Monogamy bounds the sum of the entanglements with two recipients by the entanglement with both together. These properties follow from the conditional-mutual-information definition. [Christandl and Winter](https://arxiv.org/abs/quant-ph/0308088) On the successful branch the balanced isometry thus leaves the receiver at most half the entanglement of the filtered state. If the success probability is $`s`$ and the filtered state is $`\rho_s`$, the valid reversal filter $`\sqrt{\alpha} F^{-1}`$ restores the input with conditional probability $`\alpha/s`$. Thus $`s E_{\rm sq}(\rho_s)\ge\alpha E_{\rm sq}(\rho)`$. Apply average monotonicity to the input filters $`F,\sqrt{I-F^2}`$. The remaining failure map after its filter is trace-preserving on its support. Convexity on discarding the outcome gives a contraction factor $`1-\alpha/2`$ per round. Conditioning on jointly classical records preserves their average entanglement, and their basis labels can be copied to both recipients. Therefore even with such records and arbitrary ideal controls,

```math
 E_{\rm sq}({\rm recovered})\le
 \bigl(1-\tfrac12(p/b)^r\bigr)^D\log_2 K .
 \qquad\text{(PD15)}
```

For one logical qubit the same argument can use the concurrence of Section 9 and retain a linear dependence on the target error. To see this, first send half of a Bell pair, encoded in any two-dimensional input subspace, through the balanced splitter. Let $`t_0`$ be the trace distance of its reference–environment marginal from $`I_2/2\otimes\rho_E`$. By purification and Uhlmann's theorem a recovery on the receiver can achieve Bell fidelity at least $`(1-t_0)^2`$ by purifying the product state with a Bell pair on the reference and a fresh output and using the receiver's purifying isometry. But the two marginals of the splitter coincide, so (PD8) bounds every such Bell fidelity by $`3/4`$. Hence $`t_0\ge1-\sqrt3/2`$. In the Pauli expansion of the reference–environment state, the triangle inequality gives $`t_0\le(d_X+d_Y+d_Z)/2`$, where $`d_i`$ is the trace distance of the two environment outputs from orthogonal logical Pauli-$`i`$ eigenstates. Thus some $`d_i\ge d_*=(2-\sqrt3)/3`$. Applying the Helstrom measurement and concurrence argument of Section 9 in that Bell basis bounds the output concurrence by $`c_*=\sqrt{1-d_*^2}\lt 1`$.

Every pure state of the qubit reference and that two-dimensional subspace is a reference-side filter of its Bell state. The homogeneous concurrence transforms by $`|\det H|`$ under a reference filter $`H`$. The pure-state identity follows from the reference determinant. Invertible filters put the ensembles in the mixed-state convex roof in bijection. Rank-one filters give zero concurrence. Thus the balanced splitter contracts concurrence by $`c_*`$ on every pure or mixed input. Using this constant in the filter-reversal argument above gives

```math
 F_e\le\frac{1+[1-(1-c_*)(p/b)^r]^D}{2},\qquad
 r\ge\frac{\ln(D/\epsilon)-O_{\epsilon_0}(1)}{\ln(b/p)}
 \quad(0\lt \epsilon\le\epsilon_0\lt 1/2).
 \qquad\text{(PD16)}
```

The second inequality follows from $`F_e\ge1-\epsilon`$. The symmetric subchannel is optimal for an *exactly* equal pair of marginals. An approximate split yields a stronger cutoff converse.

**Clipping the filter.** Put $`j=\min\{r,\lceil r/2+3\sqrt r\rceil\}`$, $`z=p/b`$, and apply the environmental filter with amplitude $`\min(1,z^{(j-\ell)/2})`$ on an observed occupation subspace of weight $`\ell`$. This is a linear, coherent filter across the subspaces. If $`V_b`$ is the native loss isometry and $`W=V_{1/2}`$ is the symmetric splitter, its success operator is exactly

```math
 (I\otimes H) W J,\qquad H_\ell=z^{(\ell-j)_+/2},\qquad
 J=z^{j/2}(2b)^{\hat N/2}.
```

The identity follows by multiplying the loss amplitudes on each basis word and lost subset. Let $`U^2=W^\dagger(I\otimes H^2)W`$. This is a positive function of total input occupation. Conditional on weight $`w\le r`$, the balanced environment occupancy is binomial with parameters $`w,1/2`$. Therefore $`U^2\ge(1-\gamma)I`$ with $`\gamma=e^{-18}`$, by the upper-tail Hoeffding bound. If $`j=r`$ there is no tail. The success subchannel consists of the input filter $`UJ`$ followed by the isometry $`T=(I\otimes H)W U^{-1}`$, traced over its environment. Uniformly on the cutoff,

```math
 \|T-W\|_\infty\le\sqrt{\gamma}+(1-\gamma)^{-1/2}-1=:a .
```

Indeed $`\|(I\otimes(H-I))W\|_\infty\le\sqrt\gamma`$, and $`\|(I\otimes H)W\|_\infty\le1`$. On the orthogonal pair identified for $`W`$ above, the two environment outputs of $`T`$ still have trace distance at least $`d_*-2a>0`$. Hence $`T`$ contracts concurrence uniformly by $`c'=\sqrt{1-(d_*-2a)^2}\lt 1`$. The success effect is $`(UJ)^2\ge(1-\gamma)z^j I`$, so the same input-filter reversal and iteration now give

```math
 D z^j=O_{\epsilon_0}(\epsilon),\qquad
 \boxed{\displaystyle r\ge
 \frac{2\ln(D/\epsilon)}{\ln(b/p)}
 -O_{p,\epsilon_0}\!\left(\sqrt{\ln(D/\epsilon)}+1\right).}
 \qquad\text{(PD17)}
```

The coefficient in (PD17) is twice that in (PD16). Writing $`A_p=-\ln(2\sqrt{p(1-p)})`$, its leading coefficient divided by the achievable fixed-count coefficient is $`2A_p/\ln(b/p)`$, tending to one as $`p\downarrow0`$. Their equality at fixed $`0\lt p\lt 1/2`$ remains open.

## Finite examples

For one qubit, use three damping layers with a Hadamard in each gap and identity endpoints. Setting $`a=7/8`$ and $`b=a^2`$ gives

```math
F(z)=\tfrac14(1+ab^2z+a^2bz^2+a^3z^3).
```

The Bell overlap at $`z=1`$ is $`90735/131072`$. The individual dephasing-cut fidelities are $`49575/131072,6497/16384,49575/131072`$, and the sum of their deficits from $`F(1)`$ equals $`F'(1)=121079/131072`$, as required by (PD2).

For the four-site code in (PD10), the Pauli transfer matrices on zero, one and two losses are diagonal with entries $`(1,1,1,1)`$, $`(1,2/3,2/3,2/3)`$, and $`(1,0,0,0)`$. At $`b=49/64`$, the resulting all-trial Bell fidelity is $`0.86907958984375`$. The symmetric marginals use the universal qubit cloning channel. [Bužek and Hillery](https://arxiv.org/abs/quant-ph/9607018) · [Bruss et al.](https://arxiv.org/abs/quant-ph/9705038)
