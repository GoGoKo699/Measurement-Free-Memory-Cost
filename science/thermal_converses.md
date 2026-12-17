# Processing converses under relaxation and dephasing

How long can a memory preserve an unknown quantum state using only Cliffords and fixed preparations between waits? In the [thermal memory model](thermal_model.md), any fixed transverse decay limits this lifetime to $`O(n^2)`$ at a fixed Bell-fidelity advantage over $`1/K`$. The [quadratic interval bound](#24-quadratic-interval-bound) also limits intervals containing charged gates. It covers pure damping and cold damping with extra dephasing, even when the reset argument in Section 5 is unavailable. The [cold archive](cold_archive.md) supplies a constructive comparison.

All persistent data, records, resource states, and workspace occupy at most $`n`$ noisy physical qubits. Controls in the ideal gaps are fixed Cliffords, input-independent fixed-state preparations and replacements, and counted single-qubit $`T/T^\dagger`$ slots. Prepared states may be entangled or nonstabilizer. An arbitrary encoder and final decoder are free endpoints. The same conventions apply when a contiguous subinterval is analyzed: the preceding and following circuit become its arbitrary CPTP prefix and suffix.

The physical channel has Bloch action

```math
\mathcal E:(x,y,z)\longmapsto(ax,ay,bz+c),
\qquad 0\le a\lt 1,\quad 0\le b\le1,\quad b+|c|\le1.
```

Each complete layer applies this channel independently at every allocated site, with independent environments at different layers. The channel is understood to be CPTP. For the thermal family, $`a^2\le b`$ and $`c=(1-b)(1-2\tau)`$, which ensure these conditions. Write $`K=2^k`$, with $`k\ge1`$, and let $`\Omega_K`$ be the normalized maximally entangled projector. For the recovered logical channel $`\Lambda`$,

```math
e_\diamond=\tfrac12\|\Lambda-\mathrm{id}_K\|_\diamond,
\qquad
F_e=\mathrm{Tr}[\Omega_K(\mathrm{id}\otimes\Lambda)(\Omega_K)].
```

A half-diamond guarantee $`e_\diamond\le\epsilon`$ implies $`F_e\ge1-\epsilon`$. All logarithms are natural unless a base is displayed.

## 1. Results and parameter regimes

The asymptotic comparisons use fixed channel parameters. In rows involving $`\epsilon`$ take $`F_e\ge1-\epsilon`$ with $`0\lt\epsilon\le\epsilon_0\lt1/2`$. The nonpure-equilibrium bound and the depolarizing lifetime upper bound require a fixed positive gap above $`K^{-2}`$. The quadratic bound requires a gap above $`1/K`$.

| Channel regime | Necessary resource bound | Constructive comparison and remaining gap |
|---|---|---|
| Any channel above with $`0\lt a\lt1`$ | At fixed $`a`$ and fixed $`F_e-1/K\gt0`$, zero-T lifetime is $`O(n^2)`$ and $`m_T\ge\Omega(D/n)-O(n)`$ | [Section 2.4](#24-quadratic-interval-bound) and [interval packing](#integer-interval-packing) apply throughout. At $`a=0`$ one wait breaks entanglement. |
| Nonpure equilibrium, finite relaxation | $`m_T=\Omega(D)-O(n)`$ at fixed rates and fidelity, by Section 4 | This holds for every $`0\lt \tau\lt 1`$; it alone gives a linear, rather than logarithmic, zero-$`T`$ lifetime upper bound. |
| $`0\lt a\le b\lt 1`$, at any equilibrium | The finite-interval bound in Section 5; at fixed rates, zero-$`T`$ width is $`\Omega(D[k+\ln(D/\epsilon)])`$ | At weak cold noise, the archive upper bound has one additional logarithm for fixed payload and accuracy. |
| Pure dephasing, $`b=1`$, $`0\lt a\lt 1`$ | $`n_0=\Theta_{a,\epsilon_0}(D[k+\ln(D/\epsilon)])`$ | Section 6 gives both directions for $`0\lt \epsilon\le\epsilon_0\lt 1/2`$. |
| A positive free-residual depolarizing rate, as specified in Section 7 | Depolarizing gate converses transfer, and zero-$`T`$ lifetime is at most logarithmic in width | At fixed sufficiently weak noise the corresponding gate and lifetime orders match constructive upper bounds. |

Feasibility and processing cost are separate questions. The [cold feasibility boundary](thermal_model.md) determines when arbitrarily accurate storage is possible with unrestricted processing. The bounds here condition on a protocol meeting its stated fidelity target.

## 2. A universal coherence-budget inequality

### Theorem T1 — Finite-interval coherence budget

Assume $`F_e>1/K`$, and define

```math
G=K^2(F_e-1/K),\qquad
\gamma=(1-a)G,\qquad
H=(K^2-1)2^n,
```

```math
B_{\min}=K^2F_e-1,\qquad
c_T=1-\frac1{\sqrt2}.
```

Consider an interval containing $`L`$ complete noise layers and $`m_I`$ internal $`T/T^\dagger`$ slots. Let $`\mathcal D_{\rm tail}`$ be the whole CPTP suffix after its right endpoint, including final recovery. For the ordinary Hermitian Pauli basis, write

```math
O=\sum_Qx_QQ,\qquad
\|O\|_{\mathcal P,1}=\sum_Q|x_Q|,
```

including the identity coefficient. Put

```math
B_{\rm tail}
=\sum_{P\ne I}\|\mathcal D_{\rm tail}^{\dagger}(P)\|_{\mathcal P,1},
```

where $`P`$ ranges over the $`K^2-1`$ logical nonidentity Paulis. Then

```math
\boxed{
\gamma L\le B_{\rm tail}-B_{\min}+c_THm_I.
}
\qquad\text{(T1)}
```

In particular,

```math
\boxed{
m_I\ge\frac{[\gamma L-H+B_{\min}]_+}{c_TH}.
}
\qquad\text{(T2)}
```

The actual fidelity may be replaced by a guaranteed lower value greater than $`1/K`$, giving a weaker necessary bound. The counted slots may be ineffective on some inputs; the inequality still counts them as prescribed by the model.

### 2.1 Quantum transmission forces transverse Pauli mass

At any circuit cut factor the recovered channel as

```math
\Lambda=\mathcal D_{\rm tail}\circ\mathcal C_{\rm prefix},
\qquad O_P=\mathcal D_{\rm tail}^{\dagger}(P).
```

Let $`\Delta`$ completely dephase every live physical qubit in the computational basis. The channel $`\mathcal D_{\rm tail}\Delta\mathcal C_{\rm prefix}`$ is entanglement-breaking, so its Bell fidelity is at most $`1/K`$. This remains true with an arbitrary logical encoder and reference: complete dephasing passes only a classical register across the cut.

The normalized Pauli formula for entanglement fidelity is

```math
F_e(\Lambda)=\frac1{K^3}\sum_P\mathrm{Tr}[P\Lambda(P)].
\qquad\text{(T3)}
```

For example, it follows by using the Hilbert–Schmidt orthonormal basis $`P/\sqrt K`$ in $`F_e=K^{-2}\mathrm{Tr}_{\rm sup}\Lambda`$; the superoperator identity is proved in [Lemma C2a](control_cost.md#lemma-c2a--superoperator-rank-and-bell-entanglement-fidelity).

Every prefix is CPTP, so $`\|\mathcal C_{\rm prefix}(P)\|_1\le K`$. The identity terms cancel in the comparison with the dephased-cut channel. Hence

```math
G\le\sum_{P\ne I}\|O_P-\Delta(O_P)\|_\infty
\le\sum_{P\ne I}X(O_P),
\qquad\text{(T4)}
```

where $`X(O)`$ is the absolute Pauli coefficient mass on strings containing at least one $`X`$ or $`Y`$. The last inequality uses the operator norm one of each Pauli. Thus at least $`G`$ transverse mass is necessary at every cut. Classical information alone does not impose this condition.

### 2.2 A noisy layer consumes the potential

The one-site adjoint sends

```math
I\mapsto I,\qquad X\mapsto aX,\qquad
Y\mapsto aY,\qquad Z\mapsto bZ+cI.
```

A Pauli string with a transverse factor has image coefficient norm at most $`a`$: that factor contributes $`a`$, and every other factor contributes at most one because $`b+|c|\le1`$. A nontransverse string has image norm at most one. The triangle inequality therefore gives

```math
\|\mathcal E^{\dagger\otimes n}(O)\|_{\mathcal P,1}
\le\|O\|_{\mathcal P,1}-(1-a)X(O).
\qquad\text{(T5)}
```

Coefficient cancellations only decrease the left side. For

```math
B=\sum_{P\ne I}\|O_P\|_{\mathcal P,1},
```

equation (T4) shows that each backward noise step decreases $`B`$ by at least $`\gamma`$.

Clifford conjugation permutes Pauli labels up to sign and preserves their coefficient norm. A fixed-state replacement on a subsystem $`A`$ has adjoint

```math
\mathcal R_{\sigma,A}^{\dagger}(P_A\otimes P_B)
=\mathrm{Tr}(\sigma P_A)I_A\otimes P_B.
```

Since $`|\mathrm{Tr}(\sigma P_A)|\le1`$, replacements are nonexpansive. This argument includes joint preparation of an entangled or nonstabilizer state on $`A`$. Preparations, discards, and variable width can be handled by padding with counted unused slots. A $`T/T^\dagger`$ conjugates a Pauli to at most two Paulis with total absolute coefficient at most $`\sqrt2`$, so it multiplies $`B`$ by at most that factor.

### 2.3 The potential has a floor and a cap

Each $`O_P`$ is the adjoint image of a norm-one Hermitian operator under a CPTP suffix. Its operator norm is therefore at most one. Pauli orthogonality gives

```math
\sum_Q|x_Q|^2=2^{-n}\mathrm{Tr}(O_P^2)\le1.
```

There are $`4^n`$ Pauli labels. Cauchy–Schwarz yields $`\|O_P\|_{\mathcal P,1}\le2^n`$, and consequently $`B\le H`$ at every cut.

The identity contribution to (T3) is exactly $`K`$. Thus

```math
K^3F_e-K
=\sum_{P\ne I}\mathrm{Tr}[O_P\mathcal C_{\rm prefix}(P)]
\le KB,
```

which proves $`B\ge B_{\min}`$ at every cut.

A counted gate can increase the potential by at most both $`(\sqrt2-1)B`$ and $`H-B`$. Therefore its gain is at most

```math
\max_{0\le B\le H}\min\{(\sqrt2-1)B,H-B\}
=\left(1-\frac1{\sqrt2}\right)H=c_TH.
```

Telescoping backward through the interval gives
$`B_{\min}\le B_{\rm tail}-\gamma L+c_THm_I`$, proving (T1). Using $`B_{\rm tail}\le H`$ proves (T2). $`\square`$

The full coefficient norm, including identity, is essential in this additive argument. Relaxation can move a $`Z`$ coefficient into the identity rather than destroy its total coefficient mass.

For an interval with no counted gates, (T1) bounds the duration in terms of its actual suffix.

```math
L\le\frac{B_{\rm tail}-B_{\min}}{\gamma}
\le\frac{H-B_{\min}}{\gamma}.
\qquad\text{(T6)}
```

### 2.4 Quadratic interval bound

Suppose $`0\lt a\lt1`$. Write $`\delta=F_e-1/K\gt0`$ and $`s_0=\mathrm{arcosh}(2/a-1)`$. Every interval of $`L\ge1`$ complete waits with $`m_I`$ prescribed T or T-dagger gates strictly inside it satisfies

```math
\boxed{
 L\delta\le\frac{4\mathrm e}{s_0^2}
 \left[1+(n+m_I/2)\ln2\right]^2 .
}
\qquad\text{(T7)}
```

At $`a=0`$ each local output is diagonal in the computational basis, so a single wait forces $`F_e\le1/K`$. The argument below concerns the unreported product channel. A receiver given [loss reports](flagged_loss.md) can have different capabilities.

**Dephasing at one cut.** Immediately after each selected wait insert the linear map $`G_z=\Delta+z(\mathrm{id}-\Delta)`$, where $`\Delta`$ dephases the entire memory. Let $`F(z)`$ be the resulting Bell overlap. It is a polynomial of degree at most $`L`$, with $`F(1)=F_e`$. On $`0\le z\le1`$ the modified circuit is physical, so $`0\le F(z)\le1`$. Let $`F_j`$ be the score with complete dephasing only at cut $`j`$. As in Section 2.1, $`F_j\le1/K`$. The product rule gives

```math
F'(1)=\sum_{j=1}^L(F_e-F_j)\ge L\delta .
```

**A disk bound.** For complex $`z`$, use the trace dual extended linearly in $`z`$. In backward propagation $`G_z`$ fixes diagonal Pauli strings and multiplies each string containing an $`X`$ or $`Y`$ by $`z`$. The noise adjoint multiplies each transverse factor by $`a`$, and each $`Z`$ contributes at most $`b+|c|\le1`$ to the coefficient norm. The combined image has norm at most $`a|z|`$ for a transverse string and at most one for a diagonal string. By the triangle inequality a wait together with its probe cannot increase the coefficient norm on $`|z|\le1/a`$.

By Sections 2.2–2.3 each logical Pauli pulled back through the suffix has coefficient norm at most $`2^n`$. Across the modified interval only charged gates can increase it, each by a factor at most $`\sqrt2`$. The resulting observable $`O_P(z)`$ at the interval entrance has operator norm at most $`M=2^{n+m_I/2}`$. In (T3) each prefix image of a logical Pauli has trace norm at most $`K`$. Summing over the $`K^2`$ labels gives

```math
|F(z)|\le\frac{1}{K^3}\sum_P\|\mathcal C_{\rm prefix}(P)\|_1\|O_P(z)\|_\infty\le M\qquad (|z|\le1/a).
```

**Interpolation.** Put $`h(w)=F((1+\cos w)/2)`$. Its modulus is at most one on the real axis and at most $`M`$ on the strip $`|\mathrm{Im}\,w|\le s_0`$, since

```math
\left|\frac{1+\cos(x+iy)}{2}\right|
=\left|\cos\!\left(\frac{x+iy}{2}\right)\right|^2
\le\frac{1+\cosh y}{2}.
```

Apply the [three-lines theorem](https://www.ms.uky.edu/~rbrown/courses/ma773.s.08/notes.pdf) to the two halves of this strip. The entire function $`h`$ is bounded there and satisfies $`|h(x+iy)|\le M^{|y|/s_0}`$. On the circle about zero of radius $`R=s_0/(1+\ln M)`$ its modulus is at most $`\mathrm e`$. Cauchy's estimate gives $`|h''(0)|\le2\mathrm e/R^2`$. Since $`h''(0)=-F'(1)/2`$, the derivative lower bound proves (T7). The [finite check](../verification/thermal/thermal_envelopes.py) tests the disk estimate on three-site Pauli strings, including cold channels with extra dephasing.

## 3. Pure damping, zero-T intervals, and the remaining gate gap

For fixed $`a`$ and a fixed positive lower bound on $`\delta`$, taking $`m_I=0`$ in (T7) limits zero-T lifetime to $`O(n^2)`$. This applies throughout the cold region $`b\lt a\lt\sqrt b`$, where Section 5's mixture of resets and dephasing would require a coherence multiplier $`a/b\gt1`$. It also covers [pure damping](pure_damping_converses.md#1-finite-interval-bound) at $`a=\sqrt b`$. For pure damping with $`1/2\lt b\lt1`$, the [dual-rail archive](thermal_inner_codes.md#36-protecting-each-history-word-with-a-binary-code) achieves lifetime $`\Omega(n/\ln^2 n)`$ at fixed payload and accuracy.

### Integer interval packing

Let $`C=4\mathrm e/(\delta s_0^2)`$. For $`n\ge1`$, an interval with fewer than $`n`$ charged gates lasts at most $`C(1+\tfrac32 n\ln2)^2`$ waits by (T7). Take disjoint blocks of the next integer length $`L_n`$. Each full block requires at least $`n`$ gates strictly inside it, so

```math
\begin{aligned}
L_n&=1+\left\lfloor C(1+\tfrac32 n\ln2)^2\right\rfloor,\\
m_T&\ge n\left\lfloor\frac{D}{L_n}\right\rfloor
\ge\frac{nD}{L_n}-n.
\end{aligned}
\qquad\text{(T8)}
```

Since $`L_n=O_{a,\delta}(n^2)`$, this gives $`m_T\ge\Omega_{a,\delta}(D/n)-O(n)`$. In particular $`n=O(\log D)`$ forces $`m_T=\Omega(D/\log D)`$. Under pure damping the [rail converse](pure_damping_converses.md#5-optimal-gate-order-at-logarithmic-rail-width) strengthens this to $`\Omega(D\log D)`$ when each quantum group carries one excitation. The [unrestricted gate order](interpretation.md#the-unrestricted-pure-damping-comparison) remains open.

For small widths one can also cut at every counted gate. The resulting at most $`m_T+1`$ zero-T intervals cover all waits, so (T6) gives $`D\le(m_T+1)\lfloor(H-B_{\min})/\gamma\rfloor`$.

### A suffix-sensitive multiplicative bound

Divide the backward potential by $`2^{t/2}`$ after crossing $`t`$ counted gates. This normalized potential never increases across an ideal operation, and each noise layer reduces it by at least $`\gamma2^{-m_I/2}`$. Thus

```math
\gamma L\le B_{\rm tail}2^{m_I/2},\qquad
m_I+2n\ge2\log_2\frac{\gamma L}{K^2-1}.
\qquad\text{(T9)}
```

Equations (T6) and (T9) can exploit a decoder whose Pauli coefficient norm is small compared with the width cap. Equation (T8) gives a gate bound using width alone.

## 4. Every nonpure thermal equilibrium: a multiplicative bound

### Theorem T2 — Warm-channel interval budget

Assume $`0\lt \tau\lt 1`$, finite relaxation with $`b\lt 1`$, and $`a\lt 1`$. Put

```math
q_* = \max\{a,b+|c|\}\lt 1.
```

For any recovered Bell fidelity $`F_e>K^{-2}`$, every interval of $`L`$ complete noise layers and $`m_I`$ counted gates obeys

```math
\boxed{
m_I\ge\frac2{\ln2}
\left[
L(-\ln q_*)-n\ln2+
\ln\frac{F_e-K^{-2}}{1-K^{-2}}
\right]_+.
}
\qquad\text{(T10)}
```

**Proof.** Use the same sum over pulled-back logical Pauli observables, but now omit their physical identity coefficients. Call this potential $`R`$. Its lower bound remains $`R\ge B_{\min}=K^2F_e-1`$: each $`\mathcal C_{\rm prefix}(P)`$ is traceless for $`P\ne I`$, so physical identity terms do not contribute to (T3).

A weight-$`w\ge1`$ Pauli has total image coefficient norm at most $`q_*^w\le q_*`$ under one product layer. Identity maps to identity. Thus the nonidentity coefficient norm contracts by at most $`q_*`$. Fixed-state resets and Cliffords are nonexpansive, and each counted gate multiplies the potential by at most $`\sqrt2`$. Its right-end value is at most $`H`$, giving

```math
K^2F_e-1\le (K^2-1)2^nq_*^L2^{m_I/2}.
```

Taking logarithms proves (T10). $`\square`$

At fixed rates and fidelity separated from $`K^{-2}`$, logarithmic physical width therefore forces $`\Omega(D)`$ internal gates. Zero counted gates imply

```math
D\le\frac{n\ln2-\ln[(F_e-K^{-2})/(1-K^{-2})]}{-\ln q_*}.
```

This theorem covers every nonpure equilibrium in the finite-relaxation family. It gives $`D_0(n)=O(n)`$ at fixed parameters. A logarithmic zero-$`T`$ lifetime requires additional structure, supplied in Section 7 for specified regimes.

## 5. Dephasing or sufficiently strong transverse decay

A different argument gives a stronger reliability-sensitive bound when
$`0\lt a\le b\lt 1`$ at any equilibrium, and for pure dephasing $`b=1`$, $`0\lt a\lt 1`$. At fixed physical round duration, $`a\le b`$ means $`T_2\le T_1`$. Pure damping with $`a=\sqrt b>b`$ is outside the first case.

### Theorem T3 — Entanglement-breaking interval bound

Suppose $`F_e\ge1-\epsilon`$ with $`0\lt \epsilon\lt 1-2^{-k}`$. Set

```math
\delta=\frac{\epsilon}{1-2^{-k}},\qquad
\theta=
\begin{cases}
1-b,&0\lt a\le b\lt 1,\\
1-a,&b=1,\ 0\lt a\lt 1.
\end{cases}
```

For any interval of $`L\ge1`$ complete noise layers and $`m_I`$ counted gates,

```math
\boxed{
2n+m_I\ge\theta L(1-\delta)
\max\left\{k,
\frac{[\ln(L(1-\delta)/\delta)]_+}{\ln(1/\theta)}
\right\}.
}
\qquad\text{(T11)}
```

**Proof.** If $`a\le b`$, define $`\sigma_\tau=\mathrm{diag}(1-\tau,\tau)`$ and

```math
\mathcal D_u=\frac{1+u}{2}\mathrm{id}
+\frac{1-u}{2}\mathrm{Ad}_Z.
```

The local thermal channel is exactly

```math
\mathcal E=b\mathcal D_{a/b}+(1-b)\mathcal R_{\sigma_\tau}.
```

Expose independent reset flags of probability $`\theta`$, and sample a Pauli on the remaining branch. For pure dephasing use $`\mathcal E=a\mathrm{id}+(1-a)\Delta_Z`$, exposing complete-dephasing flags instead. These are input-independent mixtures of trace-preserving channels. The flags are proof variables, not records accessible to the device.

Propagate an enclosing binary Pauli subspace $`V\le\mathbb F_2^{2n}`$ backward from the full physical output. Its dimension $`r`$ starts at $`2n`$. Cliffords preserve it, fixed-state replacements project labels and cannot increase it, and a $`T/T^\dagger`$ adds at most one generator. These updates, including arbitrary prepared states, are established in [Pauli envelopes](pauli_envelopes.md) and [the charged-gate lemma](control_cost.md#lemma-c4--t-gates-and-arbitrary-local-gates).

At a backward noise layer let $`h=\dim\pi_X(V)`$, where $`\pi_X(x,z)=x`$. Choose an information set $`P`$ of $`h`$ site coordinates for this projection. If $`S`$ is the flagged set, a diagonal reset or complete dephasing kills terms with an $`X/Y`$ factor on $`S`$. Surviving labels therefore come from $`V\cap\{x|_S=0\}`$. At least $`|P\cap S|`$ independent constraints are imposed; subsequent reset projections cannot increase rank. The conditional mean rank loss is at least $`\theta h`$.

With probability $`\theta^h`$, all of $`P`$ is flagged. Then every surviving label has $`x=0`$ everywhere. The tail's adjoint range lies in the computational diagonal algebra, so precomposing that tail with complete basis dephasing changes nothing. The tail is entanglement-breaking. Once this occurs, earlier channels cannot restore quantum transmission across the cut.

Stop at the first such event and assign bookkeeping rank zero thereafter. Let $`P_{\rm kill}`$ be the stopped probability. Stopped branches have Bell fidelity at most $`2^{-k}`$, so $`P_{\rm kill}\le\delta`$. With $`h_j`$ the entry value at layer $`j`$, put

```math
A=\sum_{j=1}^L\Pr(\mathrm{live}_j),\qquad
H_X=\sum_{j=1}^L\mathbb E[\mathbf1_{\mathrm{live}_j}h_j].
```

Then $`A\ge L(1-\delta)`$, and rank telescoping gives $`\theta H_X\le2n+m_I`$. The first-stop events are disjoint. Jensen's inequality yields

```math
\delta\ge P_{\rm kill}
=\sum_j\mathbb E[\mathbf1_{\mathrm{live}_j}\theta^{h_j}]
\ge A\theta^{H_X/A}.
```

For $`A>\delta`$ this gives $`H_X\ge A\ln(A/\delta)/\ln(1/\theta)`$; otherwise use $`H_X\ge0`$. The positive-part expression is increasing in $`A`$.

For the payload term, let $`2s`$ be the symplectic rank of $`V`$. The kernel of $`\pi_X|_V`$ is isotropic of dimension $`r-h`$, whereas a maximal isotropic subspace of $`V`$ has dimension $`r-s`$. Thus $`s\le h`$. The [canonical Pauli algebra and conditional expectation](control_cost.md#1-from-a-binary-subspace-to-a-quantum-bottleneck) show that a tail supported in this algebra passes at most $`s`$ coherent qubits alongside a classical register. Its Bell fidelity is at most $`\min(1,2^{s-k})`$, and hence at most

```math
2^{-k}+(1-2^{-k})h/k.
```

This is the secant bound on $`0\le h\le k`$ and is trivial for $`h\ge k`$. Stopped branches satisfy the same bound with bookkeeping $`h=0`$. Averaging at every cut gives
$`\mathbb E[\mathbf1_{\mathrm{live}_j}h_j]\ge k(1-\delta)`$. Combining the payload and hazard estimates with rank telescoping proves (T11). $`\square`$

At fixed $`\theta>0`$, $`0\lt \epsilon\le\epsilon_0\lt 1/2`$, and $`n\le C[k+\ln(D/\epsilon)]`$, equation (T11) implies

```math
m_T=\Omega\!\left(D[k+\ln(D/\epsilon)]\right)
```

for sufficiently large $`D`$, with constants depending on the displayed fixed parameters. For sufficiently weak thermal noise, the [constructive upper transfer](thermal_model.md#3-fixed-schedule-transfer-of-constructive-upper-bounds) matches this order at a sufficiently large fixed width factor. With zero counted gates, (T11) requires $`n=\Omega(D[k+\ln(D/\epsilon)])`$.

In particular, at fixed weak cold rates with $`a\le b`$, the [cold archive](cold_archive.md) and (T11) give, for fixed payload and accuracy,

```math
\Omega\!\left(\frac{n}{\ln^2 n}\right)
\le D_0(n)\le
O\!\left(\frac{n}{\ln n}\right).
```

The one-logarithm gap is an open archive-efficiency problem.

## 6. Pure dephasing has a sharp zero-T law

Fix $`0\lt a\lt 1`$, $`b=1`$, and $`0\lt \epsilon\le\epsilon_0\lt 1/2`$. Let $`n_0(k,D,\epsilon)`$ be the least width with zero counted gates. Then

```math
\boxed{
n_0(k,D,\epsilon)
=\Theta_{a,\epsilon_0}\!\left(D[k+\ln(D/\epsilon)]\right).
}
\qquad\text{(T12)}
```

The lower bound follows from Theorem T3. Indeed, $`\delta\le2\epsilon`$ and $`1-\delta\ge1-2\epsilon_0>0`$. The reliability logarithm in (T11) differs from $`\ln(D/\epsilon)`$ by a bounded additive term, which the payload term $`k\ge1`$ absorbs.

For achievability, one physical round is independent $`Z`$ noise with probability $`p_Z=(1-a)/2\lt 1/2`$. Choose $`p_Z\lt q\lt 1/2`$. Take a uniformly random binary $`k`$-dimensional subspace $`C\le\mathbb F_2^r`$ with parity-check matrix $`H_C`$. Its $`r-k`$ independent rows define $`X`$-type stabilizers and an $`[[r,k]]`$ quantum code. A $`Z`$ error $`e`$ has syndrome $`H_Ce`$.

There are at most $`2^{rh_2(q)}`$ error strings of weight at most $`qr`$. For two distinct strings, their difference belongs to $`C`$ with probability

```math
\frac{2^k-1}{2^r-1}\le2^{k-r}.
```

Decode to the unique low-weight candidate when it exists. The code-averaged failure probability in one round is at most

```math
e^{-rD_{\rm bin}(q\|p_Z)}
+2^{k-r[1-h_2(q)]}.
```

Choose $`r=O_a(k+\ln(D/\epsilon))`$ so this is at most $`\epsilon/D`$, and fix a code attaining the bound. A finite enumeration can select such a code if an explicit synthesis procedure is required.

At each intermediate round, use the Clifford decoder and its inverse to copy the cumulative syndrome into fresh computational-basis records. Pure dephasing leaves these classical records exact. The data is not corrected internally. At the endpoint, difference consecutive syndromes, decode each incremental phase error, and remove their cumulative product. On every successfully decoded Pauli trajectory this is the identity even with a reference; failed trajectories contribute at most their total probability to half-diamond error. The width is

```math
r+(D-1)(r-k)\le Dr,
```

and all internal operations are Clifford/reset operations. This proves (T12). At fixed payload and accuracy, $`D_0(n)=\Theta_{a,\epsilon}(n/\ln n)`$. The endpoints $`a=1`$ and $`a=0`$ are respectively noiseless storage and a completely dephasing, entanglement-breaking physical layer; they are excluded from the theorem.

## 7. Thermal regimes that inherit depolarizing converses

This section gives explicit sufficient regimes for transferring the stronger [depolarizing gate bounds](weak_noise_tradeoff.md). A positive replacement component alone is insufficient for this transfer: the residual channel must have an implementation using free controls. The following decompositions provide that implementation.

### 7.1 A Pauli-and-reset residual

Assume $`0\lt b\lt 1`$, $`0\lt a\le\sqrt b`$, and $`0\lt \tau\lt 1`$. Set

```math
h=\min\{1-b,1+b-2a\},\qquad
\eta=h-|c|.
```

If $`\eta>0`$, the channel factors as

```math
\mathcal E=\mathcal D_\eta\circ\mathcal F,
\qquad
\mathcal D_\eta=(1-\eta)\mathrm{id}+\eta\mathcal R_{I/2},
\qquad\text{(T13)}
```

where $`\mathcal F`$ is a convex mixture of Pauli conjugations and fixed-state replacements. To prove this, let $`\sigma_c`$ be the computational-basis pure state with Bloch $`z`$ coordinate $`\mathrm{sgn}(c)`$, with arbitrary choice when $`c=0`$. Define

```math
w_I=(1-h+2a+b)/4,\qquad
w_Z=(1-h-2a+b)/4,
```

```math
w_X=w_Y=(1-h-b)/4.
```

The weights are nonnegative and sum to $`1-h`$. Their affine Bloch matrices give

```math
\mathcal E=\eta\mathcal R_{I/2}
+|c|\mathcal R_{\sigma_c}
+\sum_{P\in\{I,X,Y,Z\}}w_P\mathrm{Ad}_P.
```

Dividing the last two terms by $`1-\eta`$ defines the trace-preserving $`\mathcal F`$ in (T13). If $`a\le b`$, this rate is

```math
\eta=2(1-b)\min\{\tau,1-\tau\}>0.
```

Expand every occurrence of $`\mathcal F`$ independently into its free primitives. The original thermal circuit is an average of fixed circuits with depolarizing layers of strength $`\eta`$. Bell fidelity is affine, so at least one fixed circuit has Bell fidelity at least that of the thermal circuit. Its width and prescribed counted-gate positions are unchanged. The existing depolarizing converse applies to that circuit, including any specified interval. This proves the transfer.

### 7.2 A larger residual class with one reusable scratch qubit

Put $`p=1-b`$, $`d=[a-b]_+`$, and

```math
\eta_{\rm aux}=p-\sqrt{c^2+4d^2}.
\qquad\text{(T14)}
```

When $`\eta_{\rm aux}>0`$, all Bell-based depolarizing gate converses transfer at rate $`\eta_{\rm aux}`$ with comparison width $`n+1`$. For $`a>b`$, the condition is equivalently

```math
a\lt b+(1-b)\sqrt{\tau(1-\tau)}.
```

For $`a\le b`$, the rate agrees with Section 7.1. For $`a>b`$, let

```math
\ell=\sqrt{c^2+4(a-b)^2},\qquad
u=\frac{2(a-b)}\ell,\qquad v=\frac c\ell.
```

Then $`u^2+v^2=1`$. The channels

```math
F_X(x,y,z)=(ux,0,v),\qquad
F_Y(x,y,z)=(0,uy,v)
```

are free with one scratch qubit. For $`F_X`$, prepare the scratch state $`(I+uX+vZ)/2`$, use the input in its $`X`$ eigenbasis as the control of a controlled-$`Z`$ on scratch, and discard the input. Hadamards on the control implement this basis change with Cliffords. The $`F_Y`$ construction uses a $`Y`$-basis control and scratch state $`(I+uY+vZ)/2`$. The preparations are fixed and valid, though generally nonstabilizer.

Direct comparison of Bloch coefficients gives

```math
\mathcal E=b\,\mathrm{id}
+\frac\ell2(F_X+F_Y)
+\eta_{\rm aux}\mathcal R_{I/2}.
```

The residual after removing the explicit depolarizing term is a mixture of free circuits. Process the physical sites sequentially within each ideal gap, swap each output back to its original wire, and reset scratch before reuse. The scratch occupies a counted noisy slot between gaps and carries no protected state. The same Bell-fidelity selection argument proves the transfer at width $`n+1`$.

### 7.3 Resource consequences and scope

Let $`\eta_{\rm eff}>0`$ be either valid rate above, and let $`n'`$ be $`n`$ or $`n+1`$ as appropriate. The [reference-stable depolarizing forgetting theorem](pauli_envelopes.md#theorem-e3--logarithmic-forgetting-stable-under-an-arbitrary-reference) implies, for a zero-$`T`$ circuit,

```math
F_e\le K^{-2}+2n'(1-\eta_{\rm eff})^D.
```

Indeed the selected depolarizing circuit has at least the original Bell fidelity, while its half-diamond distance from a replacement is at most the second term. A logical replacement channel has Bell fidelity $`K^{-2}`$. Thus a fixed target above $`K^{-2}`$ forces

```math
D\le
\frac{\ln[2n'/(F_e-K^{-2})]}{-\ln(1-\eta_{\rm eff})}.
\qquad\text{(T15)}
```

For the following matching comparisons take $`0\lt \epsilon\le\epsilon_0\lt 1/2`$. At fixed sufficiently weak channel parameters, the [thermal upper transfer](thermal_model.md#3-fixed-schedule-transfer-of-constructive-upper-bounds) and the [depolarizing archive](clifford_lifetime.md) give the matching zero-$`T`$ lifetime $`\Theta(\ln n)`$ for fixed payload and accuracy. The [depolarizing long-duration gate theorem](weak_noise_tradeoff.md#3-gate-lower-bound-and-matching-scale), together with the same upper transfer, gives

```math
m_T=\Theta\!\left(D[k+\ln(D/\epsilon)]\right)
```

at a sufficiently large fixed multiple of $`k+\ln(D/\epsilon)`$ physical width. Constants may depend on the physical channel and on the chosen code family. For a version uniform in weak noise, set $`g=1-(2a+b)/3`$, assume $`0\lt g\le1/20`$, and require $`\eta_{\rm eff}\ge c_0g`$ for fixed $`c_0>0`$. Then, at the width scale $`W_g=k+\ln((1+gD)/\epsilon)`$ and sufficiently large $`gD`$, the matching gate order is $`gDW_g`$. The inequalities $`\eta_{\rm eff}\le\min(1-b,1+b-2a)\le g`$ align the two noise scales.

These are sufficient parameter regimes. The rates can vanish in parts of the cold and warm parameter space. For general nonpure equilibria with finite relaxation, Theorem T2 still gives a linear lifetime ceiling. For pure damping the depolarizing transfers do not apply. Equation (T7) gives a quadratic zero-T lifetime ceiling, with [stronger bounds for rail memories](pure_damping_converses.md#4-a-rank-bound-for-one-excitation-rail-blocks).

## 8. Interpretation and proof dependencies

The proofs use three properties of the channel.

- The coherence potential counts transverse Pauli mass required for quantum transmission. The dephasing polynomial in Section 2.4 uses the same transverse decay to bound the length of a whole interval.
- The entanglement-breaking interval proof stops when the remaining algebra is classical. It can charge loss of quantum information even when a classical record remains.
- A free residual followed by depolarization inherits complete-information extinction and the stronger depolarizing gate laws.

The backward-envelope tools and quantum algebra bound are proved in [pauli_envelopes.md](pauli_envelopes.md) and [control_cost.md](control_cost.md). The matched upper bounds use the [existing coherent coding construction](tanner_memory.md), the [weak-noise tradeoff](weak_noise_tradeoff.md), and the explicit upper-transfer theorem in [thermal_model.md](thermal_model.md). The basic positive Clifford/reset representation in the $`T_2\le T_1`$ regime is also established in Garner et al., [*Simulation of thermal-relaxation noise for quantum error correction*](https://doi.org/10.1103/hgnj-v4j7); the formulas and memory consequences used here have been derived above.

The unresolved problems are the sharp pure-damping gate law at a sufficiently large logarithmic width for unrestricted architectures, the one-logarithm cold archive gap where Theorem T3 applies, and a complete zero-$`T`$ lifetime classification of the remaining nonpure thermal channels. Bounds for noisy, finite-speed, or geometrically local controls require a different control model.
