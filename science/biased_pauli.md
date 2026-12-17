# How a rare second Pauli error changes memory cost

Fix the total probability of a nonidentity Pauli error. With only Z errors, a computational-basis record survives indefinitely. A rare X or Y error can corrupt it. A memory that postpones all nonlinear decoding must preserve enough information about the early errors through every later wait. We quantify when this becomes too expensive, even for circuits that have no explicit syndrome register.

## 1. Results

Use the [storage model](model.md) with independent, identical Pauli draws at each site and wait. Let $`p=q_X+q_Y+q_Z`$, $`q_I=1-p`$. Choose a fixed Clifford basis with $`u=q_Z=\max(q_X,q_Y,q_Z)`$ and put $`v=p-u`$. A bit in this basis flips with probability $`v`$. For depolarizing replacement probability $`\gamma`$ this means $`p=3\gamma/4`$ and $`v=\gamma/2`$.

Take $`k,D\ge1`$, $`0\lt\epsilon\le\epsilon_0\lt1/2`$ and $`0\lt p_-\le p\le1/32`$. Constants are uniform in the bias, duration, payload and accuracy, with dependence on $`p_-`$, $`\epsilon_0`$ and the fixed code families allowed. The channel can change with $`D`$ within these conditions. The upper bounds achieve half-diamond error at most $`\epsilon`$. The converses require only Bell fidelity at least $`1-\epsilon`$. Write $`n_0`$ for the minimum zero-internal-T width, $`W=k+\ln(D/\epsilon)`$ and

```math
\lambda=(1-2v)^2,\qquad S=\sum_{j=0}^{D-1}\lambda^j .
```

**Zero-T width.** There are constants $`c,C\gt0`$ such that for all biases

```math
cDW e^{cvD}\le n_0\le CDW e^{CvD}.
\qquad\text{(P1)}
```

In the regime $`2v(1-v)\le p(1-p)`$ the stronger two-sided order is

```math
\boxed{n_0=\Theta\!\left(\lambda^{1-D} S[k+\ln(S/\epsilon)]\right).}
\qquad\text{(P2)}
```

This includes every sequence $`v\to0`$ eventually. At $`v=0`$, $`S=D`$ and we recover the [pure-dephasing law](thermal_converses.md#6-pure-dephasing-has-a-sharp-zero-t-law). At fixed payload and accuracy the optimal zero-T lifetime at width $`n`$ is $`\Theta(n/\ln n)`$ for $`v=0`$ and $`\Theta(\ln n/v)`$ for fixed $`v\gt0`$. Outside the stated regime of (P2), the two exponential constants in (P1) may differ.

**Active recovery.** With unrestricted internal T count the minimum width is $`\Theta(W)`$. At width $`\lceil CW\rceil`$ for sufficiently large fixed $`C`$, the optimal T count is $`\Theta(DW)`$ for large $`D`$, uniformly over bias.

**A quadratic width budget.** Fix $`k,\epsilon`$, allow at most $`D^2`$ live qubits and put $`v=a\ln D/D`$ for fixed $`a\ge0`$. The [derivation below](#4-the-transition-at-quadratic-width) gives the following large-duration laws.

| Minority rate | Minimum zero-T width | Optimal total T count at the budget |
|---|---|---|
| $`a=0`$ | $`\Theta(D\ln D)`$ | Zero |
| $`0\lt a\lt1/4`$ | $`\Theta(D^{1+4a})`$ | Zero |
| $`a=1/4`$ | $`\Theta(D^2)`$ | Zero by the [shared syndrome word](#fitting-the-exact-quadratic-ceiling) |
| $`a\gt1/4`$ | $`\Theta(D^{1+4a})`$ | $`\Theta(D\ln D)`$ |

There are intermediate gate orders. For $`v=(\ln D+\ln\ln D)/(4D)`$ the optimum at width $`D^2`$ is $`\Theta(D\ln\ln D)`$. The factor four and this intermediate regime use the [information bound](pauli_information.md).

## 2. Converse and active recovery

### A finite rank bound

The [Pauli envelope](pauli_envelopes.md) gives a short route to (P1). For an interval of $`L`$ complete waits, let $`m_I`$ count its interior T and T-dagger gates. Write $`\theta=2u`$, $`\beta=\min(p,2v)`$ and $`\delta=\epsilon/(1-2^{-k})`$. For $`s=1,\ldots,L`$,

```math
\begin{aligned}
2n(1-\beta)^{L-s}+m_I &\ge \theta s(1-\delta) B_s,\\
B_s&=\max\left\{k,\frac{[\ln(s(1-\delta)/\delta)]_+}{\ln(1/\theta)}\right\}.
\end{aligned}
```

Here $`[x]_+=\max(x,0)`$. Start at the right end of the interval with all Pauli observables, of binary rank $`2n`$. Move backward through the last $`L-s`$ waits. Decompose each site channel using $`\Delta_P=(\mathrm{id}+\mathrm{Ad}_P)/2`$ as

```math
(1-2p)\mathrm{id}+\sum_{P=X,Y,Z}2q_P\Delta_P .
```

A selected dephasing imposes its local commutation form as a zero constraint on the current label space of rank $`R`$. Order sites. The span of all local forms grows by $`d_i\in\{0,1,2\}`$ at each site with total growth $`R`$. Count a selected form only if it is outside the span of **all** earlier sites' forms. The counted forms are independent. At increment two every possible selected form counts, with total probability $`2p`$. At increment one at least two count, with probability at least $`2v`$. Thus the next rank $`R'`$ has conditional mean at most $`(1-\beta)R`$. In fact for $`z\ge1`$,

```math
\mathbb E[z^{R'}\mid V]\le [\beta+(1-\beta)z]^R .
```

Indeed each increment-two site contributes a factor at most $`1-2p(1-1/z)\le[1-\beta(1-1/z)]^2`$ to the moment of the negative loss. The increment-one factor is at most $`1-\beta(1-1/z)`$. The selected forms here are mathematical mixture variables. The circuit never sees them.

For the first $`s`$ waits expose only $`\Delta_Z`$ with probability $`\theta`$ and resolve the remainder into Paulis. The [entanglement-breaking interval proof](thermal_converses.md#5-dephasing-or-sufficiently-strong-transverse-decay) now applies. In a live branch choose $`j`$ pivots spanning the X projection. Mean rank loss is at least $`\theta j`$. If all pivots dephase, only diagonal observables survive and this branch stops with Bell overlap at most $`2^{-k}`$. The total stopping probability is at most $`\delta`$. Let $`A`$ sum the live probabilities and $`J`$ sum the expected live pivot counts. Then

```math
A\ge s(1-\delta),\qquad
\delta\ge A\theta^{J/A},\qquad J\ge ks(1-\delta).
```

The middle inequality sums disjoint first stops and uses Jensen. The last follows from the [Pauli algebra bound](control_cost.md), since the kernel of the X projection is isotropic and the live branch transmits at most $`j`$ coherent qubits. Cliffords and fixed replacements cannot increase rank, and every T slot adds at most one. Telescoping bounds $`\theta J`$ by the stated left side, including all earlier charges without discount.

Take $`L=D`$, $`s=\lceil D/2\rceil`$, $`m_I=0`$. Then $`\beta\ge v`$, $`\theta\ge2p_-/3`$, and $`B_s=\Omega(W)`$ since $`k\ge1`$. This gives the lower half of (P1).

### The sharper converse

The [information proof](pauli_information.md#1-statement) gives

```math
2n\rho^{D-s}+m_T\ge c\,s[k+\ln(s/\epsilon)],
\qquad
\rho=1-\min\{4v(1-v),2p(1-p)\}.
```

In the regime of (P2), $`\rho=\lambda`$. Take $`s=\lceil S\rceil\le D`$. For $`\lambda\lt1`$, $`s-1\le S\le1/(1-\lambda)`$ and $`\ln\lambda\ge-(1-\lambda)/\lambda`$. Thus $`\lambda^{s-1}\ge e^{-1/\lambda}`$, uniformly bounded away from zero. For $`\lambda=1`$ the same conclusion holds directly. Setting $`m_T=0`$ proves the lower half of (P2).

### Processing near minimum width

Taking $`s=D`$ already gives $`2n+m_T=\Omega(DW)`$. For the width lower bound use $`n\ge k`$ and the event of simultaneous site dephasing in some wait. Its probability $`1-(1-\theta^n)^D`$ cannot exceed $`\delta`$. At fixed weak total rate these imply $`n=\Omega(W)`$.

For the upper bound use the [counted Tanner recovery](tanner_memory.md) with a constant number of inner five-qubit levels, one batch per wait. Each inner failure requires at least two faulty children. Disjoint blocks give the recursion $`x\mapsto10x^2`$ from initial nonidentity rate $`p\le1/32`$. After a fixed number of levels the rate is below half the outer decoder's fixed fresh-error fraction. Existing logical Paulis do not affect inner syndromes. The Tanner invariant and a binomial tail thus give error at most $`\epsilon`$ with outer length $`N=O(W)`$, total width $`O(W)`$ and $`O((D-1)W)`$ charged gates. Every good trajectory recovers all reference-entangled inputs. This also works without knowing the relative X,Y,Z rates.

## 3. A zero-T circuit with different block sizes over time

Old records are expensive. Allocate a larger share of the failure budget to the earliest waits, so that each of them needs a shorter message. For $`j=1,\ldots,D`$ put

```math
\pi_j=\lambda^{j-1}/S,\qquad
\epsilon_j=\epsilon\pi_j,\qquad \ell_j=D-j .
```

**One wait.** Choose a stabilizer code of length $`m_j=O(k+\ln(2/\epsilon_j))`$ and distance greater than $`2\lfloor m_j/16\rfloor`$. For a uniformly random stabilizer a nonidentity label has zero syndrome with probability at most $`2^{k-m_j}`$. The number of relevant nonzero labels of weight at most $`m_j/8`$ is bounded by $`2^{m_j h_2(1/8)}3^{m_j/8}`$, with $`h_2`$ binary entropy in bits. The product is below one for a sufficiently large multiple of $`k`$. A binomial tail at fraction $`1/16`$ bounds the failure probability of minimum-weight decoding by $`\epsilon_j/2`$.

Use a Clifford encoder. After the wait invert it. Every physical Pauli becomes a logical Pauli and an ancillary Pauli on the decoded wires. The ancillas now carry the fresh syndrome in the computational basis. The logical Pauli may be unknown, but it acts on the $`k`$ bare wires independently of the incoming state. Its value modulo phase is determined by the syndrome on every correctable error. Copy the syndrome, reset the used ancillas, and encode the bare wires in the next code **without correcting them**. Accumulated logical Paulis pass through every encode/decode pair unchanged and never affect the new syndrome. This allows a change of code length in an ideal gap. The endpoint reads the last syndrome directly and removes the product of the inferred logical Paulis. No earlier step computes the decoding table.

**One noisy history word.** At birth encode the $`b_j=m_j-k`$ syndrome bits by CNOTs into a binary linear codeword of length $`M_j`$. Leave its symbols idle in the Z basis. At age $`\ell`$ each has crossover probability $`x=(1-(1-2v)^\ell)/2`$, independently. For a random fair binary generator each nonzero message difference maps to independent fair bits. For words at distance $`d`$ the probability of preferring a rival, counting ties, is at most $`[2\sqrt{x(1-x)}]^d`$ by the binary likelihood bound. Averaging over generators and summing over rivals gives

```math
2^{b_j}\left(\frac{1+\sqrt{1-\lambda^\ell}}2\right)^{M_j}
\le 2^{b_j}\exp(-M_j\lambda^\ell/4).
```

For a fixed generator the union of these failure events depends only on the additive noise and the message differences. Consequently one fixed generator works for every sent word. For $`j\lt D`$ take

```math
M_j=\left\lceil4\lambda^{-\ell_j}
[b_j\ln2+\ln(2/\epsilon_j)]\right\rceil .
```

Omit empty words. Each history fails with probability at most $`\epsilon_j/2`$. The data and history bounds sum to at most $`\epsilon`$, and success is exact on every input, including a reference.

**Peak width.** Reserve the largest data block and every archival wire. The inverse encoder exposes the syndrome on existing data wires. New record wires can be reset at birth, and all remaining space for the next data block can be reset after copying. Thus $`\max_j m_j+\sum_{j\lt D}M_j`$ suffices. Bounding the maximum by the corresponding weighted sum gives

```math
n\le C\lambda^{1-D} S\left[k+\ln(2/\epsilon)+H(\pi)\right].
```

Here $`H(\pi)=\ln S+\mathbb E_\pi[j-1]\ln(1/\lambda)`$ in nats. For $`\lambda\lt1`$ the mean is at most the mean of the untruncated geometric distribution $`\lambda/(1-\lambda)`$, so the second term is at most one. At $`\lambda=1`$ the distribution is uniform. This proves the upper bound in (P2) for every bias. Since $`S\le D`$ and $`-\ln\lambda=O(v)`$, it also proves (P1). The [finite checks](../verification/verify_biased_pauli.py) cover all binary five-symbol generators for two-bit messages, including ties and singular generators. A second check passes an uncorrected logical Pauli from a five-qubit code to the seven-qubit Steane code and recovers both corrections from a noisy first record and a fresh final syndrome.

### Trading width for processing

The same bounds determine the gate order over a range of smaller widths. Assume $`2v(1-v)\le p(1-p)`$ as in (P2). Define

```math
W_x=k+\ln(x/\epsilon),\qquad
A=\lambda^{1-D}S W_S,\qquad t=-\ln\lambda .
```

For sufficiently large constants $`C,b_0`$, suppose $`n\ge C W_D`$ and $`b=\ln(A/n)\ge b_0`$. Put $`z=\min(D,b/t)`$, using $`z=D`$ at $`t=0`$. Then the optimal total T count is

```math
m^\star(n,k,D,\epsilon)=\Theta(z W_z).
```

This covers widths from a sufficiently large multiple of minimum width up to a sufficiently small multiple of the zero-T width. Constants near the exact zero-T threshold remain undetermined.

**Lower bound.** Choose $`s=\lceil z/2\rceil`$ in (P3). The width term is

```math
2n\lambda^{D-s}=2e^{-b+t(s-1)}S W_S
\le 2e^{-b/2}S W_S .
```

Here $`S\le D`$, and for $`t\gt0`$ also $`S\le1/(1-e^{-t})\le2/t`$ in our range. Hence $`S\le z`$ for $`b\ge2`$. Since $`sW_s=\Omega(zW_z)`$, a large enough $`b_0`$ absorbs the width term.

**Upper bound.** Run the active Tanner construction for $`J=\min(D,\lceil2z\rceil)`$ waits using $`O(W_z)`$ qubits, $`O(z W_z)`$ charged gates and error at most $`\epsilon/2`$. If a suffix remains, hand its **entire pre-decoder register** to the Clifford encoder of Section 3 for the remaining waits, using error budget $`\epsilon/2`$. The archive protects this register including its residual error and all correlations. The one final endpoint decodes the archive and then applies the Tanner decoder. Channel contraction adds the two error budgets. No intermediate decoder is free.

In this case $`z=b/t`$ and $`tD\gt2b`$. Thus $`S\ge(1-e^{-2b})/t`$ and $`W_z\le W_S+\ln(2b)`$. The shorter archive has geometric sum at most $`S`$, and its exponential factor shrinks by $`\lambda^J\le e^{-2b}`$. Its width, including the enlarged payload, is at most $`C' e^{-2b}A(1+\ln(2b))`$. This fits within $`n=Ae^{-b}`$ with room for the handoff when $`b_0`$ is large enough. The active width fits by choice of $`C`$.

## 4. The transition at quadratic width

For fixed $`a\gt0`$ and $`v=a\ln D/D`$ one has $`-\ln\lambda=4v+O(v^2)`$, $`Dv^2=o(1)`$ and $`S\sim D/(4a\ln D)`$. Equation (P2) gives $`n_0=\Theta(D^{1+4a})`$. For $`a\gt1/4`$ choose $`1/(4a)\lt\eta\lt1`$ and take $`s=D-\lfloor\eta D\rfloor`$ in (P3). The width term is at most $`2D^{2-4a\eta+o(1)}=o(D)`$. The necessary gate count is $`\Omega(D\ln D)`$, attained by active recovery. The same gate order follows when $`vD/\ln D\to\infty`$ by (P1)'s finite rank bound with half the waits. When $`vD=o(\ln D)`$, (P1) already fits the budget with no internal T gates.

### Fitting the exact quadratic ceiling

**Claim.** For independent, identically distributed Pauli errors with $`p\le1/32`$, $`v=\ln D/(4D)`$ and fixed payload $`k`$, a circuit using only Cliffords and resets during storage has vanishing half-diamond error and

```math
\limsup_{D\to\infty} n/D^2\lt 0.975726 .
```

Thus $`n\le D^2`$ suffices for all sufficiently large $`D`$. Equation (P2) alone gives the order without settling this inequality. The saving comes from writing many syndromes into the **same noisy word**. The word length depends on the logarithm of the number of plausible syndrome sequences. The circuit never needs a separate workspace to compress them.

**Data code.** Set $`m=\lceil3.2\ln D\rceil`$ and $`r=\lceil\log_2(m+1)\rceil`$. Let $`U`$ be the binary row space of the matrix with columns the $`r`$-bit representations of $`1,\ldots,m`$. It has rank $`r`$ since the columns include all unit vectors. Choose $`k`$ extra rows so every nonzero combination of them, plus any vector in $`U`$, has weight greater than $`0.49m`$. Independent uniform rows violate this condition with probability at most $`(2^k-1)2^r e^{-2(0.01)^2m}=o(1)`$ by Hoeffding's inequality. In particular their span $`L`$ has dimension $`k`$ modulo $`U`$.

Take a CSS code with Z checks spanning $`U`$ and X checks spanning $`(U+L)^\perp`$. The checks commute and have total rank $`m-k`$. The distinct nonzero columns locate up to one X component. Two Z components of weight at most $`0.245m`$ with the same syndrome differ by a vector in $`U+L`$ of weight at most $`0.49m`$. It must belong to $`U`$, so the ambiguity is a stabilizer. A Y error contributes to both components.

Use the inverse encoder and deferred logical correction of Section 3 after each wait. Denote binary entropy and binary relative entropy in nats by $`h`$ and $`\mathrm{KL}`$. Since $`q_Z+q_Y\le 1/32`$, the probability that any wait exceeds either correction radius is at most

```math
D\left[\binom m2 v^2+e^{-m\,\mathrm{KL}(0.245\Vert 1/32)}\right]=o(1).
```

Indeed $`Dm^2v^2=O((\ln D)^4/D)`$ and $`3.2\,\mathrm{KL}(0.245\Vert 1/32)\gt1.0121`$.

**Writing the record.** Read the final syndrome directly. Group the first $`D-1`$ syndromes into consecutive blocks of $`B=\lceil D/(20\ln D)\rceil`$ waits, padding the last sequence with zeros if needed. Block $`j`$ starts just after wait $`1+jB`$, with $`j`$ starting at zero. Set

```math
\begin{aligned}
\ell_j &= D-1-jB,\\
H &= mB\,h(0.032)+B\ln(m+1),\\
M_j &= \left\lceil 2.1\,\lambda^{-\ell_j}H\right\rceil .
\end{aligned}
```

At the first write reset $`M_j`$ targets to zero. At each write, use CNOTs to add a prescribed binary linear function of the fresh syndrome to these targets. Then reset the syndrome wires for reuse. The targets never control the data. Along each Pauli trajectory the syndrome and targets have definite computational-basis values, so phase errors on them contribute at most a global phase. Existing bit flips simply add modulo two.

Concatenate the write matrices for block $`j`$ horizontally to form $`A_j`$. For the padded syndrome string $`s_j`$, the endpoint sees $`A_j s_j+E_j`$. Every target has experienced $`\ell_j`$ waits since the first write, including waits before later writes. Thus the bits of $`E_j`$ are independent of each other and of the data errors, with crossover $`(1-d_j)/2`$ where $`d_j=(1-2v)^{\ell_j}=\lambda^{\ell_j/2}`$.

**Reading the record.** Admit only error patterns within the per-wait correction radii and with at most $`0.032mB`$ Z components across the block. Exceeding the latter limit has probability at most $`e^{-mB\,\mathrm{KL}(0.032\Vert1/32)}`$, also for a short final block by domination. Count **distinct syndrome strings** as candidates. There are at most $`(m+1)^B e^{mB h(0.032)}=e^H`$, by counting X positions per wait and Z positions over the block. All admitted patterns for a given string require the same logical correction.

At readout seek a unique candidate whose image is within Hamming radius $`M_j(1-0.98d_j)/2`$ of the received word. Use a fixed fallback on ambiguity or failure. The true image misses this radius with probability at most

```math
\exp(-0.02^2 M_j d_j^2/2)\le e^{-0.00042H}.
```

Choose independent fair matrix entries for the existence proof. Every nonzero difference of strings maps to a uniform binary word independent of the record noise. Adding the noise to this difference leaves it uniform. For any admitted true string, Hoeffding's inequality and a union bound give expected probability of a rival in the ball at most

```math
\exp(H-0.98^2 M_j d_j^2/2)\le e^{-0.00842H}.
```

One fixed matrix per block works for all the allowed independent Pauli laws with this $`v`$. Condition the data errors on their four label counts over the actual sites and waits of the block. Arrangements with these counts are uniform, and the record noise depends only on $`v`$. Sum the conditional rival probabilities over all count tuples, assigning zero to the rival event outside the admission conditions. The expectation of this sum is at most $`(mB+1)^4e^{-0.00842H}`$. Fix a matrix whose sum is at most this bound. Each conditional probability is then at most the bound, as is every mixture of them.

There are $`O(\ln D)`$ blocks and $`H=\Theta(D)`$, so all archive failure terms together vanish. On success the final decoder removes the product of the inferred logical Paulis, exactly restoring even a reference-entangled input. The bad trajectories have input-independent probability $`o(1)`$, which bounds the half-diamond error. The schedule uses no intermediate measurement or random key.

**Peak width.** The $`m`$ data wires include the syndrome ancillas. Reserve all targets from the start. Summing a geometric series gives

```math
n\le m+\sum_j M_j
\le m+O(\ln D)+\frac{2.1H\,\lambda^{1-D}}{1-\lambda^B}.
```

Here $`\lambda^{1-D}\sim D`$, $`\lambda^B\to e^{-1/20}`$ and $`H/D\to3.2h(0.032)/20`$. Therefore

```math
\limsup_{D\to\infty}\frac{n}{D^2}
\le\frac{2.1\cdot3.2\,h(0.032)}{20(1-e^{-1/20})}
\lt0.975726\lt1 .
```

The [finite checks](../verification/README.md#what-is-checked) certify the numerical inequalities and test the shared word. The optimal leading coefficient and a practical starting duration remain unknown.

### Intermediate gate counts

Keep the same fixed payload and accuracy. Let $`4vD=\ln D+\tau`$ with $`|\tau|=o(\ln D)`$. Then $`n_0=\Theta(D^2 e^\tau)`$. For sufficiently large fixed $`C_0`$ the following hold for large $`D`$.

- If $`\tau\le -C_0`$, zero internal T gates suffice.
- For bounded $`\tau`$ the optimum is at most $`O(D)`$. At $`\tau=0`$ it is zero by the construction above.
- If $`\tau\ge C_0`$, the optimum is $`\Theta(D\tau)`$.

To see all three cases, $`S\sim D/\ln D`$ and $`W_S\sim\ln D`$ give $`A=(1+o(1))D^2 e^\tau`$. For $`\tau\le-C_0`$ the archive fits by (P2). For $`\tau\ge C_0`$, apply the [width–processing tradeoff](#trading-width-for-processing) with $`n=D^2`$. Then $`b=\tau+o(1)`$, $`t\sim\ln D/D`$, $`z\sim D\tau/\ln D`$ and $`W_z\sim\ln D`$. This gives $`\Theta(D\tau)`$.

For bounded $`\tau`$, use the same construction within the smaller budget $`n'=\min\{D^2,\lfloor A e^{-b_0}\rfloor\}`$. This is still $`\Theta(D^2)`$, and $`b_0\le\ln(A/n')=O(1)`$. Thus $`z=O(D/\ln D)`$ and the upper bound is $`O(D)`$. Whenever an active prefix is used, Section 3's handoff protects its full register until the final decoder.

## 5. Correlated Pauli faults

There is also a minimax version of (P1). Fix the same weak $`p`$ and a known Z axis. For every wait and site set $`A`$ assume the probability that all of $`A`$ are hit by nonidentity Paulis is at most $`p^{|A|}`$. For every set $`F`$ of distinct site-time pairs require the probability that every pair has X or Y to be at most $`v^{|F|}`$, with $`0\le v\le2p/3`$. The complete trajectory is independent of the input. This [local stochastic assumption](https://doi.org/10.1038/s41567-020-0948-z) allows correlations. A bound on individual rates alone would be insufficient.

One fixed circuit per budget and specified bounds suffices for this whole class. To obtain the converse take the independent member with $`q_Z=p-v`$ and $`q_X=q_Y=v/2`$. For achievability, a hit count $`X`$ on $`M`$ sites with joint bounds of strength $`x`$ satisfies

```math
\mathbb E e^{tX}\le[1+x(e^t-1)]^M,\qquad t\ge0,
```

by expanding the product over sites. This gives the binomial upper tail above the mean. Use Section 3's one-wait data code with common length $`O(W)`$ and equal error budgets. Encode each syndrome in a binary word of length $`M=O(W)`$ and distance at least $`M/4`$. Such a code exists by the union bound $`2^{b_j-M[1-h_2(1/4)]}\lt1`$ for a sufficiently large length.

When $`v=0`$ the words remain exact. Otherwise split each remaining storage duration into blocks of at most $`\lfloor1/(32v)\rfloor`$ waits, taking full blocks except possibly the last. **Before the first exposure** of a coded bit make three copies. At each later block boundary repeat this operation on each live copy. The final decoder takes recursive majorities. An edge flip requires at least one X or Y within its block. Any specified set of edges has joint flip probability at most $`x^{\#\text{edges}}`$, $`x=1/32`$, by choosing a witness time on each disjoint edge.

A wrong majority requires two children with an incoming edge flip or a failing subtree. Sum the weights of the resulting witness sets recursively. Starting at $`a_0=0`$, the bound $`a_{h+1}=3(x+a_h)^2`$ stays below $`1/32`$. Distinct child subtrees and distinct symbols have disjoint locations. Multiplying witness weights and summing shows that any $`l`$ specified symbol errors have joint probability at most $`(1/32)^l`$, without conditioning on data success. The count bound above makes the probability of at least $`M/8`$ bad symbols exponentially small in $`M`$. A union bound protects all words. There are at most $`1+64vD`$ tree levels. Counting every copy gives $`O(DW)\exp(O(vD))`$ width, as claimed. The sharper constants in (P2) use independence.

The active-recovery orders also hold in this minimax problem. In a wait the failure of each of $`l`$ disjoint five-qubit blocks needs a faulty pair in every block. Summing over at most $`10^l`$ choices gives joint strength $`10p^2`$ at the next level. Iterate on disjoint groups and use the same count bound on the outer block. A union bound over waits needs no conditioning on earlier errors. The independent member supplies the matching converse.
