# Linear processing at the sharp rail excitation count

For fixed pure damping below one-half loss, a memory can attain the sharp excitation count, use linear live width, and spend only linearly many T gates **in every internal gap**. The construction uses two kinds of information from an erased block. A prescribed subset of its Bell labels is inexpensive to recover on most waits. On the remaining waits the circuit keeps all surviving labels and solves for their logical effect while storage continues.

## 1. The resource bound

Fix a loss probability $`0\lt p\lt 1/2`$, survival $`b=1-p`$, payload dimension $`K=2^h`$ for a fixed integer $`h\ge1`$, and $`0\lt\epsilon\le\epsilon_0\lt 1/2`$. Write $`D`$ for the number of noise layers, $`L=\ln(D/\epsilon)`$ and $`A=-\ln(2\sqrt{pb})`$. For all sufficiently large integer $`r`$, there is a fixed circuit with error

```math
\frac12\|\mathcal M-\mathrm{id}_K\|_\diamond
\le D\big(C e^{-Ar}/\sqrt r+C'e^{-(A+\eta)r}\big)
```

for some constants $`C,C',\eta\gt0`$. In particular one can choose

```math
r=\frac{L-\tfrac12\ln L+O(1)}{A},
\qquad n=O(r),
\qquad \max_{1\le j\lt D} m_{T,j}=O(r),
\qquad m_T=O((D-1)r).
```

Here $`m_{T,j}`$ counts all T and T-dagger slots prescribed in gap $`j`$. The peak claim applies when $`D\ge2`$. The excitation converse gives the same first two terms even with unrestricted ideal gap channels. At linear width, fixed error and long lifetimes, the rail processing converse gives $`\Omega(Dr)`$ total charged gates. The present result attains that order at additive-constant excitation precision. The constants in the construction can be large and depend on the fixed parameters. Code and circuit choices may be nonuniform in $`r`$. [Excitation converse](rail_excitations.md) · [Processing converse](pure_damping_converses.md) · [Alternative decoders and width tradeoffs](rail_processing.md)

At each noise entrance there is exactly one quantum excitation in each of $`r`$ prescribed rail groups. Its position carries the group's symbol. Pure damping independently keeps each symbol with probability $`b`$ or erases it to a distinguishable vacuum with probability $`p`$, also for entangled symbols. Other persistent registers are jointly classical in a known basis, including their correlations with the quantum data and reference. All register sites, empty rails, resource states and scratch count toward width. The model permits global ideal Clifford gates, replacement by fixed input-independent joint states, unrestricted endpoints, and no external measurement or noiseless classical storage between waits. [Storage model](model.md) · [Pure-damping model](thermal_model.md)

## 2. The dimension of the logical information lost on a mask

Given binary spaces $`L_0\subseteq H_0\subseteq\mathbb F_2^s`$, the CSS code for $`H_0/L_0`$ uses uniform superpositions on cosets of $`L_0`$ in $`H_0`$. A Pauli word, with its scalar phase omitted, has a shift and a phase coordinate. The normalizer spaces for these two coordinates are $`H_0,L_0^\perp`$, and the stabilizer spaces are $`L_0,H_0^\perp`$. Suppose the Pauli words supported on an erasure induce the shift and phase uncertainty space $`U_X\oplus U_Z`$ at the input of this code. Intersect with the normalizer and take the image in its logical quotient. The resulting lost logical dimension is

```math
 \dim(U_X\cap H_0)-\dim(U_X\cap L_0)
 +\dim(U_Z\cap L_0^\perp)-\dim(U_Z\cap H_0^\perp).
```

Consider a chain of nested spaces $`0=F_0\subseteq F_1\subseteq\cdots\subseteq F_v=\mathbb F_2^s`$, called a complete flag here because it has both endpoints. Encode each successive quotient on a separate copy of the same $`s`$ coordinates. Copies carry separate input registers and experience the *same mask*. They encode $`s`$ logical qubits altogether. If the lost spaces on each copy are $`U_X,U_Z`$, summing the displayed differences telescopes to $`\dim U_X+\dim U_Z`$. Once the mask is fixed, missing Pauli choices on the copies form a direct sum. Their locations can be perfectly correlated. This argument also works over $`\mathbb F_q`$ for $`q=2^m`$, with binary dimension obtained by multiplying field dimension by $`m`$. Shift coordinates are expanded in a field basis and phase coordinates in its absolute-trace dual.

## 3. Two levels of CSS encoding

**Lengths and rate.** Choose $`p\lt\tau\lt1/2`$ and a fixed quantum CSS Tanner family of rate at least $`R\gt1/[2(1-\tau)]`$. Denote its physical length by $`N`$, its logical length by $`k_N\ge RN`$ and a repeated-update fresh-error threshold for both CSS sectors by $`u\gt0`$. A prescribed number of Tanner iterations uses $`O(N)`$ gates and wires. With at most $`uN`$ new errors per update it preserves a bounded residual modulo stabilizers. Subsequent clean iterations contract that residual by a fixed factor. Complementary fixed local rates $`\rho,1-\rho`$ give quantum rate at least $`(1-2\rho)^2`$. Taking $`\rho`$ sufficiently small gives the required margin. At any prescribed pair of fixed interior rates, random local codes and their duals have positive relative distance with high probability. The product-expansion theorem of Kalachev and Panteleev, quoted as Theorem 6 by Leverrier and Zémor, and a union bound give a choice with product expansion also for the pair and its duals. The fixed-degree graph family supplies an available length in $`[cX,X]`$ for every sufficiently large $`X`$, with fixed $`c\gt0`$. [Tanner update, invariant and length family](tanner_memory.md) · [Leverrier and Zémor, Theorem 6](https://arxiv.org/abs/2208.05537) · [Gu et al., code and decoding theorems](https://arxiv.org/abs/2306.12470)

Fix a large constant $`d_0`$. Take an available $`N`$ between $`c\lfloor r/d_0\rfloor`$ and $`\lfloor r/d_0\rfloor`$. Partition the $`r`$ groups into $`N`$ blocks, each of length $`s=d`$ or $`d+1`$, where $`d=\lfloor r/N\rfloor`$. Thus $`d\ge d_0`$, $`d`$ is bounded independently of $`r`$ and $`N=\Theta(r)`$. Set $`t=\lceil\tau(d+1)\rceil`$. For all possible $`d`$, a sufficiently large $`d_0`$ ensures $`2t\lt d`$ and $`R(2d-2t)\gt(1+\zeta)(d+1)`$ for some fixed $`\zeta\gt0`$. Also choose $`d_0`$ large enough that $`\Pr[\mathrm{Bin}(s,p)\gt t]\lt u/6`$ for both lengths. This is possible since $`\tau\gt p`$. Finally fix one field $`q=2^m`$ greater than every such $`d+1`$, with $`q^2\gt b/p`$. All these choices precede the growing circuit family.

**Polynomial quotients within each block.** Fix its $`s`$ distinct evaluation points $`\alpha_i\in\mathbb F_q`$. Start with the zero space and successively include the evaluation spaces of polynomials of degrees at most $`0,1,\ldots,s-1`$. Quotient $`j`$ carries one field symbol. A normalizing shift word is the evaluation of $`f`$ of degree at most $`j`$ and its logical shift is $`f_j`$. A normalizing phase word has entries $`w_i g(\alpha_i)`$, where

```math
w_i=\Big(\prod_{a\ne i}(\alpha_i-\alpha_a)\Big)^{-1},
\qquad \deg g\le s-1-j.
```

Lagrange interpolation gives $`\sum_i w_i f(\alpha_i)g(\alpha_i)=f_j g_{s-1-j}`$ by taking the coefficient of $`X^{s-1}`$. This annihilates every stabilizing shift and gives the logical pairing after taking the trace. The space has the dimension of the full phase normalizer. Hence the logical phase is $`g_{s-1-j}`$. With $`e`$ erasures, surviving evaluations determine the shift if $`s-e\ge j+1`$ and the phase if $`e\le j`$. In every block with $`e\le t`$, the ordinary decoder retains the following fixed sectors.

| Common quotient index | Labels retained |
| --- | --- |
| $`0\le j\lt t`$ | Shift |
| $`t\le j\lt d-t`$ | Shift and phase |
| $`d-t\le j\lt d`$ | Phase |

Use three copies of the whole polynomial flag on the same groups. A site in a block holds all $`3s`$ field symbols in the position of one excitation on $`q^{3s}`$ rails. Although this alphabet can be enormous, it is fixed independently of $`r,D,\epsilon`$. A group erasure loses all its copies and modes together.

**Tanner quotients across blocks.** Write $`C_1/C_0`$ for the chosen binary Tanner code. For each common $`j`$ and each of its $`m`$ binary coordinates, use the three copies across the $`N`$ blocks as the physical coordinates of the three successive quotients in

```math
 0\subseteq C_0\subseteq C_1\subseteq\mathbb F_2^N .
```

The middle quotient is the Tanner code. On each binary coordinate of the additional quotient in the $`v=r-dN`$ longer blocks use the flag $`0\subseteq0\subseteq\mathbb F_2^v\subseteq\mathbb F_2^v`$. Its middle copy is the identity. The combined isometry before the final outer restriction encodes $`M=mr`$ binary qubits.

For a fixed erased set $`E`$, the lost shifts of any single polynomial quotient form either zero or the whole field, because they are the image of a field-linear map to one symbol. The same holds for phases, separately. Thus their binary coordinates factor in the chosen dual bases. The three copies have identical lost spaces. Apply the dimension identity to the Tanner flags and sum over the polynomial quotients. Applying it again to each polynomial flag yields

```math
 \dim U(E)=2m|E|,
```

where $`U(E)`$ is the logical image of all normalizing Paulis supported on the erased, unpacked binary coordinates. The erased rail symbol has the full operator algebra on its address, so this calculation describes the actual flagged loss. Composition here is exact. A Pauli normalizing the concatenation must first normalize each inner code, since all inner stabilizers remain stabilizers. Conversely each available inner logical has a representative on the erased physical coordinates, and any combination obeying the Tanner normalizer constraints lifts to such a representative.

On the $`2M`$ binary logical Pauli coordinates define a fixed projection $`\pi`$. It selects the middle Tanner quotient of each common mode and retains the table's sectors. Its rank satisfies

```math
a=m k_N(2d-2t)\gt M+\delta r
```

for a fixed $`\delta\gt0`$ because $`r\le N(d+1)`$. The full encoder uses all three Tanner quotients. This projection specifies which information the ordinary decoder needs.

## 4. One outer code for both decoding procedures

Restrict the $`M`$ inputs to a uniformly Clifford-conjugated $`[[M,h]]`$ binary stabilizer code. Its normalizer has $`2^{M+h}`$ elements up to phase, of which $`2^{M-h}`$ stabilize it. Transitivity on nonzero Paulis gives every fixed nonzero Pauli probability

```math
 \xi=\frac{(4^h-1)2^{M-h}}{4^M-1}\le C_K 2^{-M}
```

of inducing a nontrivial logical action. A mask is uncorrectable exactly when $`U(E)`$ contains such a Pauli, by the stabilizer erasure criterion. For a fixed mask with $`e`$ erasures, a union bound limits the ensemble probability to $`\min(1,C_K q^{2e-r})`$. At or above half the binomial upper tail is $`O_p(e^{-Ar}/\sqrt r)`$. Moving down from half, the binomial mass increases by at most $`b/p`$ per step while the factor $`q^{2e-r}`$ decreases by $`q^{-2}`$. Stirling's bounds at the center and the resulting geometric sum give mean uncorrectable-mask probability $`O_{p,K}(e^{-Ar}/\sqrt r)`$ for either parity.

Separately, the probability that $`\ker\pi`$ contains a nontrivial outer logical is at most $`\xi 2^{2M-a}=O_K(2^{-\delta r})`$. For large $`r`$ this is less than one-half. Markov's inequality now fixes a single outer code satisfying the kernel condition and at most three times the mean global mask bound. Write $`\mathcal N`$ for its normalizer and $`\lambda:\mathcal N\to\mathbb F_2^{2h}`$ for its logical label. The kernel condition says $`\ker\pi\cap\mathcal N\subseteq\ker\lambda`$, so a fixed binary linear map $`J`$ obeys $`J\pi(y)=\lambda(y)`$ for every $`y\in\mathcal N`$. The map is defined first on $`\pi(\mathcal N)`$ and extended linearly.

## 5. Ordinary waits accumulate partial Bell words

Let $`V`$ encode the payload into the unpacked binary registers of the entire stabilizer construction, and let $`U`$ pack each site's binary address into its unary rails. After a wait, compute occupancy and unpack the surviving groups. Use the fixed resource $`(\overline V\otimes UV)|\Phi_K\rangle`$, whose comparison half is the complex conjugate encoding in the Bell basis convention and whose output half is the next **encoded and packed** target. For a full binary Bell outcome $`P`$ the output Kraus map on an encoded input is proportional to $`UV(V^\dagger P V)`$, up to the fixed transpose convention. It vanishes off the concatenated normalizer. Otherwise it applies its logical Pauli on the packed output. Such outcome probabilities are input-independent, including for inputs entangled with a reference. Bell reading uses Clifford basis changes, copying and reset to dephase records. Erased positions have no recorded Bell label. Tracing them out is equivalent to summing all their full Bell outcomes. Branching on the available records therefore gives the same channel as coarse-graining a latent full normalizer word. A globally correctable mask gives the same logical frame for every compatible completion.

Let a block be bad when it loses more than $`t`$ sites. Declare the wait rare if more than $`uN/3`$ blocks are bad. The bad-block probabilities are below $`u/6`$ and masks are independent across blocks, so a Chernoff bound gives rare probability at most $`e^{-c_0r}`$ for a fixed $`c_0\gt0`$. The rare indicators are independent across waits. The circuit computes the block flags by fixed local tables and the count by a tree of binary adders of total size $`O(N)`$. Unpacking and the polynomial interpolation tables also take $`O(r)`$ charged slots and live wires since every group and block has fixed maximum size.

On each ordinary wait, consider the latent full physical word of the *middle* Tanner copy in a sector retained by $`\pi`$. It is a binary $`N`$-word $`v`$ in $`C_1`$ for shifts or $`C_0^\perp`$ for phases. Good blocks supply its bits exactly. Fill bad blocks by zero. The result $`v'`$ differs from $`v`$ on at most $`uN/3`$ positions. On a rare wait, use zero for both increments in this accumulator and send the available full record to the separate service. Each sector has one classical word accumulating the sum of the inferred increments. The intended sum of the true increments always lies in its normalizer space. The needed logical coset is modulo $`C_0`$ for shifts or $`C_1^\perp`$ for phases. There are only constantly many streams.

Between waits, protect each accumulator bit by a fixed repetition. In the gap regenerate each repeated bit, add the inferred increment by XOR and perform the prescribed fixed Tanner update. Its parity checks see only the error about the intended running sum. Choose the repetition so that the probability of more than $`uN/3`$ new record errors in any stream per wait is at most $`e^{-Hr}`$ for a prescribed $`H\gt A`$. Indeed a stored one on $`s_0`$ repeated sites is misread by OR only when all are damped, with probability $`p^{s_0}`$. Sampling hypothetical independent damping on zero bits too gives independent dominating indicators. At a fixed positive error fraction, the binomial upper-tail exponent becomes arbitrarily large as $`s_0`$ increases, and $`N=\Theta(r)`$. On the remaining histories the combined fresh error is below $`uN`$. By the repeated-round invariant all stored words stay within bounded reduced distance of the correct accumulated cosets. At the endpoint $`O(\log N)`$ clean Tanner updates reduce the integer distance to zero. The output cosets and $`J`$ recover the sum of all ordinary logical frames. Individual ordinary frames never enter a subsequent quantum control decision. [Repeated-round Tanner invariant](tanner_memory.md)

## 6. Rare waits, the peak gate bound and the final channel

On a rare wait store its mask and all surviving Bell bits in an $`O(r)`$-bit packet. For a correctable mask any compatible concatenated normalizer word gives the unique payload frame. The masked linear equations have $`O(r)`$ coordinates and the arbitrary-rank completion circuit uses polynomial time and $`O(r)`$ mutable bits, including for degenerate codes. Its precompiled choices depend only on the code and size. Since the fresh output is already encoded in the same isometry, each later wait adds its own logical Pauli frame modulo scalar phase, regardless of when an earlier packet is solved. [Arbitrary-rank normalizer completion](rail_processing.md#3-decoding-in-a-fixed-measurement-free-circuit)

Use two banks with $`J_0`$ packet slots each, for a fixed integer $`J_0`$. Choose a polynomial epoch length $`W(r)`$. One bank collects new arrivals while the service processes the previous bank. Per arrival, mask the raw packet into the next vacant slot and load it by the fixed linear encoding of the classical store. The bank is zero-initialized, each slot is loaded once, and this selection costs $`O(r)`$ charged gates including all dummy branches. Occupancy, service state and the constant-size sum of resolved frames have counted native-noise protection. The service schedule acts on every slot, including dummies. Retain the service bank's raw packets until it commits the XOR of their solved frames once, then recycle the bank. The unrestricted endpoint completes any uncommitted service bank and its current collection bank. It handles the final noise layer's Bell record there as well.

The serial classical memory lemma stores certified bits and detected erasures in a product of two binary expander codes. The array has $`B=\Theta(\sqrt r)`$ rows and columns. To read a prescribed cell, the circuit repeatedly selects a fresh random row, decodes it, and gathers its certified bit for the requested column. A trial of $`O(B)`$ samples followed by column decoding fails with probability $`e^{-\Omega(B)}`$ while storage remains reliable. Repeating $`B`$ trials gives $`O(r)`$ waits per access. The array and all trial buffers use $`O(r)`$ live sites and at most $`O(r)`$ prescribed gates per gap. Fixed constants make the storage failure per wait and access failure per operation at most $`O(e^{-Hr})`$ for any chosen $`H`$. The row choices use input-independent mixed classical bits in the fixed circuit. [Serial classical memory proof](rail_serial_memory.md)

Expand the arbitrary-rank solver, including its fixed linear maps, into polynomially many elementary Boolean instructions with prespecified scalar operand addresses. Its data-dependent choices use fixed multiplexers. The serial lemma thus implements the solver in polynomially many noisy waits with the same width and peak gate bounds. Choose $`W`$ long enough to service all $`J_0`$ slots on this schedule. Raw packets remain available until commit and the mutable solver tape is reset on reuse. Storage and access failures over each polynomial service window contribute at most $`\mathrm{poly}(r)e^{-Hr}`$. The collection, service and bank boundaries all fit the prescribed budget.

Epoch overflow requires at least $`J_0+1`$ independent rare arrivals in $`W`$ waits and has probability at most $`(W e^{-c_0r})^{J_0+1}`$. Choose $`J_0`$ with $`(J_0+1)c_0\gt A`$ by a fixed margin. The polynomial factor is absorbed by part of this margin. Use $`H\gt A`$ with slack for the service, ordinary records and small control registers. A union bound over at most $`D`$ waits and $`D`$ epochs gives the error bound in Section 1. On all remaining histories the known final correction cancels the sum of ordinary and rare frames exactly, including on a payload entangled with a reference. The erasure masks and dominating record-fault events are input-independent. Their total bad probability bounds half-diamond distance by convexity. Increasing $`r`$ by a fixed constant puts the error within $`\epsilon`$.

The bank operations run alongside the $`O(r)`$ ordinary work every gap. Boolean ANDs on known-basis records can be compiled into a constant number of T slots and fixed Clifford gates, with reset for temporary bits. Only the packed data and jointly dephased records cross a noise layer. The result is a fixed peak charged-gate bound in the stated global-control model. The large block alphabets, offline outer-code selection and free input-independent joint resource are relevant when comparing it with the [finite circuits](rail_benchmark.md).

The finite checks exhaust all 512 masks for a nine-group flag example, exercise cumulative corrections on 9,600 simulated updates, and check certified reads and writes on a small product memory. The asymptotic claims follow from the dimension, tail and scheduling arguments above. [Finite flag and mask checks](../verification/thermal/linear_rail_flags.py) · [Serial-memory and scheduling checks](../verification/thermal/linear_rail_ram.py)
