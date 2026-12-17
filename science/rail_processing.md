# Processing cost at the rail excitation limit

One excitation in a group of $`q`$ physical qubits stores a $`q`$-dimensional share in its position. Independent pure amplitude damping loses that share with probability $`p`$, leaving the distinguishable vacuum. The controller can compute the erasure flag from the rail occupancy. For fixed $`0\lt p<1/2`$, a fixed $`K=2^{k_0}`$-dimensional payload with $`k_0\ge1`$, and half-diamond error $`0<\epsilon\le\epsilon_0<1/2`$, put

```math
 L=\ln(D/\epsilon),\qquad b=1-p,\qquad
 A=-\ln(2\sqrt{pb})=\mathrm{KL}(1/2\Vert p).
```

The [linear processing theorem](linear_rail_processing.md) attains the [sharp fixed excitation count](rail_excitations.md) with linear width and a linear T gate budget in **every internal gap**. For all sufficiently large $`r`$ it achieves

```math
r=\frac{L-\tfrac12\ln L+O(1)}{A},\qquad
n=O(r),\qquad \max_{1\le j\lt D}m_{T,j}=O(r)\quad(D\ge2).
```

At linear width the [rail converse](pure_damping_converses.md#5-optimal-gate-order-at-logarithmic-rail-width) gives $`\Omega(Dr)`$ total gates for fixed error and long lifetimes. The linear schedule reaches that order by spreading the work on rare masks over later waits. Its [arbitrary-rank completion circuit](#3-decoding-in-a-fixed-measurement-free-circuit) below recovers the logical Pauli on correctable masks from partial Bell data using $`O(r)`$ work bits.

Sections 1–4 derive the solver in a blockwise decoder with $`O(r\log^2 r)`$ gates per gap by elementary elimination. Other choices include [linear processing with fixed excitation slack](#5-linear-processing-with-fixed-excitation-slack), [direct decoders and a wide archive](#6-direct-decoders-and-a-wide-archive), and [batching](#7-batching-the-syndrome-archive). The [local repair obstruction](rail_repair_locality.md) explains a limitation of bounded repair neighborhoods.

Width $`n`$ includes all live quantum and classical sites, including work registers and records protected across waits. Exactly one quantum excitation occupies each of the $`r`$ prescribed groups at a noise entrance. Extra persistent records must be jointly classical there and undergo the native noise. Ideal global Cliffords and fixed input-independent replacement states are available. The first encoding and final decoding are unrestricted. Every interior T or T-dagger slot counts even on a dummy branch. A Bell readout below is a fixed Clifford change of basis followed by copying and dephasing into counted registers. These conventions allow the same circuit on every trial. [Storage model](model.md) · [Thermal noise model](thermal_model.md) · [Finite rail benchmark](rail_benchmark.md)

## 1. A code with logarithmic inner blocks

The aim is a code with two distinct guarantees. Its ordinary decoder should need extra work with probability at most $`e^{-cr}`$ for some $`c>0`$. Its *intrinsic* erasure failure probability must be $`O(e^{-Ar}/\sqrt r)`$. Only the second exponent fixes the excitation count. We can afford a slower exact decoder on the rare masks where ordinary decoding stops.

Write $`\lambda=\tfrac12\ln(b/p)`$. Fix a binary power $`q=2^m`$ with $`\theta=\ln q>\lambda`$. Choose constants

```math
 \lambda<\gamma<\theta,\qquad
 \frac{\ln\cosh\gamma}{\gamma}\lt R<\tanh\lambda=1-2p .
```

Indeed $`\ln\cosh\lambda=\int_0^\lambda\tanh u\,du<\lambda\tanh\lambda`$, so $`\gamma`$ may be chosen sufficiently close to $`\lambda`$. For large $`r`$, take the largest odd $`B\le r/(C\ln r)`$ and write $`B=2t+1`$. Use inner lengths $`\ell_i\in\{\ell,\ell+1\}`$ summing to $`r`$, where $`\ell=\lfloor r/B\rfloor=C\ln r+O(1)`$. Each block encodes $`k=\lfloor R\ell\rfloor`$ $`q`$-level systems into $`\ell_i`$ such systems. Conjugate a fixed embedding by an independently chosen uniform binary Clifford on the $`m\ell_i`$ physical qubits. A constant-size $`q`$-rail group carries each physical share. These lengths use precisely the requested integer $`r`$.

An inner block's $`k`$ logical symbols form one outer symbol over $`\mathbb F_Q`$, $`Q=q^k`$. Take $`C`$ large enough that $`Q\ge2B+2`$. The outer polynomial threshold code evaluates degree-at-most-$`t`$ polynomials at $`B`$ distinct nonzero points. Its logical label is the constant term, and the other coefficients are coherently uniform. Restrict this field register to the payload by initializing all but $`k_0`$ binary factors to zero. The allowed computational labels form a binary subspace $`V\subseteq\mathbb F_Q`$ of size $`K`$. Any $`t+1`$ full outer shares suffice for ordinary recovery. [Cleve, Gottesman and Lo, *How to share a quantum secret*](https://arxiv.org/abs/quant-ph/9901025)

## 2. Counting globally uncorrectable masks

A stabilizer erasure mask is uncorrectable exactly when its erased coordinates support a Pauli acting nontrivially on the logical payload. Fix a mask $`E`$ with $`e_i`$ erasures in block $`i`$, and put $`S_i=2e_i-\ell_i`$, $`S=\sum_iS_i`$. In an inner block, the coset for a prescribed nonidentity outer Pauli has $`q^{\ell_i-k}`$ representatives, each nonidentity. Clifford transitivity sends each to a uniform nonidentity Pauli. The mean number supported in the erased coordinates is at most

```math
 q^{\ell_i-k}\frac{q^{2e_i}-1}{q^{2\ell_i}-1}
 \le u_i,\qquad u_i=d_i q^{S_i}/Q,\qquad d_i=(1-q^{-2\ell_i})^{-1}.
```

The identity coset also contains the zero Pauli, giving the bound $`1+u_i`$. The count allows degeneracies inside $`E`$.

For the full outer code the normalizer word is a pair of evaluations $`f,g`$ of degree at most $`t`$, up to fixed nonzero multipliers on the phase coordinates. Its logical shift and phase are $`f(0),g(0)`$. For example, if $`w_i`$ are the weights interpolating at zero from all $`B`$ points, the phase words $`w_i g(\alpha_i)`$ annihilate every evaluation of a zero-constant polynomial $`h`$ under the trace pairing because $`hg`$ has degree at most $`2t`$ and constant zero. Their dimension exhausts that annihilator. Pairing with a constant gives $`g(0)`$.

After restricting the payload, the extra logical $`Z`$ checks require $`f(0)\in V`$. There are at most $`KQ`$ possible constant-term pairs. A word that acts nontrivially on the payload has at least one nonzero polynomial, so its two coordinates vanish jointly in at most $`t`$ positions. Prescribe $`z\le t`$ joint zeros. Once the constant terms are fixed, interpolation at those $`z`$ points and at zero leaves $`Q^{2(t-z)}`$ pairs. Thus at most $`KQ^{B-2z}`$ relevant words have those prescribed zeros. This fixed-$`K`$ accounting matters because $`Q`$ grows.

Every nontrivial logical Pauli of the concatenated code induces such an outer word after quotienting out the inner stabilizers. Sum the expected supported representatives by the **exact** joint zero set $`Z`$, upper bound its size by the prescribed-zero estimate, and use independence across blocks. Enlarging the sum to all subsets gives

```math
 \begin{aligned}
 \Pr_{\rm code}(E\text{ uncorrectable})
 &\le \min\!\left(1,\ K\sum_{Z\subseteq[B]}Q^{B-2|Z|}
       \prod_{i\notin Z}u_i\prod_{i\in Z}(1+u_i)\right)\\ &\le \min\!\left(1,\ K\prod_i d_i
       \prod_i\big[(1+Q^{-2})q^{S_i}+Q^{-1}\big]\right).
 \end{aligned}
```

Here $`\prod_i d_i=O(1)`$ upon increasing $`C`$. The expectation uses transitivity for individual Paulis, and requires independence only between distinct blocks.

### Changing to fair erasure flags

The physical probability of a mask equals its probability under independent fair bits times $`e^{-Ar-\lambda S}`$. For $`S\ge0`$ bound the conditional failure by one. For $`S<0`$ take the power $`\alpha=\gamma/\theta\in(0,1)`$ of the second argument of the minimum. Apart from a constant and $`e^{-Ar}`$, the resulting integrand is bounded by

```math
 {\bf1}_{S<0}\,e^{(\gamma-\lambda)S}\prod_i L_i,\qquad
 L_i=(1+Q^{-2}+q^{-k-S_i})^\alpha\ge1 .
```

The $`L_i`$ are independent under the fair law. Subadditivity of the fractional power gives

```math
 \mathbb E_{\rm fair}L_i
 \le(1+Q^{-2})^\alpha+e^{-\gamma k}(\cosh\gamma)^{\ell_i}
 \le1+e^{-\Omega(\ell)} .
```

The last bound uses $`\gamma R>\ln\cosh\gamma`$. Choose $`C`$ so large that $`\mathbb E(\prod_i L_i-1)=O(r^{-1/2})`$. On $`S<0`$, the factor $`e^{(\gamma-\lambda)S}`$ is at most one, so this controls the excess over the integrand with all $`L_i=1`$. The fair sum $`S`$ has maximum point mass $`O(r^{-1/2})`$. Summing the geometric weights on either half-lattice gives $`\mathbb E[{\bf1}_{S\ge0}e^{-\lambda S}]+\mathbb E[{\bf1}_{S<0}e^{(\gamma-\lambda)S}]=O(r^{-1/2})`$. We have proved

```math
 \mathbb E_{\rm code}\Pr_p(E\text{ globally uncorrectable})
 \le C_{p,K}e^{-Ar}/\sqrt r .
```

### Choosing one code for both decoders

A local mask qualifies for ordinary decoding if it determines all the inner logical Pauli labels. Summing over even the harmless nonzero elements of the inner normalizer bounds the ensemble probability of failure on $`e_i`$ erased positions by $`\min(1,C' q^{2e_i-\ell_i+k})`$. Choose $`p<\tau<(1-R)/2`$. The binomial probability of $`e_i>\tau\ell_i`$ and the bound below that threshold both decay exponentially in $`\ell`$. The mean physical failure probability per block is at most $`e^{-c_1\ell}`$ for some fixed $`c_1>0`$.

Markov's inequality and a union bound give probability at most $`B e^{-c_1\ell/2}<1/4`$ that any selected inner code fails more often than $`e^{-c_1\ell/2}`$, for sufficiently large $`C`$. The global estimate exceeds four times its mean with probability at most $`1/4`$. Hence one fixed code has both properties. All selection criteria are finite and can be checked offline. For this choice, inner failures are independent between blocks under physical loss. The probability that ordinary decoding obtains fewer than $`t+1`$ complete symbols is at most

```math
 2^B\big(e^{-c_1\ell/2}\big)^{(B+1)/2}=e^{-\Omega(r)} .
```

The arrival of a packet for deferred decoding depends only on the mask. Such arrivals are independent across waits.

## 3. Decoding in a fixed measurement-free circuit

Let $`V_{\rm enc}`$ be the concatenated restricted isometry. The fixed teleportation resource has the **complex-conjugate encoded half** and a fresh logical output. This convention accommodates the complex inner Cliffords. On a full binary Bell readout the output Kraus map is proportional to $`V_{\rm enc}^\dagger P V_{\rm enc}`$, up to the fixed Pauli transpose convention. It vanishes off the normalizer and otherwise applies its logical quotient as a Pauli correction. Each such outcome has probability independent of the logical input. Tracing an erased share and omitting its Bell result gives the marginal of this full readout. A correctable mask determines a unique logical correction even when several physical words complete its observed bits. This is valid with a reference entangled to the input.

**Ordinary path.** Unpack the constant-size incoming groups and retain Bell bits from occupied positions. In each block form the linear equations for a compatible inner normalizer word. A particular solution gives a representative. All representatives give the same outer symbol exactly when their differences lie in the kernel of the logical label map. Stacking the label rows under the completion matrix and comparing the two ranks tests this containment. Include both Pauli coordinates under the inner symplectic transformation. A fixed binary elimination circuit on matrices of side $`O(\ell)`$ costs $`O(\ell^3)`$ ANDs. At a pivot step, select the first live pivot by a fixed scan, form its row by one-hot selection, then conditionally eliminate on the other rows. The $`O(\ell^2)`$ temporary bits are reusable. All $`B`$ inner blocks together cost $`O(r\log^2r)`$ ANDs.

With at least $`t+1`$ complete symbols, interpolate both outer labels at zero. For the surviving set $`U`$, form $`P_U(X)=\prod_{i\in U}(X-\alpha_i)`$ by a balanced product tree, taking a factor one at absent positions. The weight at a present $`i`$ is $`P_U(0)/[-\alpha_i P_U'(\alpha_i)]`$. Mask absent positions and define inversion at zero as zero. Derivatives and fixed-point evaluations are binary linear. At a degree-$`d`$ tree node, fixed evaluation, $`O(d+1)`$ variable pointwise products and fixed interpolation multiply the children. There are enough fixed points since $`Q\ge2B+2`$. The tree takes $`O(B\log B)`$ field products and pointwise powering for all inverses adds $`O(B\log Q)`$. Schoolbook field multiplication gives $`O(r\log^2 r)`$ binary ANDs in total because $`\log Q=\Theta(\log r)`$ and $`B=\Theta(r/\log r)`$. Release a tree level after using it. $`O(B)`$ field words and all local scratch fit in $`O(r)`$ bits. Apply the known logical Pauli by Clifford gates, re-encode and repack before the next wait.

**Deferred path.** When the complete-symbol test fails, save the $`O(r)`$ mask and surviving Bell bits in one packet and re-encode the fresh logical output. A correctable packet has applied a definite logical Pauli even if its value has not yet been computed. Later teleportations contribute additional logical Paulis. Their binary labels add modulo two, with only an irrelevant overall phase. Thus a later solution can update a running Pauli correction. No future choice of physical erasure flags or quantum encoding depends on when this packet finishes.

**Arbitrary-rank completion.** The compatible full Bell word is linear in unknown normalizer coefficients. Write $`Mx=y`$ after masking its fixed generator to the observed coordinates. Its dimensions are $`O(r)`$. An arbitrary completion suffices on correctable masks, including degenerate ones. Here is a fixed polynomial-time fallback requiring only $`O(r)`$ work bits. For every candidate rank $`\rho`$ from one to the dimension, try hardwired binary column embeddings $`U`$ with $`\rho`$ columns and row projections $`J`$ with $`\rho`$ rows. At the true rank, a uniform $`U`$ makes $`MU`$ span the image with probability at least $`\prod_{j\ge1}(1-2^{-j})>0`$. Conditioned on this property, $`B_0=JMU`$ is a uniform square matrix for uniform independent $`J`$.

For a fixed nonzero probe $`v`$, its first $`\rho`$ Krylov vectors for $`B_0`$ are a basis with probability $`\prod_{j=1}^{\rho-1}(1-2^{-j})`$. Reveal images of successive independent inputs to see this. Conditional on cyclicity, its final image is uniform, so the monic characteristic polynomial $`\chi`$ is uniform. For an independent uniform row probe $`w`$, the numerator of $`w(XI-B_0)^{-1}v`$ is uniform among polynomials of degree below the matrix size because the first $`\rho`$ scalar moments are independent bits and determine the numerator coefficients by a triangular system given $`\chi`$. With probability bounded below, $`\chi(0)=1`$ and this numerator is coprime to $`\chi`$. The first event has probability $`1/2`$, and a union bound over common monic irreducibles other than $`X`$ costs at most $`\sum_{f\ne X}4^{-\deg f}\le\ln 2-1/4<1/2`$.

Use $`2\rho`$ moments and Berlekamp–Massey to find the recurrence, test its degree and constant coefficient, and evaluate $`(\chi(X)-1)/X`$ at $`B_0`$ on $`Jy`$ by Horner's rule. On the stated event this gives $`z=B_0^{-1}Jy`$. Always check $`MU z=y`$ on the original equations, and accept zero directly for a zero right-hand side. Fixed linear multiplications use CNOTs. Masking costs $`O(r)`$ ANDs per matrix-vector call. A binary recurrence update costs $`O(r)`$ ANDs and bits by storing the auxiliary polynomial already shifted, multiplexing it with the old connection polynomial, and shifting only one position. A trial therefore costs $`O(r^2)`$ ANDs, $`O(r)`$ width. The success event is mask-only and works for every consistent right-hand side. Taking $`O(r)`$ independent trial slots per candidate rank and union bounding over $`2^r`$ masks fixes a finite list that always finds a verified solution. This gives $`O(r^4)`$ charged gates and linear space per rare packet. [Wiedemann, *Solving sparse linear equations over finite fields*](https://doi.org/10.1109/TIT.1986.1057137)

**Scheduled service and noisy records.** Use epochs of $`W=\lceil r^4\rceil`$ waits. Collect up to a fixed $`J_0`$ packets per epoch in arrival order while processing the previous epoch's $`J_0`$ slots. Empty slots carry dummy data. Two such banks suffice. Each service tick prescribes $`O(J_0)`$ charged solver operations, with the intervening fixed linear maps, and $`O(r)`$ operations suffice to select and copy an arrival. With arrival probability at most $`e^{-cr}`$, overflow in an epoch costs at most $`(W e^{-cr})^{J_0+1}`$. Pick $`(J_0+1)c>A`$ with fixed slack. The union over at most $`D`$ epochs costs $`O(\epsilon)`$ at the stated $`r`$. The unrestricted final receiver finishes the last two partial banks.

Store all pending packets, service state and the running correction in $`O(r)`$ noisy classical sites. A concrete implementation encodes them as a classical computational-basis coset of a positive-rate binary CSS Tanner code of length $`N=\Theta(r)`$. A fixed odd repetition of each bit reduces its fresh majority-error probability below half the Tanner update's fresh-error threshold. Native losses on an arbitrary actual bit string are bounded by independent Bernoulli faults by also sampling hypothetical losses at zero bits. Overweight fresh faults have probability $`e^{-\Omega(N)}`$ per wait. The fixed Tanner update maintains its residual invariant on every other history. A clean read uses $`O(\log N)`$ additional noiseless updates to contract the integer residual modulo stabilizers to zero, then a fixed linear logical readout. Full reads and rewrites each tick take $`O(r\log r)`$ charged operations. Enlarge the constant in $`N`$ to assign the whole archive an $`O(\epsilon)`$ failure budget. The records are dephased and their physical sites count in the width. [Fixed Tanner update and repeated-round invariant](tanner_memory.md)

Globally uncorrectable masks cost at most $`D C_{p,K} e^{-Ar}/\sqrt r`$. A constant increase of $`r`$ accommodates the global, record and overflow bounds within the target $`\epsilon`$. On every remaining history the final frame correction is exact, including correlations with a reference. This proves the claimed half-diamond bound with elementary $`O((D-1)r\log^2r)`$ processing.

## 4. Improving the logarithmic factor

For each block one can replace binary elimination by rank-revealing PLUQ, which factors the masked matrix into permutations and triangular factors. The same method computes the two ranks and a particular solution used above. Dumas, Pernet and Sultan's recursion factors four rectangular children fitting inside half-side quadrants. Outside the recursive calls it uses a bounded number of permutations, triangular solves and matrix products. [Dumas, Pernet and Sultan, *Simultaneous computation of the row and column rank profiles*](https://arxiv.org/abs/1301.4438)

The charged model requires a fixed Boolean schedule even for rank-deficient inputs. Pad the top matrix to a power of two, each child to its prescribed half-side, and reserve all four child slots including empty ones. Track live indices. Implement data-dependent row or column orders by a fixed sorting network on tagged rows or columns. At side $`a`$ a comparator acts on $`O(\log a)`$ tag bits and uses $`O(a)`$ ANDs to swap attached entries. Stable compaction, padding and permutations cost $`O(a^2\mathrm{polylog} a)`$. Insert identity padding for invertible triangular subproblems. A triangular inverse uses two half inversions and matrix products. Thus a square matrix-product circuit of cost $`O(a^\nu)`$, for fixed $`\nu>2`$, gives $`T(a)\le4T(a/2)+O(a^\nu)`$ for the whole fixed rank solver, hence $`O(a^\nu)`$. Binary addition is XOR and multiplication is AND. Even retaining every temporary of one call fits $`O(r)`$, since $`a=O(\log r)`$. One may take any fixed $`\nu=\omega_2+\delta`$, $`\delta>0`$, or the explicit seven-product exponent $`\nu=\log_2 7`$. [Strassen, *Gaussian Elimination is not Optimal*](https://doi.org/10.1007/BF02165411)

The outer field arithmetic must improve as well. Two binary polynomials of length $`s=\log_2 Q`$ admit $`O_\xi(s^{1+\xi})`$ ANDs for any fixed $`\xi>0`$. Choose a fixed splitting number $`a`$ with $`\log_a(2a-1)<1+\xi`$. Work over a fixed binary extension containing at least $`2a-1`$ evaluation points. Split each input into $`a`$ consecutive blocks and evaluate in the block variable at those points. Recursively multiply the $`2a-1`$ pairs and interpolate. Fixed linear transformations implement the evaluations, coefficient extractions and final reduction modulo the field polynomial. The leaf multiplications have constant size. One smaller multiplication's scratch can be reused. Consequently the outer stage costs $`O(r(\log r)^{1+\xi})`$ ANDs. Take $`0<\xi<\nu-2`$, so the inner cost $`O(B\ell^\nu)=O(r(\log r)^{\nu-1})`$ then dominates. For $`\nu=\log_2 7`$, three-product Karatsuba field multiplication already suffices because $`\log_2 3<\log_2 7-1`$.

Write $`\omega_2`$ for the arithmetic matrix-multiplication exponent over $`\mathbb F_2`$. For any fixed $`\delta>0`$ this blockwise decoder uses

```math
n=O(r),\qquad
m_T=O_{p,K,\epsilon_0,\delta}\big((D-1)r(\log r)^{\omega_2-1+\delta}\big).
```

The seven-product choice gives exponent $`\log_2 7-1<1.808`$ on $`\log r`$.

## 5. Linear processing with fixed excitation slack

For every fixed $`\eta>0`$ another family achieves

```math
 r\le(1+\eta)L/A+O(1),\qquad
 n=O_{p,K,\eta}(r),\qquad
 m_T=O_{p,K,\eta}((D-1)r).
```

Choose $`p<\tau<1/2`$ so that $`\mathrm{KL}(\tau\Vert p)>A/(1+\eta)`$ and take $`r=\lceil L/\mathrm{KL}(\tau\Vert p)\rceil`$. Select an available Tanner length $`cr\le N\le r`$ using the bounded ratio between consecutive lengths. This memory has a fixed $`O(N)`$-gate update and tolerates fresh Pauli support at most $`uN`$ every round with one final exact recovery. Pad the $`r-N`$ unused logical positions. [Tanner memory and length selection](tanner_memory.md) · [Gu et al., *Single-shot decoding of good quantum LDPC codes*](https://arxiv.org/abs/2306.12470)

Protect each of the $`r`$ positions with a constant odd-length $`d`$ polynomial threshold code, using a fixed binary field of size $`Q>d`$. Independently permute the $`r`$ shares of each share index $`a=1,\ldots,d`$. A physical group receives $`d`$ shares and stores all of them in a single excitation on $`Q^d`$ rails. Multiple edges from a single position carry distinct shares.

Fix a set $`E`$ of $`\lfloor\tau r\rfloor`$ erased groups and a set $`U`$ of $`s=\lceil\nu r\rceil`$ positions with $`\nu\lt cu`$. In one permutation the number $`X`$ sent from $`U`$ into $`E`$ has $`\mathbb E z^X\le(1+\tau(z-1))^s`$ for $`z\ge1`$, by sampling without replacement. The probability the $`d`$ permutations route at least half the $`ds`$ shares into $`E`$ is at most $`\exp[-ds\,\mathrm{KL}(1/2\Vert\tau)]`$. Choosing $`d\nu\,\mathrm{KL}(1/2\Vert\tau)>\ln4`$ covers the at most $`4^r`$ choices of the two sets. There is fixed wiring for which every loss set of size at most $`\tau r`$ leaves fewer than $`s`$ failed position decoders.

Return the original qubit on a surviving majority and $`I/2`$ on each failed position. On any fixed mask these are local identity and replacement maps, also on entangled inputs. The latter are mixtures of Paulis on the failed positions, so their support is below $`uN`$. The Tanner invariant applies independently of previous residuals. A union bound over the $`D`$ binomial loss counts costs at most $`D e^{-r\,\mathrm{KL}(\tau\Vert p)}\le\epsilon`$. The alphabet and local processing are constant for fixed $`p,\eta`$, although the width constant $`Q^d`$ can be large. This share distribution uses the distance-amplification idea, with the exact majority rule and fixed Tanner update above. [Bergamaschi, Golowich and Gunn, *Approaching the Quantum Singleton Bound with Approximate Error Correction*](https://arxiv.org/abs/2212.09935)

In particular, the infimum of achievable leading coefficients $`r/L`$ at $`O(L)`$ width and $`O(DL)`$ gates is $`1/A`$. The construction permits different constants and circuits for different $`\eta`$. For example, $`p=1/8,\tau=0.49`$ gives $`1/\mathrm{KL}(\tau\Vert p)\simeq2.53755`$ against $`1/A\simeq2.41932`$.

## 6. Direct decoders and a wide archive

**A finite polynomial-code circuit.** For odd $`r=2t+1`$, take a field $`Q=2^m>r`$ and let $`g=\lceil\log_2(r+1)\rceil`$. Unpack the group occupancies and addresses, Bell-read against an encoded resource, and interpolate both logical corrections over the surviving points, as in Sections 2 and 3. If fewer than $`t+1`$ survive, return a maximally mixed payload. A direct implementation costs at most

```math
 2r(Q-1)+r(r-1)m+r(2m^2+m)+(r+1)g+m
```

Toffoli gates per internal gap. The two address-tree passes use one clean-target AND per internal node per pass. Compute the right child as parent AND address digit, then XOR it into the parent to leave the left child. At the last level the leaves are the occupied rail or all zero for the vacuum. Leaf parities clear the address. For each index $`i`$, conditionally multiply an accumulator by each fixed $`(1-\alpha_i/\alpha_j)^{-1}`$ when $`j\ne i`$ is present. A masked fixed multiplication costs $`m`$ ANDs. Mask the resulting weight with the occupancy of $`i`$, then multiply both Bell labels by it using at most $`2m^2`$ ANDs. Rescaling a phase label by its fixed multiplier is linear. A running count and fixed comparison contribute at most $`(r+1)g`$, and $`m`$ controlled swaps implement the failure replacement. Seven T slots suffice for each unrestricted Toffoli. The bound gives 13,278 Toffolis or 92,946 T slots per gap for $`r=33,Q=64`$. At $`p=1/8,D=10^6`$ this circuit has half-diamond error $`0.0506480124428`$ to the displayed precision. Direct teleportation into an already packed code state lowers the 33-excitation bound to 44,779 T slots. [Finite circuits and error accounting](rail_benchmark.md)

For $`Q=O(r)`$, the direct formula is $`O(r^2\log r)`$. The product-tree decoder of Section 3 uses $`O(r\log r)`$ field products with schoolbook bit cost $`O(\log^2 r)`$ per product. At these parameters the two unary tree passes dominate, giving $`O(r^2)`$ charged gates at $`O(r^2)`$ width. Enough fixed evaluation points can be supplied by a constant-degree extension for tree products if necessary.

**A direct fixed-alphabet decoder.** A simpler random stabilizer code on constant-size shares also attains the sharp loss tail. The fixed-alphabet estimate in the excitation proof bounds even masks supporting a nonidentity normalizer label, allowing us to treat degeneracy as failure for this particular code. Replace erased binary coordinates by maximally mixed inputs. This equals a mixture of Pauli errors supported on the erased coordinates, including on entangled inputs. For syndrome map $`H`$ and the diagonal selector $`D_E`$ on erased Pauli coordinates, solve the equations $`(H D_E x,(I-D_E)x)=(s,0)`$. On the good masks this map has full column rank. The solver in Section 3 therefore knows the candidate rank, and $`O(r)`$ precompiled trials of $`O(r^2)`$ ANDs suffice. This yields $`O(r)`$ width and $`O((D-1)r^3)`$ T gates. The concatenated decoder above improves the gate bound at the same asymptotic width and excitation precision. [Fixed-alphabet count](rail_excitations.md)

For a short description of such codes, one may identify all $`q`$-ary Pauli labels with $`\mathbb F_{q^r}^2`$ in trace-dual bases. A uniformly chosen determinant-one matrix on this pair is symplectic for the binary trace pairing and transitive on nonzero labels. Applied to a code encoding one $`q`$-level system, it gives a normalizer probability $`(q^{r+1}-1)/(q^{2r}-1)`$ for every fixed nonidentity Pauli, hence the same first-moment argument. A fixed $`q\ge K`$ accommodates the payload. The matrix requires only $`O(r)`$ $`q`$-ary symbols to specify. At a finite slope one can write the stabilizer as $`\{(x,\alpha x):\mathrm{Tr}_{q^r/q}(\beta x)=0\}`$, $`\beta\ne0`$. Its normalizer condition is $`v-\alpha u\in\mathbb F_q\beta`$. A short code description alone does not give a linear-gate decoder for the masked equations.

**Deferring all syndrome processing.** Unpack the groups each round, extract an absolute stabilizer syndrome into a dephased record, save the erasure mask and repack. Erased inputs can be replaced by fixed binary zeros. Any such fresh channel has a Kraus expansion in Paulis on the erased set. Given a known previous frame, each new incremental syndrome selects Pauli components in a single stabilizer coset on a correctable mask. Its value is the XOR of the new and previous absolute syndromes. Conditioned on the records, the state remains the original codeword in a computable physical Pauli frame. The unrestricted endpoint can solve all frames. This is a distinct implementation of deferred recovery from the logical Bell packets of Section 3. [Deferred syndrome recovery](cold_archive.md#2-native-data-noise-and-deferred-pauli-recovery)

Each of the $`D-1`$ archived words has $`d=O(r)`$ bits. Use the [binary code for history words](thermal_inner_codes.md#36-protecting-each-history-word-with-a-binary-code) with archive error budget $`\epsilon/2`$. Since $`\ln(2D/\epsilon)=O(r)`$, each word needs only $`O(r)`$ coded bits, each on $`O_p(\ln(2D))`$ noisy wires. The records never control the data, so a decoding failure probability at most $`\epsilon/2`$ contributes at most that much half-diamond error. Increasing $`r`$ by $`O(1)`$ covers the remaining erasure budget. The resulting width is $`O_{p,K}(Dr\ln(2D))`$, with $`O((D-1)r)`$ T gates for constant-size rail conversion.

For $`1/5\lt p\lt1/2`$, binary shares suffice for every fixed payload $`K=2^{k_0}`$. Use a random binary $`[[r,k_0]]`$ code. A given nonzero Pauli lies in its normalizer with probability $`(2^{r+k_0}-1)/(4^r-1)\le K2^{-r}`$. On a mask of $`\ell`$ erasures the failure probability over codes is at most $`\min(1,K\,2^{2\ell-r})`$ by a union bound. For $`\ell\le r/2`$, stepping down one erasure multiplies the binomial mass times $`K\,2^{2\ell-r}`$ by at most $`b/(4p)\lt1`$. The geometric sum and the upper binomial tail thus give the same sharp order $`O_{p,K}(e^{-Ar}/\sqrt r)`$ for some fixed code. Two-site dual-rail conversion and vacuum identification are affine on the two allowed one-particle words and the vacuum. CNOTs and NOTs then suffice throughout storage, permitting zero internal T gates at that much larger width. [Native cold-bit circuit](cold_archive.md#3-a-stationary-deterministic-classical-record)

## 7. Batching the syndrome archive

There is also a fixed-width tradeoff for the direct constant-alphabet syndrome method. For each $`1\le h\le\min(r,D)`$, batching $`h`$ packets gives

```math
 n=O(hr),\qquad m_T=O\big(D r^2(1+r/h)\big)
```

at the same sharp excitation precision. Store each mask and incremental syndrome, the most recent absolute syndrome, and an accumulated physical Pauli correction. The $`O(r)`$-bit messages use the positive-rate classical protection described in Section 3. Ordinary maintenance costs $`O(r)`$ per message per wait and a complete clean read costs $`O(r\log r)`$. Increasing the constant in the record length covers the $`O(Dh)`$ maintenance events since $`\ln(Dh/\epsilon)=O(r)`$.

At the batch boundary prescribe $`J_1=\lceil C_1(h+r)\rceil`$ independent precompiled solver trials. Each trial acts on the first unfinished packet and uses its mask to test cyclicity and a full invertible recurrence, then verifies its candidate. A fixed conditional shift advances the bank upon success. The remaining slots run on dummy inputs once the batch empties. On a full-rank packet the probability over the next precompiled trial's choice of mask-only success is at least an absolute constant, irrespective of earlier trials. The probability of fewer than $`h`$ successful trials is $`e^{-\Omega(C_1(h+r))}`$ by binomial domination, counting dummy trials as successes. Averaging over the offline choices fixes a schedule with total batch-failure probability within budget. The final incomplete batch may be handled at the unrestricted endpoint.

A trial costs $`O(r^2)`$, including the conditional movement of $`O(hr)`$ packet bits since $`h\le r`$. There are at most $`D/h`$ charged full batches. Across all waits maintenance costs $`O(Dhr)`$, with $`O(Dr\log r)`$ for complete reads and rewrites of the running state. This proves the displayed tradeoff. For example $`h\asymp\sqrt r`$ gives $`O(r^{3/2})`$ width and $`O(Dr^{5/2})`$ gates when $`D\ge\sqrt r`$. The nearly linear circuit of Sections 1–4 instead pays to store difficult packets only when its ordinary decoder encounters them.

## 8. Scope and finite checks

The sharp global estimate uses all partial inner information on a deferred mask. Simply replacing every incompletely decoded inner block by an erasure proves the ordinary-path probability $`e^{-\Omega(r)}`$ with an exponent that can differ from $`A`$. Conversely the intrinsic estimate alone gives no processing bound. The fixed queue and the two estimates apply to the same deterministic code and account for every trial. The codes are nonuniform in $`r`$, as are the precompiled solver lists. Theorems here charge circuit gates and live width, and place no efficiency requirement on finding those lists offline.

For three outer shares over the four-element field, a fixed one-qubit payload and three seeded binary four-qubit inner codes, the ordinary decoder recovers 222 of the 4,096 erasure masks. Global recovery adds 1,168 masks on which too few entire inner shares were available. The remaining 2,706 are uncorrectable. A separate exact rational calculation compares the ensemble mean of harmful representatives with the product bound on all 125 block erasure-count profiles, using all 96 outer words acting nontrivially on the payload. These finite checks test the completion and counting conventions. The asymptotic result follows from the fair-mask proof in Section 2. [Reproduce the mask checks](../verification/thermal/rail_masks.py) · [Expected results](../verification/thermal/expected/rail_masks_results.json) · [Million-round benchmark](rail_benchmark.md)
