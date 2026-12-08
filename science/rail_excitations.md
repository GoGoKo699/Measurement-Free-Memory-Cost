# The excitation count for storage under pure damping

How many excitations must cross each noise layer to keep an unknown quantum state recoverable for $`D`$ rounds? Take independent pure amplitude damping with loss probability $`0\lt p\lt 1/2`$, survival $`b=1-p`$, and a $`K`$-dimensional payload with $`K\ge2`$. At every noise entrance the quantum register has exactly $`r`$ excitations in total. Additional noisy classical registers may be correlated with the data and reference, provided those correlations are jointly diagonal in the known record basis. These registers and all scratch count toward physical width. Initial encoding and final recovery follow the [common model](model.md).

Let $`r_{\min}`$ minimize this count over physical widths and arbitrary ideal gap channels. For $`0\lt \epsilon\le\epsilon_0\lt 1/2`$, write $`L=\ln(D/\epsilon)`$ and $`A_p=-\ln(2\sqrt{pb})`$. As $`D/\epsilon`$ tends to infinity, the minimum for half-diamond error at most $`\epsilon`$ satisfies
```math
r_{\min}(D,\epsilon)
 =\frac{L-\tfrac12\ln L+O_{p,\epsilon_0}(1)}{A_p}.
```
The bounded numerator term is uniform in $`K`$ at unrestricted width. At fixed payload, $`O(r)`$ live qubits suffice. The [linear processing theorem](linear_rail_processing.md) achieves that width and excitation precision with at most $`O(r)`$ prescribed T gates in every internal gap.

## Lower bound from complementary losses

Put $`P_r=\Pr[\mathrm{Bin}(r,p)\ge\lceil r/2\rceil]`$. The count of lost excitations has this binomial law independently of the input and earlier loss counts. When at most half the particle labels survive, the symmetric particle representation gives two disjoint receivers with the same marginal. At zero survivors, both can receive the vacuum and copies of the classical records. The repeated-receiver argument in the [pure-damping converses](pure_damping_converses.md) gives
```math
F_e\le K^{-1}+(1-K^{-1})(1-P_r/2)^D.
```
Indeed, a sequence with $`h`$ such rounds admits $`2^h`$ equal receiver marginals after the complete protocol. Bell monogamy bounds its fidelity by $`K^{-1}+(1-K^{-1})2^{-h}`$. Averaging gives the displayed inequality. Half-diamond error at most $`\epsilon`$ requires $`F_e\ge1-\epsilon`$, hence
```math
D P_r\le-2\ln\!\left(1-\frac{\epsilon}{1-1/K}\right)
     = O_{\epsilon_0}(\epsilon).
```

The same conclusion applies to a number-diagonal cap of $`r`$. Read the occupation $`u`$ without disturbing that joint state, append $`r-u`$ isolated excited spectators, and discard them after the wait. Coherent superpositions across different occupations obey a separate [cutoff bound](pure_damping_converses.md).

## An explicit code at unrestricted width

Take odd $`r=2t+1`$, choose a prime power $`Q\ge\max(K,r+1)`$, and choose distinct nonzero $`x_1,\ldots,x_r\in\mathbb F_Q`$. Encode a basis symbol $`z`$ in the uniform superposition of evaluation strings of all polynomials $`f`$ of degree at most $`t`$ with $`f(0)=z`$. Any $`t`$ or fewer evaluations have a distribution independent of $`z`$, since their constraints on the free coefficients have full rank. The other $`t+1`$ or more evaluations distinguish the polynomial, so tracing them out kills off-diagonal terms between distinct polynomials. The erased marginal is independent of the secret, including its reference correlations. This is the exact erasure-correction condition for the quantum polynomial threshold code. [Cleve, Gottesman and Lo, *How to share a quantum secret*](https://arxiv.org/abs/quant-ph/9901025)

A field share occupies one excitation on $`Q`$ physical sites. Loss leaves the vacuum in its group, which flags the erasure. At each gap recover and re-encode on every mask with at most $`t`$ losses. Otherwise replace the payload by $`I/K`$ and re-encode. The recovered channel after $`D`$ waits is identity with weight $`(1-P_r)^D`$ and maximally mixed replacement with the remaining weight. Its half-diamond error is $`(1-K^{-2})[1-(1-P_r)^D]\le D P_r`$.

For either parity, Stirling's inequalities bound the first binomial mass at or above $`r/2`$ above and below by constant multiples of $`r^{-1/2}(2\sqrt{pb})^r`$. Subsequent masses have ratio at most $`p/b\lt 1`$. Thus $`P_r=\Theta_p(e^{-A_pr}/\sqrt r)`$. The necessary and sufficient thresholds on $`DP_r`$ differ only by constant factors. Solving $`A_pr+\tfrac12\ln r=L+O(1)`$ and rounding to odd $`r`$ gives the stated law.

## A fixed alphabet at linear width

Fix a binary field size $`Q=2^m\ge K`$ with $`Q^2\gt b/p`$. Choose a uniformly Clifford-conjugated binary stabilizer code on $`mr`$ qubits with $`m`$ logical qubits, grouped into $`r`$ shares. Use one excitation on $`Q`$ sites for each share. A mask erasing $`\ell`$ shares supports fewer than $`Q^{2\ell}`$ nonidentity Pauli labels. Each lies in the code normalizer with probability
```math
\frac{Q^{r+1}-1}{Q^{2r}-1}\le Q^{1-r}.
```
This follows from transitivity on nonzero Pauli labels and the normalizer size. Counting even harmless stabilizers gives an upper bound $`\min(1,Q^{1+2\ell-r})`$ on the ensemble probability of an uncorrectable mask. For $`r=2t+1`$ and $`\ell=t-d`$, this is at most $`Q^{-2d}`$. The binomial probability of that erasure count is at most $`(b/p)^d`$ times the probability at $`t`$. The latter is $`b/p`$ times the probability at $`t+1`$. Summing the geometric series shows that some fixed code has failure probability at most $`C_{p,K}P_r`$ per wait. The constant changes the required excitation count by only $`O(1)`$.

At $`p=1/8`$, one unknown qubit and half-diamond error $`0.1`$, the finite minimum for one million waits is exactly **32 quantum excitations**. [Finite lower bound, circuit and verifier](rail_benchmark.md)

The [processing proof](linear_rail_processing.md) obtains all three bounds simultaneously by accumulating the ordinary Pauli corrections and servicing rare erasure masks over later gaps. The [local repair converse](rail_repair_locality.md) shows why uniformly bounded exact repair neighborhoods would incur a penalty in the leading excitation coefficient.
