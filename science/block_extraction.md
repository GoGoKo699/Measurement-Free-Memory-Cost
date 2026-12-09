# Reliability of individual storage intervals

A memory that preserves one qubit for a long time must contain intervals that can transmit a freshly encoded qubit with high accuracy. The estimate applies to any sequence of finite-dimensional quantum channels. Each interval includes every register carrying information across its boundaries.

## Block extraction

Suppose the full memory has squared Bell fidelity $`F>1/2`$. Select any disjoint chronological intervals and keep each physical interval channel $`M_j`$ fixed. Let $`e_j`$ be the minimum Bell infidelity over isometries from one qubit into its input and arbitrary decoding channels on its output. Let $`d_j`$ be the corresponding minimum half-diamond distance to qubit identity. Then

```math
 2F-1\le\prod_j(1-e_j/6),\qquad
 \sum_j e_j\le -6\ln(2F-1),\qquad
 \sum_j d_j\le -12\ln(2F-1).
```

Each interval has its own optimized endpoints. Connecting two such choices in an implementation requires accounting for the intervening physical operations.

**Proof.** For a pure state of a qubit reference $`R`$ and a receiver, set $`C=2\sqrt{\det\rho_R}`$. For a mixed state take the minimum ensemble average, and extend homogeneously to subnormalized states. Receiver-side channels cannot increase $`C`$. On a pure input this follows by concavity of the square root of the determinant on positive two-by-two matrices and averaging the conditional reference states. The convex roof extends the argument to mixed inputs. A reference-side filter $`A`$ multiplies $`C`$ by $`|\det A|`$. The pure-state formula proves this identity, invertible filters put mixed-state ensembles in bijection, and a singular filter leaves a separable state.

Fix an input isometry $`V`$ and write $`J`$ for the result of sending half a normalized Bell pair through $`M_j V`$. Put $`\eta=1-C(J)`$ and purify $`J`$ on $`RBE`$, with receiver $`B`$ and environment marginal $`\tau`$. Every rank-one measurement of $`E`$ gives a pure ensemble of $`J`$ with probabilities $`p_a`$ and reference Bloch vectors $`r_a`$. Therefore

```math
 1-\eta\le\sum_a p_a\sqrt{1-|r_a|^2}
 \le 1-\tfrac12\sum_a p_a|r_a|^2.
```

For each Pauli axis $`i`$ define $`\Delta_i=\operatorname{Tr}_R[(\sigma_i\otimes I)\rho_{RE}]`$ and solve $`(\tau L_i+L_i\tau)/2=\Delta_i`$ on the support of $`\tau`$. In an eigenbasis of $`L_i`$, the conditional component $`r_{a,i}=\langle a|\Delta_i|a\rangle/p_a`$ is its eigenvalue. Thus $`\operatorname{Tr}\tau L_i^2\le2\eta`$. Set $`\sigma=I_R/2\otimes\tau`$ and $`L=\sum_i\sigma_i\otimes L_i`$. Pauli orthogonality gives

```math
 (\sigma L+L\sigma)/2=\rho_{RE}-\sigma,\qquad
 \operatorname{Tr}\sigma L^2\le6\eta .
```

For a joint measurement with effects $`H_a`$ and outcome probabilities $`u_a,v_a`$ on $`\rho_{RE},\sigma`$, Cauchy–Schwarz gives $`(u_a-v_a)^2\le v_a\operatorname{Tr}(H_a L\sigma L)`$. With $`f=\sum_a\sqrt{u_av_a}`$, it follows that

```math
 1-f^2\le 2(1-f)
 \le \sum_{a:v_a>0}(u_a-v_a)^2/v_a\le6\eta .
```

On the support of $`\sigma`$, choose the eigenbasis of $`T=\sigma^{-1/2}(\sigma^{1/2}\rho_{RE}\sigma^{1/2})^{1/2}\sigma^{-1/2}`$. Since $`\rho_{RE}=T\sigma T`$, this measurement attains the quantum root fidelity $`\operatorname{Tr}\sigma T`$. Uhlmann's theorem gives a receiver isometry whose purification overlap with a Bell pair tensored with a purification of $`\tau`$ is this large. Discarding the extra output yields Bell fidelity at least $`1-6\eta`$. Hence $`C(J)\le1-e_j/6`$ for every input plane.

Every entangled pure input of $`R`$ and the physical register has the form $`(A\otimes V)|\Phi\rangle`$ by Schmidt decomposition. The reference filter commutes with the interval, so its output concurrence is at most $`(1-e_j/6)`$ times its input concurrence. Product inputs have zero concurrence. Convexity extends the contraction to all mixed inputs. Iterate over the selected intervals, use monotonicity on the remaining operations, and apply $`F\le(1+C)/2`$ to the final two qubits. The latter follows from the pure-state Schmidt coefficients and the convex roof. This proves the product and Bell-error bounds.

To obtain the half-diamond bound, use endpoints optimizing $`e=e_j`$. Write the recovered channel's Kraus operators as $`K_i=a_i I+B_i`$, where $`a_i=\operatorname{Tr}(K_i)/2`$. Then $`\sum_i|a_i|^2=1-e`$ and $`Q=\sum_i B_i^\dagger B_i`$ has trace $`2e`$. Optimality under every final unitary $`\exp(isH)`$ makes $`G=\sum_i a_i^*B_i`$ Hermitian by differentiation at zero. Trace preservation gives $`2G=eI-Q`$, so

```math
 (\Lambda-\mathrm{id})(X)=\sum_i B_i X B_i^\dagger-(QX+XQ)/2 .
```

The completely positive term has diamond norm $`\|Q\|_\infty`$. The anticommutator term has diamond norm at most $`\|Q\|_\infty`$ by the trace-norm bound for left and right multiplication. Thus $`d_j\le\|Q\|_\infty\le2e_j`$.

## Consequence at logarithmic width

Suppose a family stores one qubit through $`D\to\infty`$ waits with $`F\ge F_0>1/2`$, width $`n\le C\ln D`$, and total internal count $`T_D=o(D\ln D)`$. There is a growing length $`h\le\sqrt{\ln D}`$ for which at least half of the $`B=\lfloor D/h\rfloor`$ disjoint full intervals have both

```math
 d_j=O(h/D),\qquad t_j=o(\ln D),
```

where $`t_j`$ counts gates strictly inside the interval. In particular the accuracy is exponentially good in the padded width $`\lceil C\ln D\rceil`$.

Indeed, put $`g_D=T_D/(D\ln D)`$ and take $`h=\lfloor\min\{\sqrt{\ln D},(g_D+D^{-1})^{-1/2}\}\rfloor`$. Then $`h\to\infty`$, $`hg_D\to0`$, and $`B\sim D/h`$. The intervals obey $`\sum_j d_j\le-12\ln(2F_0-1)`$ and $`\sum_j t_j\le T_D`$. For each quantity, at least three quarters of the intervals lie below or at four times its average. At least half satisfy both bounds. The conclusion also covers $`T_D=0`$.

Concurrence factorization, recovery from small entanglement loss, the fidelity-attaining measurement and final-unitary optimization have established precedents. [Konrad et al.](https://arxiv.org/abs/0708.0180) · [Buscemi](https://arxiv.org/abs/0706.1815) · [Fuchs and Caves](https://arxiv.org/abs/quant-ph/9604001) · [Picozzi](https://arxiv.org/abs/2611.07344)
