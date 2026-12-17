# The cost of a rare second Pauli error

A noisy memory can use its final decoder to interpret many old syndrome records. How much of that history can survive the last few waits? An information bound on the **earlier errors** answers this even when the circuit never explicitly records a syndrome. It gives the coefficient four in the [biased-noise crossover](biased_pauli.md).

## 1. Statement

Use the [fixed-control model](model.md) and independent Pauli errors across sites and waits. Relabel the most likely nonidentity axis as Z. Write $`u=q_Z`$, $`v=q_X+q_Y`$, $`p=u+v`$ and assume

```math
0\lt p_-\le p\le1/32,\qquad
0\lt\epsilon\le\epsilon_0\lt1/2,\qquad k\ge1.
```

Set $`\rho=1-\min\{4v(1-v),2p(1-p)\}`$. For an interval of $`L`$ waits let $`m_I`$ count T and T-dagger gates strictly inside it. The prefix and suffix outside the interval are arbitrary fixed channels. Put $`K=2^k`$.

**Information bound.** If the recovered Bell fidelity is at least $`1-\epsilon`$, then for every $`s=1,\ldots,L`$,

```math
2n\rho^{L-s}+m_I\ \ge\ c\,s[k+\ln(s/\epsilon)] .
\qquad\text{(P3)}
```

Here $`c\gt0`$ depends only on $`p_-`$ and $`\epsilon_0`$. The first $`s`$ waits must leave enough information about their errors for high fidelity. The remaining $`L-s`$ waits attenuate this information. We prove both statements for a classical variable defined from the noise trajectory. It is never made available to the circuit.

## 2. A binary description of the entire noisy circuit

Move each sampled Pauli forward through the fixed list. A Clifford acts linearly on binary labels. A fixed replacement drops the coordinates on the replaced sites, even if the prepared state is entangled across those sites. When a Pauli $`P`$ meets $`T^\sigma`$, $`\sigma=\pm1`$, use

```math
T^\sigma P \doteq P T^{\sigma(-1)^x},
```

where $`x`$ is its local X bit and equality ignores global phase. Record $`x`$ and leave the propagated label unchanged. Thus the final Pauli and the $`m_I`$ recorded bits form a binary vector $`Y`$ linear in all physical noise labels. Given $`Y`$, one can reproduce the entire channel by running the noise-free list with the indicated signs, then applying the final Pauli. The recovered Bell overlap is a function $`g(Y)\in[0,1]`$. This construction works with arbitrary endpoint channels and with arbitrary input-independent reset states. An unrecorded Pauli measurement, if used, can be treated as an independent Pauli coin. Fix all such extra coins to a realization reaching at least the average fidelity before starting the proof.

Write $`N_j`$ for the linear contribution from wait $`j`$, $`W_j=\sum_{i\gt j}N_i`$ and $`W_0=Y`$. All additions of labels are binary. The $`N_j`$ are independent. Let $`A`$ be the complete noise history of the first $`s`$ waits. In nats,

```math
I(A;Y)=H(Y)-H(W_s)
=\sum_{j=1}^{s}\big[H(W_j+N_j)-H(W_j)\big].
\qquad\text{(1)}
```

For an independent uniform vector $`U_j`$ on the image of all Z errors at wait $`j`$, define

```math
h_j=H(W_j+U_j)-H(W_j)
=D_{\rm KL}(\mathcal L(W_j)\Vert\mathcal L(W_j+U_j)).
```

The last equality holds because adding a uniform subgroup element makes each coset uniform while preserving its probability.

**Entropy gained per wait.** Each summand of (1) is at least $`2u h_j`$. At a site, with probability $`2u`$ apply a fair I/Z coin. Resolve the remaining mass into fixed Pauli choices, possible since $`q_I\ge u`$. Make these choices independently across sites. Conditioning on the selected sites and the other Paulis gives a lower bound on entropy. The fixed shifts have no effect. In any fixed site order, the entropy gain from adding one selected fair coin is at least its gain if all preceding coins were also added. Indeed that gain is the mutual information of the new coin with the sum, and adding independent noise can only decrease it. Each coin is selected with probability $`2u`$. Summing the all-predecessor gains proves

```math
I(A;Y)\ge 2u\sum_{j=1}^s h_j .
\qquad\text{(2)}
```

## 3. Why each early wait needs information

**Payload.** Compare $`W_j`$ with $`W_j+U_j`$. Add the same independent noise from waits through $`j`$ to both and perform the binary Bell test with success probability $`g`$. Under the second law the extra uniform Z mask completely dephases every physical site at that wait, so the success probability is at most $`1/K`$. Data processing, the binary entropy bound and Pinsker's inequality give

```math
h_j\ge (1-\epsilon)k\ln2-\ln2,\qquad
h_j\ge 2(1-\epsilon-1/K)^2 .
```

Together these give $`h_j\ge c_1 k`$ for all $`k\ge1`$.

**Reliability.** A small $`h_j`$ lets us alter only wait $`j`$ at a controlled likelihood cost so that the Bell score drops by a constant. Averaging such changes across many waits would produce a law too close to the original to permit that drop. We give the details, including channels with a missing Pauli axis.

### A binary noise inequality

For a uniform binary string $`X`$, form $`X'`$ by independent flips with probability $`t\in(0,1/2)`$. Put $`b=2t`$. For sets $`B,C`$ of uniform measures $`\mu(B),\mu(C)`$,

```math
\Pr(X\in C,X'\in B)\ge [\mu(C)\mu(B)]^{1/b}.
\qquad\text{(3)}
```

This is the two-function reverse hypercontractive inequality on the cube, a standard result discussed by [Mossel, Oleszkiewicz and Sen](https://arxiv.org/abs/1108.1210). Here is a proof for this case. For nonnegative functions the lower bound is the product of their $`L^b`$ quasi-norms. On one bit normalize the two means to one, ignoring zero functions. The values are $`1\pm x`$ and $`1\pm y`$. Write $`a=1-b`$. The expectation of the product is at least

```math
1-a|xy|\ge\sqrt{(1-ax^2)(1-ay^2)}.
```

Each square root bounds the corresponding quasi-norm from above. Indeed

```math
\frac{(1+x)^b+(1-x)^b}{2}\le (1-ax^2)^{b/2}.
```

In the two binomial series the coefficients of positive even powers are negative. At power $`2i`$, $`i\ge1`$, the ratio of their absolute values, left over right, is $`\prod_{l=1}^i(1-b/(2l-1))/a^i\ge1`$. Continuity handles the endpoints. Applying the inequality to slices on the remaining bits, then to their two quasi-norms on the first bit, proves the product statement by induction. Take indicators. The result also holds on any affine image of the cube by taking preimages, including when the map has a kernel.

### Changing just one wait

Fix $`j`$. At that wait first sample the positions of X/Y errors and their labels. Call this choice $`R`$ and its contribution to $`Y`$ the vector $`z_R`$. On the remaining sites, called free sites here, the true Z bits are independent with rate $`t=u/(1-v)`$. Replacing those bits by fair coins while retaining the law of $`R`$ would give one-site probabilities

```math
((1-v)/2,\ q_X,\ q_Y,\ (1-v)/2)
```

in I,X,Y,Z order. This channel breaks entanglement. It is a mixture of the fair I/Z pair with weight $`1-2v`$ and, for each $`P=X,Y`$, the fair I/P and Z/P pairs with weight $`q_P`$ each. Every fair pair of different Paulis is complete dephasing up to a Pauli. The Bell ceiling $`1/K`$ applies after averaging over $`R`$.

Let $`f(y)`$ be the expectation of $`g(y+\sum_{i\lt j}N_i)`$ over earlier errors. Conditional on $`R`$, set $`X_0=W_j+z_R`$ and let $`V_R`$ be the image of the free Z bits. On each coset of $`V_R`$ let $`\bar f`$ be the uniform mean there. The law $`Q`$ obtained by making $`X_0`$ uniform in its coset while retaining $`R`$ satisfies

```math
\mathbb E_Q f=\mathbb E\bar f\le 1/K,\qquad
D_{\rm KL}(\mathcal L(R,X_0)\Vert Q)\le h_j .
```

Indeed, this is the fair-coin comparison above. For each $`R`$ the entropy gain is at most that from the full Z image, since one can add the remaining uniform directions afterward. Here $`Q`$ denotes the joint law including $`R`$.

Set $`d=1/2-\epsilon_0`$, $`\delta=d/8`$. On each coset the set $`B=\{f\le\bar f+\delta\}`$ has uniform mass at least $`\delta`$ since $`0\le f\le1`$. From a starting point $`x`$ write $`P_t(x,B)`$ for the probability of reaching $`B`$ by the actual free Z bits. Call $`x`$ exceptional if this is below $`\lambda`$, where

```math
\lambda^b=\delta\,\exp[-(h_j+\ln2)/\delta],\qquad b=2t.
```

Apply (3) in this coset with $`C`$ the exceptional set. The joint probability is at most $`\lambda\mu(C)`$, hence $`\mu(C)\le\lambda^b/\delta`$. This also bounds the exceptional probability under $`Q`$. The true exceptional probability is at most $`\delta`$ by the binary relative entropy inequality $`P(C)\ln(1/Q(C))\le D_{\rm KL}(P\Vert Q)+\ln2`$, now applied to the joint event.

On exceptional starts leave the current wait unchanged. Otherwise condition its free Z bits on hitting $`B`$. The resulting likelihood ratio $`L_j`$ equals one on exceptional starts and otherwise equals the hit indicator divided by $`P_t(X_0,B)`$. It depends only on noises from wait $`j`$ onward. It has conditional mean one given all later noises and $`R`$, and satisfies

```math
\mathbb E L_j^2\le1/\lambda\le\exp[C_0(h_j+1)],
\qquad \mathbb E[L_j g(Y)]\le 1/K+2\delta .
```

The second inequality uses the coset mean plus $`\delta`$ on ordinary starts and at most one on exceptional starts. The constant is uniform since $`b\ge2p_-/3`$. The altered law is only an argument about probabilities. No circuit operation conditions on these events.

### Combining the waits

For distinct waits the centered variables $`L_j-1`$ are orthogonal by conditioning on the later noises. If $`M\gt0`$ of the first $`s`$ waits have $`h_j\le H_*`$, let $`\bar L`$ be their average likelihood ratio. Then

```math
\begin{aligned}
(d-2\delta)^2
&\le \big(\mathbb E[(\bar L-1)(1-g(Y))]\big)^2\\
&\le \epsilon\,\mathbb E[(\bar L-1)^2]\\
&\le \epsilon\,\exp[C_0(H_*+1)]/M .
\end{aligned}
```

We used $`\mathbb E(1-g)^2\le\epsilon`$. Taking $`H_*`$ to be a median forces at least half the $`h_j`$ to be at least $`C_0^{-1}\ln(s/\epsilon)-O(1)`$. The payload bound absorbs the additive constant when the logarithm is bounded. Equation (2) now gives $`I(A;Y)\ge c_2 s[k+\ln(s/\epsilon)]`$.

## 4. Information surviving the later waits

Remove from the observation the sign bits before the later waits, paying at most $`\ln2`$ nats per bit by the chain rule. Cut immediately after wait $`s`$. The remaining observation consists of a linear map of the Pauli label at this cut plus independent contributions from subsequent waits. We bound its mutual information with $`A`$ by eliminating the later noise in reverse order.

**One random direction.** Suppose an observation $`Z_0`$ gets an independent Bernoulli $`t`$ shift along a fixed binary vector $`w`$. Write $`\pi_w`$ for quotient by its span and $`\alpha=(1-2t)^2`$. Then

```math
\begin{aligned}
I(A;Z_0+Ew)\le{}&\alpha I(A;Z_0)\\
&+(1-\alpha)I(A;\pi_w Z_0).
\end{aligned}
```

For $`w=0`$ this is equality. Otherwise condition on the unchanged quotient. Each fiber is a binary symmetric channel. With $`h`$ binary entropy in nats, $`h(t+(1-2t)x)-\alpha h(x)`$ is convex because the transformed Bernoulli variance is at least $`x(1-x)`$. Jensen on the conditional input probabilities proves the inequality. This is a binary [strong data-processing comparison](https://arxiv.org/abs/1508.06025). Thus one can upper-bound information by averaging linear observations which either retain the full label or quotient out this direction with probability $`4t(1-t)`$.

**One layer.** Start with a linear map of rank $`R_0`$ on the $`2n`$ input coordinates of a wait. Process that wait's sites successively. At site $`i`$ let $`d_i`$ be the dimension of the image of its two label bits in the **current quotient**. The three Pauli directions have images $`w_X,w_Z,w_X+w_Z`$. At each stage the preceding random quotients select which inequality to apply. These choices depend only on the linear map and the comparison coins, independently of the actual noise history.

- For $`d_i=0`$ the site has no effect.
- For $`d_i=1`$ exactly two directions have the same nonzero image. Their total probability $`t`$ lies in $`[v,p]`$. The binary comparison removes this line with probability $`4t(1-t)\ge4v(1-v)`$.
- For $`d_i=2`$ reveal a direction sampled with probabilities $`q_P/p`$, then apply a Bernoulli $`p`$ shift on that line. This represents the original noise exactly. The direction is independent of the message, so revealing it can only increase the information upper bound. The binary comparison removes a line with probability $`4p(1-p)`$.

Each removed line reduces the map's full rank by exactly one. The conditional expected loss is at least $`(1-\rho)d_i`$. To see why these local bounds suffice, follow the span of all still unprocessed sites. At step $`i`$ its dimension decreases by at most $`d_i`$, because the quotient removes at most a line in the current site's image. Any later vectors independent modulo that entire image remain independent. This span goes from dimension $`R_0`$ to zero, so $`\sum_i d_i\ge R_0`$ on every path. Taking expectations gives remaining rank at most $`\rho R_0`$. This argument only changes the order of the information estimates. The physical schedule is fixed.

**Whole suffix.** Start with the $`2n`$ output coordinates. In reverse, compose the current map with Clifford label changes and reset projections. Neither increases rank. Upon crossing a T slot append its local X form as one more observed coordinate. To see the order precisely, signs at gates earlier than the current cut are carried as separate, untouched observations during every quotient step. Noise later than those gates has zero entries there. When crossing a gate its sign joins the current map, increasing rank by at most one. The independent earlier noise variables remain available for each successive binary comparison. No comparison treats an earlier sign as independent of the payload or other signs.

After $`L-s`$ noise contractions, the expected rank is at most $`2n\rho^{L-s}`$ plus the number of suffix slots, charging each increment without discount. Each resulting observation is now a linear image of the cut label and carries at most its rank times $`\ln2`$ nats. Adding back the earlier sign bits proves

```math
I(A;Y)\le (2n\rho^{L-s}+m_I)\ln2.
```

Together with Section 3 this proves (P3). The [finite verifier](../verification/verify_pauli_information.py) compares actual noisy channels with their signed replays. It checks conditional normalization, the Bell-score decrease and orthogonality of the likelihood ratios after centering, as well as the rank and information inequalities. Its finite examples use ordinary starts. The exceptional-set estimate in Section 3 is needed for the general proof.
