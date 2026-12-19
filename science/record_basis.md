# When does keeping a syndrome history help?

A three-qubit phase-flip code can stay encoded for the entire storage time. Alternatively, it can start each wait with a fresh pair of qubits and leave the old pair behind as a record of the errors. Can the decoder still use those records after they have waited on the same hardware?

**Four-wait theorem.** Suppose every wire independently suffers a Z flip with probability $`0\lt p\lt 1/2`$ in each wait. For the three circuits below, let $`e`$ be the smallest half-diamond error over **all** joint endpoint recoveries. For every $`D\ge4`$,

```math
e_Z \lt e_{\rm hold} \lt e_X .
```

Changing just the storage basis of the old pairs reverses the benefit of restarting the code. Four is the least duration for which the ordering holds for every such rate. With two waits the X record helps below a crossover near 8.48% and hurts above it. With three waits that crossover is near 1.58%.

This is a finite comparison of fixed circuits. The [general width laws](biased_pauli.md) optimize over architectures in a weak-noise regime. The [proposed experiment](../experiment/README.md) tests the mechanism in the finite comparison. A [second example](thermal_examples.md#3-shorter-records-under-native-damping) treats energy relaxation.

## 1. Three circuits on the same register

Use one central qubit carrying the input and $`D`$ initially blank pairs. All $`2D+1`$ qubits undergo every wait. An unused pair remains in $`|00\rangle`$ under the specified noise. Encoding uses CNOTs from the central qubit to each member of a pair, then Hadamards on all three. Decoding here means just the inverse Clifford, without correction.

* **Hold.** Encode once with the first pair. Wait $`D`$ times and decode once. Leave the other pairs idle.
* **Z record.** For each wait, encode with the next pair, wait and decode. Keep the used pair in the computational basis. Pass the central qubit directly to the next encoder.
* **X record.** Follow the same schedule, applying Hadamards to each finished pair that will see another wait. Undo them at readout.

Both record circuits use $`4D`$ CNOTs including endpoints, with no measurements, resets or T gates in the interior. Hold uses four CNOTs. Internal gates are ideal as in the [storage model](model.md). The terminal recovery has access to the whole register. It receives no fault labels.

## 2. What one noisy pair tells the decoder

Let $`a,b,c`$ denote the Z faults on the central qubit and its two partners in one wait. Conjugating through the decoder gives the exact output

```math
X^a|\psi\rangle\otimes |a\oplus b,\ a\oplus c\rangle .
```

This identity holds with an untouched reference. Each old pair is a classical label in its storage basis. Z noise preserves a Z label but flips an X label. Index the pairs backwards, with $`j=1`$ for the last pair and $`j-1`$ subsequent waits for pair $`j`$. Write

```math
s=1-2p,\qquad t_j=(1-s^j)/2 .
```

Each observed bit is $`a`$ XOR an independent Bernoulli variable of rate $`t`$, conditional on $`a`$. For Z storage $`t=p`$. For X storage $`t=t_j`$ because each partner's own fault adds to all later record flips. The central fault still has prior probability $`p`$.

Only the observation 11 can favor $`a=1`$. Compare the joint masses $`p(1-t)^2`$ and $`(1-p)t^2`$. Guess one on 11 exactly when the first exceeds the second. The minimum error is

```math
w(t)=\min\{p,\ 2pt+(1-2p)t^2\}.
```

Indeed, always guessing zero costs $`p`$. Switching on 11 costs $`p[1-(1-t)^2]+(1-p)t^2`$. Once $`t\ge \sqrt p/(\sqrt p+\sqrt{1-p})`$, even 11 no longer changes the decision. A record may still carry information at this point.

For hold, the parity of the faults on each wire has rate $`t_D`$. Decoding the single pair by majority gives error $`q(t_D)`$, where $`q(x)=3x^2-2x^3`$.

## 3. Optimality against arbitrary endpoint processing

Conditional on the received pairs, the central qubit has suffered either identity or X, with probabilities independent of the logical input. The hidden central faults are conditionally independent across waits. The posterior bias of their XOR is the product of their posterior biases. Its sign gives the optimal decision, so the decoder XORs the individual decisions. The average absolute bias also factors because the observations for different waits are independent.

A joint quantum decoder cannot improve this decision. After the inverse storage rotations the record blocks are diagonal. Restriction to each classical block gives a trace-preserving qubit channel. Its Bell fidelities for the two possible incoming errors are overlaps of its normalized Choi state with two orthogonal Bell states. They sum to at most one. The larger posterior probability therefore bounds the conditional fidelity and applying the more likely correction attains it. This also covers hold and its blank spectator pairs.

The resulting logical channel is a binary Pauli mixture. Its Bell infidelity equals its half-diamond error, by the Bell input lower bound and convexity upper bound. Every other decoder has half-diamond error at least its Bell infidelity. Consequently, for any of the three circuits, writing $`B=1-2e`$ gives the exact optima

```math
\begin{aligned}
B_Z&=[1-2q(p)]^D,\\
B_{\rm hold}&=1-2q(t_D),\\
B_X&=\prod_{j=1}^D [1-2w(t_j)] .
\end{aligned}
```

## 4. Why four waits suffice

Divide each bias by $`s^D\gt0`$. Define

```math
h_j=(3-s^{2j})/2,\qquad
b_j=(1+2s^{j-1}-s^{2j})/2 .
```

The normalized biases are $`h_1^D`$ for Z, $`h_D`$ for hold and $`\prod_{j=1}^D\max(1,b_j)`$ for X. For $`D\ge2`$, summing the geometric series gives $`h_D-1\lt D(h_1-1)\le h_1^D-1`$. Thus Z always improves on hold.

For X, $`b_j`$ decreases with $`j`$ since $`1+2x-s^2x^2`$ increases with $`x=s^{j-1}`$. Also $`b_1=h_1\gt1`$. The X product is the largest of the prefix products $`\prod_{j=1}^k b_j`$ for $`1\le k\le D`$.

**Finite comparison.** Put $`t=1/s-1\gt0`$, $`n=D(D+1)`$. Clear denominators by forming

```math
P_{D,k}(t)=2^D(1+t)^n
\left(h_D-\prod_{j=1}^k b_j\right).
```

The following table lists all nonzero coefficient signs by degree. To reproduce it, expand $`2^{D-1}(3-s^{2D})`$ minus $`2^{D-k}\prod_{j=1}^k(1+2s^{j-1}-s^{2j})`$. Each term $`c s^i`$ contributes $`c\binom{n-i}{r}`$ to degree $`r`$.

| Waits | Prefix length | Positive degrees | Negative coefficient |
|---|---|---|---|
| 2 | 1 | 1–4 | None |
| 2 | 2 | 3–6 | −2 at degree 2 |
| 3 | 1 | 1–10 | None |
| 3 | 2 | 1–12 | None |
| 3 | 3 | 3–12 | −4 at degree 2 |
| 4 | 1 | 1–18 | None |
| 4 | 2 or 3 | 1–20 | None |
| 4 | 4 | 2–20 | None |

All four comparisons at $`D=4`$ are strict for positive $`t`$. At two and three waits only the full prefix can cross. After dividing by $`t^2`$ its polynomial increases strictly from a negative constant to infinity. Substitution of $`t=2p/(1-2p)`$ gives the respective root brackets $`(0.08479257,0.08479258)`$ and $`(0.01578567,0.01578568)`$. This proves sharpness.

**Longer durations.** For $`j\ge3`$ set $`x=s^{j-1}\le s^2`$. Then

```math
2\left(\frac{h_j}{h_{j-1}}-b_j\right)
=(1-x)^2-\frac{(1-s^2)x^2(1-x^2)}{3-x^2}\gt0 .
```

The sign follows from $`1-s^2\le1-x`$ and $`x^2(1+x)\lt3-x^2`$. The ratio also exceeds one. Hence adding any wait beyond four multiplies the normalized hold bias by a larger factor than the normalized X bias. This proves the theorem.

The [exact verifier](../verification/verify_record_basis.py) computes the coefficients, brackets both roots and checks the posterior decisions against direct enumeration. The [gate audit](../verification/audit_record_circuit.py) separately executes all five-wire fault masks on six inputs. [Predicted scores](../verification/expected/record_basis.json) contain no laboratory data.
