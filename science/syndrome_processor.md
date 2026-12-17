# Pure damping with a separate syndrome processor

A memory may expose one quantum data wire after each recovery and send the syndrome to a separate processor for later use. At excitation survival $`b=7/8`$, a logarithmic-width memory needs $`\Omega(D\log D)`$ internal T gates if it exposes the interface below after all but a bounded number of its $`D`$ waits. The processor can retain quantum states and the syndrome probabilities can depend on the data. A second result bounds the correlation of **any individual Pauli string** with the logical reference after a native wait, even in a memory with a persistent joint quantum encoding. [Storage model](model.md) · [Damping model](thermal_model.md) · [Unrestricted interval bound](pure_damping_converses.md)

## 1. Interface and gate bound

Let $`h\ge1`$ count stages. A stage takes one bare qubit, encodes it with fresh input-independent workspace, undergoes at least one wait, and outputs one bare qubit and a word that is jointly classical in a prescribed basis. Each stage has a fixed instrument, possibly a different one at each stage. Its only message to the processor is the classical word. All sites in both components undergo independent pure amplitude damping at every wait. The processor begins independent of the input and its reference. A stage's fresh workspace is independent of the processor. Fresh states may be entangled within either component. Between stages, an instrument on the processor alone may supply a classical outcome that selects a trace-preserving channel on the bare qubit. The next stage still implements its prescribed instrument. Count all gates that implement this feedback.

Let $`n`$ bound the peak number of live qubits, including the processor and scratch. Let $`t`$ count all prescribed internal T and T-dagger gates. Global Clifford gates and replacement of a subsystem by a fixed state are free. The final decoder has access to both components and may be arbitrary. If it acts directly on the last encoded register, count only the stages ending at an actual internal qubit-and-word interface. The original encoder may supply the first stage's encoding.

For recovered qubit Bell fidelity $`F\ge1-\epsilon`$ with $`0\lt\epsilon\le0.1`$, the resources obey

```math
2n+t\ \ge\ \frac{h}{49}\log_2\!\frac{h}{5\epsilon}
                    -2h\log_2 3-4 .
```

Half-diamond error at most $`\epsilon`$ implies this fidelity premise. At fixed accuracy, $`h=D-O(1)`$ and $`n=O(\log D)`$ give $`t\ge(1/49-o(1))D\log_2 D`$. At zero T count the same inequality gives $`\log_2(h/\epsilon)=O(n/h+1)`$. The stage hypothesis permits stage-dependent codes, correlated successive words and non-Pauli logical noise. The bound also excludes exponentially small error in width when the number of stages grows and the internal T count is sublinear in width. A circuit can keep quantum information jointly encoded across successive waits in the unrestricted model. [General block test](block_extraction.md) · [Word-coded construction](thermal_inner_codes.md#36-protecting-each-history-word-with-a-binary-code)

## 2. A Pauli correlation after one native wait

Write $`p=1-b`$. The receiver channel on each qubit is $`\mathcal A_b`$ and its complementary channel is $`\mathcal A_p`$, in the usual loss basis. Let $`\rho_{RM}`$ be the state of a qubit reference and the memory before any native wait on $`m`$ sites. For a reference Pauli $`P\ne I`$ set $`A=\mathrm{Tr}_R[(P\otimes I)\rho_{RM}]`$ and $`\delta=\|\mathcal A_p^{\otimes m}(A)\|_1`$. Trace-norm duality gives $`\|A\|_1\le1`$. For every physical Pauli $`Q`$,

```math
\left|\mathrm{Tr}\!\left[Q\,\mathcal A_b^{\otimes m}(A)\right]\right|
\le \delta^\nu,\qquad \nu=(p/b)^2=1/49 .
```

In any protocol ending with Bell infidelity $`e`$, one may use $`\delta\le2\sqrt e`$. By Uhlmann's theorem the global final purification lies within trace norm $`2\sqrt e`$ of a Bell pair tensor a state of the remaining systems. The earlier bath is one of those systems, and the reference Pauli has zero expectation on the product marginal.

To prove the Pauli bound, let $`U`$ be the product of the $`d`$ transverse factors $`X,Y`$ of $`Q`$, and let $`N_S`$ count excitations on its $`Z`$ sites. The polynomial $`f(z)=\mathrm{Tr}[A U z^{N_S}]`$ has modulus at most one on $`|z|\le1`$. For $`|u|\le1`$ the bath probe $`Uu^{N_S}`$ has operator norm at most one and its adjoint image is $`p^{d/2}U(b+pu)^{N_S}`$. Thus $`|f(z)|\le\delta p^{-d/2}`$ on $`|z-b|\le p`$. The receiver correlation equals $`b^{d/2}f(1-2b)`$.

The coordinate $`w=(1+z)/(1-z)`$ sends the two disk boundaries to vertical lines at real parts zero and $`b/p`$. The target point has $`w=p/b`$. The three-lines theorem for the bounded analytic function on this strip gives $`|f(1-2b)|\le(\delta p^{-d/2})^\nu`$. At $`b=7/8`$ one has $`b p^{-\nu}\le1`$, which proves the claim after multiplication by $`b^{d/2}`$. If $`\delta=0`$, the polynomial vanishes on the inner disk. The tangent-disk interpolation has a classical precedent in lossy population recovery. [Polyanskiy, Suresh and Wu](https://proceedings.mlr.press/v65/polyanskiy17a.html)

## 3. Correlations available to each stage

Write $`\mathcal N_{j,y}`$ for the trace-nonincreasing map associated with word $`y`$ in stage $`j`$, and $`\Phi`$ for the normalized Bell projector. On pure states of a qubit reference and a receiver, define concurrence by $`C=2\sqrt{\det\rho_R}`$. Extend it by the convex roof and homogeneously on subnormalized states. Set

```math
J_{j,y}=(\mathrm{id}\otimes\mathcal N_{j,y})(\Phi),\qquad
c_j=\sum_y C(J_{j,y}),\qquad
\eta_j=1-c_j,\qquad S=\sum_{j=1}^h\eta_j .
```

Grant the full history of classical words and feedback outcomes. Conditional on each history, the reference and bare qubit are in product with the processor. Every pure two-qubit input is a reference-side filter of the Bell state, and its homogeneous concurrence scales by the absolute determinant of the filter. The same scaling holds for mixed states because an invertible filter gives a bijection between ensembles. A singular filter leaves a separable state. Thus stage $`j`$ multiplies average concurrence by at most $`c_j`$, also for mixed inputs by convexity. Processor outcomes and local qubit channels cannot increase its average. On a fixed history the final decoder acts on the qubit with an independent ancillary state. The two-qubit Bell overlap is at most $`(1+C)/2`$ by Schmidt decomposition and the convex roof. Consequently

```math
2F-1\le\prod_j c_j,\qquad S\le-\ln(2F-1).
```

For a fresh Bell input to one stage the flagged output has concurrence exactly $`c_j`$. Reading its classical flag gives one inequality by local monotonicity, and combining the optimal ensembles for each flag gives the reverse inequality. Any rank-one measurement on a purification's environment yields conditional reference Bloch vectors $`r_a`$ of probabilities $`q_a`$. Hence $`\sum_a q_a\sqrt{1-|r_a|^2}\ge c_j`$, so $`\sum_a q_a|r_a|^2\le2\eta_j`$. Measure the sign observable for the last native bath's reference-Pauli coefficient, refining this measurement to rank one on the full environment. Cauchy–Schwarz then bounds the bath coefficient's trace norm by $`\sqrt{2\eta_j}`$. [Concurrence factorization under a one-qubit channel](https://arxiv.org/abs/0708.0180)

Let $`s_j`$ count the stage's T gates after that wait. A physical output Pauli pulled back through the remaining controls has Pauli coefficient sum at most $`2^{s_j/2}`$. Clifford gates permute signed Paulis and a fixed-state replacement removes factors with a scalar of modulus at most one. Each T or T-dagger multiplies the sum by at most $`\sqrt2`$. Take any nonidentity data Pauli $`P_Q`$ and any physical Pauli string $`W`$ on the word wires. Each nonidentity input-Pauli coefficient of $`\mathcal N_j^\dagger(P_Q\otimes W)`$ is a paired-axis correlation in the fresh Bell experiment, up to the transpose sign. Applying Section 2 to the Pauli expansion pulled back from the full product $`P_Q\otimes W`$ bounds the coefficient by $`2^{s_j/2}(2\eta_j)^{\nu/2}`$. This works in every prescribed word basis. Indeed the coefficient for the full output is the sum of the branch coefficients with weights $`\langle y|W|y\rangle`$, where $`|y\rangle`$ labels the classical word. The branch averaging below preserves each traceless-to-traceless entry and therefore preserves their weighted sum.

## 4. Comparison with branchwise unital maps

For each Kraus operator $`K`$ of each branch define $`K^\sharp=e^{i\theta}YK^*Y`$, choosing the phase so that $`K^\dagger K^\sharp=|\det K|I`$. Average the original branch with its sharp realization. On the qubit Pauli basis the linear operation $`H\mapsto YH^\top Y`$ fixes $`I`$ and negates the three traceless Paulis. Conjugating the branch map by this operation gives its sharp realization. The average therefore preserves the scalar-to-scalar and traceless-to-traceless entries and removes the other two blocks. The sum of the averaged branches is trace preserving.

Dilate the original stage with a redundant fair coin and the averaged stage with the same coin selecting the original or sharp Kraus realization. Use common Kraus and classical word labels. The two isometries $`V_j,W_j`$ satisfy

```math
V_j^\dagger W_j=g_j I,\qquad
g_j=\frac{1+\sum_{y,a}|\det K_{j,y,a}|}{2}
\ge\frac{1+c_j}{2}\ge\sqrt{c_j}.
```

The determinant sum bounds $`c_j`$ because the Kraus refinement supplies a pure ensemble for each $`J_{j,y}`$. The processor, feedback and endpoint have identical dilations in the two protocols. Contracting the isometries in reverse order shows that the two final purifications have overlap $`\prod_j g_j\ge\sqrt{2F-1}`$. The Bell fidelity $`F_{\rm sym}`$ with averaged stages thus satisfies $`F_{\rm sym}\ge F-\sqrt{2(1-F)}\gt0.4527`$. Only the original circuit incurs a physical gate cost in this comparison.

## 5. Accumulation over stages

Pull each decoded logical Pauli back through the unrestricted endpoint. The resulting operator has norm at most one and Pauli coefficient sum at most $`2^n`$ by orthogonality and Cauchy–Schwarz. A term with identity on the bare qubit remains independent of that qubit under backward propagation. This follows from the averaged branches and from the processor's autonomous evolution, including its permitted classical feedback. Such a term has zero reference-Pauli correlation on the initial Bell pair and independent processor.

Keep only the terms with a nonidentity data factor. Each averaged stage multiplies their coefficient sum by at most $`3\,2^{s_j/2}(2\eta_j)^{\nu/2}`$, since there are three nonidentity input Paulis. Other physical gates contribute at most $`\sqrt2`$ per T or T-dagger. Native waits on processor wires do not increase the sum, since their single-site adjoints send $`X,Y`$ to $`\sqrt bX,\sqrt bY`$ and $`Z`$ to $`bZ+pI`$. Dropping terms with identity on the data does not increase the sum. Expanding the Bell score in its three paired-axis correlations and taking the arithmetic–geometric mean of the $`\eta_j`$ gives

```math
\frac{4F_{\rm sym}-1}{3}
\le 2^{n+t/2}3^h\left(\frac{2S}{h}\right)^{\nu h/2}.
```

The left side exceeds $`1/4`$. On the right, $`2S\le-2\ln(1-2\epsilon)\le5\epsilon`$. Taking base-two logarithms proves the gate bound.
