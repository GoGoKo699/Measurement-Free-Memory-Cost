# What a noisy loss detector changes

Each loss returns a carrier to zero. A detector can miss losses and raise false alarms. Suppose the loss probability is 40%, the alarm probability is 50% and sensitivity is at least 50%. Even at the same alarm rate, a detector that catches 75% of losses leaves an error floor after one wait. Catching strictly more permits arbitrarily accurate storage with counted processing. [Exact thresholds and their scope](#6-exact-thresholds-for-imperfect-reports)

## 1. The detector and the resource bounds

At each site and wait draw a loss indicator $`E`$ with probability $`p`$ of loss. Given $`E=e`$, draw a report $`Y`$ with law $`d(y\mid e)`$. These pairs are independent across sites and waits and independent of the input. Write $`s=d(1\mid1)`$ for sensitivity and $`f=d(1\mid0)`$ for the false-positive probability. With $`\mathcal R_0(\rho)=|0\rangle\langle0|\mathrm{Tr}(\rho)`$, one use gives

```math
\mathcal L(\rho)=\sum_{y=0,1}\left[
(1-p)d(y\mid0)\rho+p\,d(y\mid1)\mathcal R_0(\rho)
\right]\otimes|y\rangle\langle y|.
```

A false alarm leaves the physical carrier intact. A missed loss still resets it. The conversion makes every carrier available again before the next wait. Discarding the report gives the [cold channel](thermal_model.md#1-channel-and-resource-conventions) with population and coherence retentions $`a=b=1-p`$. Pure amplitude damping instead has $`a=\sqrt b`$.

Each report occupies a temporary qubit in the next ideal gap or at the final decoder. Keeping its value into the next wait requires copying it onto a noisy carrier. Peak width $`n`$ includes all simultaneous reports, persistent carriers, and scratch qubits. The [common model](model.md) allows fixed Clifford gates and input-independent replacements at zero charge, counts every prescribed internal T or T-dagger gate, and gives arbitrary endpoints. There is no external record, adaptive control, or postselection. We take $`k,D\ge1`$, $`K=2^k`$, $`0\lt\epsilon\le\epsilon_0\lt1/2`$ and write $`W=k+\ln(D/\epsilon)`$.

For each positive-probability report define

```math
w_y=\Pr(Y=y),\qquad r_y=\Pr(E=1\mid Y=y)=\frac{p\,d(y\mid1)}{w_y},
\qquad t_y=1-r_y .
```

Two tests use only these calibrated quantities. Let $`H_2`$ denote Shannon entropy in bits and set

```math
Q(r)=(1-3r/4,r/4,r/4,r/4),\qquad
H=\sum_y w_y H_2(Q(r_y)).
```

```math
G=\sum_y w_y t_y^2-p
=1-3p+p^2+\mathrm{Var}(r_Y).
```

**Theorem.** For fixed $`0\lt p\lt1`$ and fixed detector parameters, the following bounds hold at half-diamond error at most $`\epsilon`$.

| Sufficient condition | Peak width | Total internal T count |
|---|---|---|
| $`H\lt1`$ | $`O(DW\ln(2D))`$ | Zero |
| $`G\gt0`$ | $`O(W)`$ | $`O((D-1)W)`$ |

In the second row the minimum width is $`\Theta(W)`$. At width $`\lceil CW\rceil`$ for sufficiently large fixed $`C`$, the optimal gate count is $`\Theta(DW)`$ for large $`D`$. Constants can depend on the channel and the accuracy ceiling. The first test implies the second. [Section 6](#6-exact-thresholds-for-imperfect-reports) proves that the second test is also necessary for arbitrary accuracy in two families of imperfect detectors.

## 2. Storing loss reports without internal T gates

The only side information available to the decoder consists of reports and stabilizer syndromes. The proof uses the hidden true loss mask to control interference between Pauli errors on the native reset channel. No random changes of the data basis are required.

### A single code for two error events

As a comparison distribution, draw the true masks and reports as above. Independently assign each lost site a uniform Pauli label and each surviving site the identity. Call the resulting one-site label $`L`$. Its law given $`Y=y`$ is $`Q(r_y)`$. Thus $`H=H_2(L\mid Y)\ge H_2(L\mid E,Y)=2p`$. For $`H\lt1`$, choose constants $`p\lt u\lt1/2`$ and $`0\lt\lambda\lt1-H`$.

Choose a uniformly random $`[[m,k]]`$ stabilizer code, with syndrome map $`\sigma`$. A fixed nonidentity Pauli has zero syndrome with probability

```math
\frac{2^{m+k}-1}{4^m-1}\le 2^{k-m}
```

by symplectic transitivity and the size of the normalizer. Use this same random code for both of the following estimates.

1. **Injectivity on the true mask.** A mask $`S`$ is good if all Paulis supported in $`S`$ have distinct syndromes, modulo Pauli phases. Failure requires a nonidentity Pauli in the normalizer supported there. For $`|S|\le um`$ there are fewer than $`4^{um}`$ candidates. Averaging over masks and codes gives
   $`\Pr(S\text{ bad})\le\Pr(\mathrm{Bin}(m,p)\gt um)+2^{k-(1-2u)m}`$.
2. **Decoding from the report.** Given $`y^m`$, list all labels $`l^m`$ with $`\Pr(l^m\mid y^m)\ge 2^{-m(H+\lambda)}`$ under the comparison distribution. The decoder selects the unique list member with the given syndrome, using a fixed fallback on zero or multiple matches. The list has at most $`2^{m(H+\lambda)}`$ entries. The independent random variables $`-\log_2 Q(r_{Y_i})_{L_i}`$ are bounded on their positive-probability support and have mean $`H`$. Hoeffding's inequality bounds the probability of missing the list by $`e^{-cm}`$ for a fixed $`c\gt0`$. Given the true label and report, each distinct rival collides with probability at most $`2^{k-m}`$. The mean failure probability is at most $`e^{-cm}+2^{k-m(1-H-\lambda)}`$.

The binomial tail in the first bound decays exponentially since $`u\gt p`$. Choose $`m=O(W)`$ large enough to make the sum of the two bounds at most $`\epsilon/(2D)`$. Fix one code for which the sum of the two error probabilities is at most this value. The argument gives existence and allows an expensive offline search. Use the same code in every wait.

### Why the comparison distribution applies to native resets

Encode once. After each wait copy the cumulative syndrome into fresh basis bits by Clifford decoding, CNOTs and inverse decoding. Dephase each copy with a CNOT to a reusable zero ancilla followed by resetting that ancilla. Copy the already classical reports as well. Keep the data encoded without applying any inferred correction. At the final wait the endpoint can read the syndrome and reports directly.

For the proof fix the entire sequence of masks and reports on the data carriers. Suppose all masks are good. Conditional on previous syndrome copies, the entering state is the encoded input acted on by one cumulative Pauli, with a definite syndrome $`z`$. For $`a=|S|`$ lost sites expand the native reset Kraus operators on those sites in Hermitian Paulis,

```math
K_j=|0^a\rangle\langle j|=\sum_P c_{Pj}P,\qquad
c_{Pj}=2^{-a}\langle j|P^\dagger|0^a\rangle .
```

The Pauli term $`P`$ produces syndrome $`z\oplus\sigma(P)`$. Injectivity on this particular mask ensures that each observed syndrome isolates a single Pauli label across all Kraus operators. Dephasing the copy removes cross terms. The branch applies this Pauli to the data and the identity to the reference with probability

```math
\sum_j|c_{Pj}|^2=4^{-a}.
```

This proves the induction, including its base $`z=0`$. On each good mask sequence the actual increments therefore follow exactly the comparison distribution conditioned on those masks and reports. The device never learns the masks. For a bad mask sequence we bound the conditional half-diamond error by one.

The endpoint takes the XOR of consecutive syndromes, starting from zero, and applies the list decoder to each increment with that round's reports. It inverts the product of inferred Paulis and decodes the data. With ideal histories, every successful branch is exactly correct on inputs entangled with a reference. A union bound over masks and comparison decoding failures gives half-diamond error at most $`\epsilon/2`$. The error budget includes detected failures and all incorrect unique matches.

### Preserving the history on noisy carriers

Each nonfinal wait produces $`d=2m-k`$ bits, comprising $`m`$ reports and $`m-k`$ syndrome bits. Discard the flags from the record carriers. Their basis-state noise preserves zero and replaces one by zero with probability $`p`$. This is exactly the setting of the [binary code for history words](thermal_inner_codes.md#36-protecting-each-history-word-with-a-binary-code).

Use the systematic code there with $`B=\lceil\max\{4d,\ln(2D/\epsilon)/c_{\rm rec}\}\rceil`$ symbols. Each symbol uses a [two-block record](thermal_inner_codes.md#33-one-record-construction-for-all-fixed-cold-channels) with $`r=O_p(\ln(2D))`$ wires per block. The conditional probability that any word decodes incorrectly is at most $`\epsilon/2`$ for every birth history.

The data never consult the records. Coupling the actual and ideal classical histories therefore adds at most $`\epsilon/2`$ to the half-diamond error, uniformly over all inputs. Including all future storage cells, refresh scratch and the reusable dephasing ancilla, a sufficient peak width is

```math
n\le 2\big[m+2rB(D-1)+1\big]=O(DW\ln(2D)).
```

The factor two reserves simultaneous report ports for every carrier. At $`D=1`$ the endpoint can use just $`m`$ data carriers and $`m`$ report ports. Every internal gate in this construction is a Clifford or a reset.

## 3. What charged recovery can achieve

A report selects a cold channel with $`a=b=t_y`$. The selection weights are independent of the input. A dilation copies the classical report label to both output and environment, so their report entropy terms cancel in coherent information. For input $`\mathrm{diag}(1-x,x)`$, the [cold-channel entropy expansion](thermal_model.md#construction-on-the-feasible-side) gives, in nats,

```math
\begin{aligned}
I_{\rm c}(x)
&=\sum_y w_y(t_y^2+t_y-1)x\ln(1/x)+O(x)\\
&=Gx\ln(1/x)+O(x).
\end{aligned}
```

Hence $`G\gt0`$ implies positive coherent information. For a binary detector with $`w_0w_1\gt0`$, the variance in this test equals $`p^2(1-p)^2(s-f)^2/(w_0w_1)`$ by Bayes' rule. A constant report has zero variance.

To see why $`H\lt1`$ suffices here too, the function $`H_2(Q(r))-3r+r^2`$ vanishes at both endpoints of $`[0,1]`$ and has second derivative $`2-3/[r(4-3r)\ln2]\lt0`$ in the interior. Consequently $`H\ge3p-\mathbb E[r_Y^2]=1-G`$.

By [Devetak's coding theorem](https://arxiv.org/abs/quant-ph/0304127), a finite block can transmit one qubit with arbitrarily high constant Bell fidelity. Implement the corresponding encoding and recovery by finite-dimensional dilation, fixed-accuracy Clifford+T approximation and resets. The recovered one-qubit channel includes these approximation errors. Choose block size and precision so that its Clifford average has depolarizing strength $`4(1-F_e)/3\lt1/20`$. Independent inner blocks protect every persistent site of the [outer Tanner circuit](tanner_memory.md), and their scratch is reset before reuse. Their gates, wires and report ports give constant overhead per outer site per wait at fixed channel parameters.

Apply the [weak-noise construction](weak_noise_tradeoff.md) at target $`(\epsilon/K)^2`$. The [fixed-schedule selection argument](thermal_model.md#3-fixed-schedule-transfer-of-constructive-upper-bounds) chooses one sequence of Clifford frames attaining at least the average Bell fidelity. Since $`e_\diamond\le K\sqrt{1-F_e}`$, this gives the stated accuracy. The tighter target still requires only $`O(W)`$ width. Charging all inner and outer processing in each of the $`D-1`$ internal gaps gives $`O((D-1)W)`$ T gates.

## 4. Width and processing converses

**All-carrier loss.** Suppose $`F_e\ge1-\epsilon`$. In any wait the simultaneous loss of all carriers severs all input dependence, even if all reports are revealed. Pad to $`n`$ potential carriers for this event. A replacement has Bell fidelity $`4^{-k}`$, so we must have

```math
(1-4^{-k})[1-(1-p^n)^D]\le\epsilon .
```

Together with the quantum dimension bound $`n\ge k`$, this gives $`n=\Omega(W)`$ at fixed $`0\lt p\lt1`$.

**Interval bound including report processing.** For any interval of $`L`$ waits with $`m_I`$ charged gates in its interior, put $`\delta=\epsilon/(1-2^{-k})\lt1`$. Then

```math
2n+m_I\ge p(1-\delta)L
\max\left\{k,\frac{[\ln((1-\delta)L/\delta)]_+}{\ln(1/p)}\right\}.
```

The key step in extending the [thermal interval bound](thermal_converses.md#5-dephasing-or-sufficiently-strong-transverse-decay) is to treat report ports before revealing the current mask. Track a [binary Pauli envelope](pauli_envelopes.md) backward from the full output. It starts at rank at most $`2n`$. Reversing a fixed gap on carriers **and reports** preserves rank under Cliffords, cannot increase it under fixed replacements, and adds at most one generator per T or T-dagger gate.

At the output of the preceding wait project away all report coordinates in the envelope. This same projection works for every report string. In the adjoint, substituting a fixed basis report gives a scalar for each I or Z on its wire and kills X or Y. The resulting common space $`V`$ is independent of this wait's loss mask. This order allows arbitrary prescribed joint gates on the reports and data.

Write labels as $`(x,z)`$ and let $`h`$ be the dimension of the projection of $`V`$ onto its X coordinates. Choose $`h`$ pivot sites for this projection. A reset at a pivot kills all terms with X or Y there. Erased pivots thus impose independent constraints, giving mean rank loss at least $`ph`$. If all pivots are lost, of probability $`p^h`$, the surviving labels are diagonal. The sampled tail is then entanglement-breaking. Stop at that event and set its bookkeeping rank to zero.

Each stopped branch has Bell overlap at most $`2^{-k}`$, so the total stopping probability is at most $`\delta`$. Sum live probabilities over the $`L`$ entries to get $`A\ge(1-\delta)L`$. Let $`B`$ sum the expected pivot counts, with zero on previously stopped branches. Telescope the rank losses and apply Jensen's inequality to the disjoint first-stop probabilities to obtain

```math
2n+m_I\ge pB,\qquad \delta\ge A p^{B/A}.
```

For the payload term, if the restricted symplectic rank of $`V`$ is $`2t`$, then $`t\le h`$ because the kernel of the X projection is isotropic. For every report value the [Pauli algebra bound](control_cost.md) limits the sampled tail to $`t`$ coherent qubits plus classical information, even after prefixing the corresponding reset channel. Its Bell overlap is at most $`\min(1,2^{t-k})\le 2^{-k}+(1-2^{-k})h/k`$. The same linear bound holds on stopped branches with $`h=0`$. Averaging at each cut gives $`B\ge k(1-\delta)L`$, proving the interval inequality.

Taking $`L=D`$ gives the matching gate lower order at width $`\lceil CW\rceil`$. With zero internal T gates and $`H\lt1`$ the width lies between $`\Omega(DW)`$ and $`O(DW\ln(2D))`$ for large $`D`$. Closing this last logarithmic gap remains open.

## 5. Two detectors at the same loss rate

When a layer has a two-output extension with identical receiver marginals, it can feed the rest of the protocol separately to both receivers. The extension tensorizes across sites. The [two-output Bell bound](thermal_model.md#two-output-obstruction) gives

```math
F_e\le(1+2^{-k})/2,\qquad e_\diamond\ge(1-2^{-k})/2.
```

**Perfect reports.** Here $`H=2p`$. For $`p\ge1/2`$, route the input exclusively to receiver one or receiver two with probability $`1-p`$ each and send it to neither with the remaining probability. Each unserved receiver gets a zero and a loss flag. This gives the required extension, which also survives local degradation of the report to any imperfect detector. Thus for perfect reports $`p\lt1/2`$ is exactly the arbitrary-accuracy region, including the trivial $`p=0`$ case, even with zero internal T gates. The quantum capacity threshold follows from the [quantum erasure result of Bennett, DiVincenzo and Smolin](https://arxiv.org/abs/quant-ph/9701015). Section 2 accounts for repeated storage of the flags themselves.

**Uninformative reports.** When $`s=f`$, the report is independent and $`t_y=1-p`$. The [cold-channel extension](thermal_model.md#two-output-obstruction) applies if $`(1-p)^2+(1-p)\le1`$. Otherwise $`G\gt0`$. This gives the exact arbitrary-accuracy boundary $`p\lt(3-\sqrt5)/2`$ with unrestricted processing. The zero-T test $`H\lt1`$ is only sufficient. For example, at $`p=0.30`$ the uninformative report gives $`H\approx1.126`$, yet ignoring reports and using the [dual-rail repetition archive](thermal_inner_codes.md#4-repetition-inner-codes-and-their-exact-boundary) works since $`(1-p)^3\gt p`$.

**Worked comparison.** Take $`p=2/5`$. For $`s=19/20`$ and $`f=1/100`$ we get $`w_1=193/500`$, $`w_0=307/500`$ and $`r_0=10/307`$. Conditional on a zero report, the nonidentity probability is $`q=15/614\lt1/40`$. Its entropy is $`h_2(q)+q\log_2 3\lt9/40`$ by $`h_2(q)\le q\log_2(\mathrm e/q)`$, $`40\mathrm e\lt128`$ and $`\log_2 3\lt2`$. Using at most two bits on a one report gives

```math
H\le\frac{193}{500}\,2+\frac{307}{500}\,\frac9{40}
=\frac{18203}{20000}\lt1 .
```

Direct evaluation gives $`H\approx0.897277`$ bits. At this loss rate the charged test succeeds whenever $`\mathrm{Var}(r_Y)\gt1/25`$. The same loss rate with $`s=f`$ gives $`(1-p)^2+(1-p)=24/25`$. One wait then forces $`e_\diamond\ge1/4`$ for one logical qubit. These are hypothetical detector parameters. Actual device claims require the joint loss and report law and the specified restoration behavior.

## 6. Exact thresholds for imperfect reports

In the two families below, arbitrary accuracy for every finite duration is possible exactly when $`G\gt0`$, allowing unrestricted counted processing. For $`G\le0`$, including equality, one wait forces half-diamond error at least $`1/4`$ for one qubit at every width.

| Family | Arbitrary accuracy | Error floor |
|---|---|---|
| Balanced reports $`w_0=w_1=1/2`$ at $`p=2/5`$, with $`1/2\le s\le1`$ and $`f=(5-4s)/6`$ | $`s\gt3/4`$ | $`s\le3/4`$ |
| Fixed detector $`s=3/4`$, $`f=1/3`$ | $`p\lt2/5`$ | $`p\ge2/5`$ |

**One extension at both thresholds.** At $`p=2/5`$, $`s=3/4`$, $`f=1/3`$, the reports are balanced and $`(t_0,t_1)=(4/5,2/5)`$. To give two receivers identical marginal channels, use one Kraus operator $`A_{yz}`$ per ordered report pair $`(y,z)`$ and a separate Kraus operator $`B_y`$ with reports $`(y,y)`$. Append the indicated classical reports to these two-carrier outputs.

```math
\begin{aligned}
P&=\frac1{24}\begin{pmatrix}1&11\\11&1\end{pmatrix},\\
A_{yz}&=\sqrt{P_{yz}}\left[|00\rangle\langle0|+
(t_y|10\rangle+t_z|01\rangle)\langle1|\right],\\
B_y&=\sqrt{w_y t_y(1-t_y)}\,|11\rangle\langle1|.
\end{aligned}
```

Trace out the second receiver. In report sector $`y`$, the input $`|0\rangle\langle0|`$ gives $`w_y|0\rangle\langle0|`$ and $`|0\rangle\langle1|`$ gives $`w_y t_y|0\rangle\langle1|`$, with the adjoint formula for the other coherence. For $`|1\rangle\langle1|`$, the excited mass is $`w_y t_y^2+w_y t_y(1-t_y)=w_y t_y`$. The ground masses are

```math
\left(\sum_z P_{yz}t_z^2\right)_{y=0,1}
=(1/10,3/10)=(w_y(1-t_y))_{y=0,1}.
```

This gives precisely the channel in Section 1. Symmetry gives the same marginal for the second receiver. The Kraus form ensures complete positivity and the marginal calculation ensures trace preservation. The two-output bound in Section 5 now applies.

**Balanced reports.** Substitution gives $`G=[16(s-1/2)^2-1]/25`$. Above $`s=3/4`$ this is positive, so Section 3 applies. For $`1/2\le s\le3/4`$ let each receiver retain its boundary report with probability $`4(s-1/2)`$ and substitute a fair bit otherwise. This produces the specified $`s,f`$ on each output and preserves the obstruction. Swapping the two report labels extends the result to inverted reports, giving feasibility exactly when $`\lvert s-1/2\rvert\gt1/4`$.

**Fixed detector.** At $`p=2/5`$ we have $`G=0`$. Each $`w_y t_y^2=(1-p)d(y\mid0)t_y`$ decreases with $`p`$ since the posterior survival $`t_y`$ decreases. Below the threshold $`G\gt0`$, so Section 3 applies for $`p\gt0`$ and the carrier is noiseless for $`p=0`$. For $`p\ge2/5`$, independently replace each receiver's output with probability $`(p-2/5)/(3/5)`$ by a zero carrier and a fresh report equal to one with probability $`3/4`$. This raises the loss probability to $`p`$ while preserving both detector parameters and the extension.

**Zero internal T gates.** On the balanced line at $`s=99/100`$, $`f=13/75`$, the [finite checks](../verification/verify_flagged_loss.py) give $`0.989\lt H\lt0.990`$ bits by exact rational comparison of $`2^{1000H}`$ with integer powers of two. Hence Section 2 gives zero internal T gates at polynomial width. The exact zero-T boundary for this family and the unrestricted feasibility boundary for general imperfect reports remain open.
