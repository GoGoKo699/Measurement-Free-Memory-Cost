# Cold memory from finite stabilizer inner codes

## Result and scope

A cold memory can defer all conditional corrections to readout by storing each wait's loss flags and syndromes as one [binary codeword](#36-protecting-each-history-word-with-a-binary-code). For a fixed $`[[q,\ell]]`$ stabilizer inner code, this works whenever

```math
\mathcal I=\ell-H(L\mid S,s)>0.
```

Here $`L`$ is the decoded logical Pauli label, $`S`$ the dual-rail loss pattern and $`s`$ the inner syndrome in the design ensemble below. For $`k`$ logical qubits, $`D`$ physical noise layers and half-diamond error at most $`\epsilon`$, the circuit uses

```math
m_T=0,\qquad n=O\!\left(D[k+\ln(D/\epsilon)]\ln(2D)\right).
```

At fixed payload and accuracy this is $`O(D\log^2 D)`$ noisy qubits. At fixed duration the width grows at most linearly in $`k+\ln(1/\epsilon)`$. The constants depend on the channel, inner code and positive entropy gap.

The [thermal model](thermal_model.md) has zero equilibrium excitation $`\tau=0`$ here. All persistent records and work wires count toward width. Between independent noise layers the circuit uses only ideal global Clifford gates and resets to $`|0\rangle`$. No measurement, feedforward, postselection or protected classical memory is required.

The [cold archive chapter](cold_archive.md) supplies a deterministic stationary record circuit and a native-channel data proof in a quantitative weak-noise range. This chapter extends the sufficient noise region using an offline choice of data Pauli frames. Averaging selects a fixed schedule. Efficiently finding one and determining where identity frames suffice are separate questions. The [thermal converse chapter](thermal_converses.md) gives the separate limitations and remaining gaps.

For computational-basis repetition inner codes, a positive gap exists at some finite length exactly when

```math
\boxed{a^4\gt b(1-b).}
```

This is an exact positivity boundary for that repetition family. The underlying dephrasure coherent-information formula and repetition threshold are established channel results of Leditzky, Leung, and Smith [2]. The additional statement here is their realization as a repeated memory with noisy internal flags and syndromes, explicit physical chronology, and polynomial width. Section 6 also gives an exact finite certificate that a Steane inner code improves the conditional hashing rate at one parameter point.

## 1. The flagged Pauli design ensemble

Write the cold one-qubit channel as

```math
\mathcal E\!\begin{pmatrix}\rho_{00}&\rho_{01}\\\rho_{10}&\rho_{11}\end{pmatrix}
=\begin{pmatrix}\rho_{00}+(1-b)\rho_{11}&a\rho_{01}\\
a\rho_{10}&b\rho_{11}\end{pmatrix},
\qquad 0\lt a^2\le b\le1.
```

Thus $`b=e^{-\Delta/T_1}`$ and $`a=e^{-\Delta/T_2}`$ in the conventions of the thermal model. Set

```math
p=1-b,\qquad t=\frac{a^2}{b},\qquad z=\frac{1-t}{2}.
```

All entropies use bits; $`\ln`$ denotes the natural logarithm. Let $`\mathcal Z_t`$ multiply off-diagonal matrix elements by $`t`$, and let $`\mathcal R_0(\rho)=|0\rangle\langle0|\mathrm{Tr}\rho`$.

Encode a source qubit and a blank flag wire by the Clifford map

```math
|x\rangle|0\rangle\longmapsto|x,1\oplus x\rangle.
```

After one physical noise layer on both rails, invert this encoding. Direct calculation gives the exact source-and-flag channel

```math
b\,\mathcal Z_t(\rho)\otimes|0\rangle\langle0|
+p\,\mathcal R_0(\rho)\otimes|1\rangle\langle1|.
```

The loss probability is input independent. Without additional dephasing this is the standard conversion of amplitude damping to a flagged erasure by dual rail [1].

Apply a Pauli $`P`$ to the source immediately before encoding, and undo $`P`$ immediately after decoding. Averaging over the four matched choices leaves the surviving dephasing channel unchanged and replaces the flagged output by $`I/2`$. The averaged instrument therefore has six local symbols:

| Loss flag | Source Pauli | Joint probability |
|---|---|---:|
| 0 | $`I`$ | $`(b+a^2)/2`$ |
| 0 | $`Z`$ | $`(b-a^2)/2`$ |
| 1 | each of $`I,X,Y,Z`$ | $`p/4`$ |

Choose these frames independently for each source site and noise layer in the **design ensemble**. The flagged Pauli symbols are then independent across sites and layers. They describe an average of complete physical circuits, not a claim that each selected native circuit is Pauli noise. Section 3 fixes one complete schedule using Bell fidelity and then proves the reference-system guarantee for that schedule.

## 2. A finite inner-code criterion

Fix a finite $`[[q,\ell]]`$ stabilizer code with $`1\le\ell\le q`$, and fix its Clifford encoder and inverse. For one block of $`q`$ source sites, apply the distribution in Section 1 and then decode the inner code. Let

- $`S\in\{0,1\}^q`$ be the loss pattern;
- $`s\in\{0,1\}^{q-\ell}`$ be the decoded inner syndrome;
- $`L\in\mathbb F_2^{2\ell}`$ be the Pauli label on the decoded payload;
- $`Y=(S,s)`$ be the available side information.

These variables have a finite, input-independent joint distribution in the design ensemble. Logical labels are defined by the fixed decoder, before any syndrome-dependent correction. Changing the logical representative by a deterministic function of $`Y`$ does not change $`H(L\mid Y)`$.

**Theorem 1 — finite inner-code archive.** Suppose

```math
\mathcal I=\ell-H(L\mid Y)>0.
```

For every $`k,D\ge1`$ and $`0<\epsilon<1/2`$, there exist a fixed outer stabilizer code, a fixed Clifford/reset storage schedule and a final recovery with

```math
\begin{aligned}
m_T&=0,\qquad e_\diamond:=\frac12\|\Lambda-\mathrm{id}_{2^k}\|_\diamond\le\epsilon,\\
n&=\begin{cases}
O\!\left(D[k+\ln(D/\epsilon)]\ln(2D)\right),&0\lt b\lt1,\\
O\!\left(D[k+\ln(D/\epsilon)]\right),&b=1.
\end{cases}
\end{aligned}
```

The guarantee includes arbitrary input-reference states. The constants need not stay bounded as $`\mathcal I\downarrow0`$ or the channel parameters approach an excluded endpoint.

### 2.1 Conditional typical sets

Take $`N`$ independent inner blocks and write $`M=\ell N`$ for the number of outer physical qubits. Fix $`0<\eta<\mathcal I`$. For each side-information string $`y^N`$, use the candidate set

```math
\mathcal T(y^N)=\left\{l^N:
-\log_2 P(l^N\mid y^N)
\le N[H(L\mid Y)+\eta]\right\},
```

restricted to nonzero conditional probabilities. Each candidate has conditional probability at least $`2^{-N[H(L\mid Y)+\eta]}`$, so

```math
|\mathcal T(y^N)|\le2^{N[H(L\mid Y)+\eta]}.
```

On the support of the fixed finite distribution, the variable $`W=-\log_2P(L\mid Y)`$ is bounded and has mean $`H(L\mid Y)`$. A bounded-variable concentration inequality gives

```math
\Pr\{L^N\notin\mathcal T(Y^N)\}\le e^{-cN}
```

for a constant $`c>0`$. For example, if the range of $`W`$ has length $`B>0`$, take $`c=2\eta^2/B^2`$. If $`B=0`$, the failure probability is zero and any positive $`c`$ is valid.

### 2.2 An outer stabilizer code

Choose a uniformly random $`[[M,k]]`$ outer stabilizer code, with $`M\ge k`$. For a fixed nonzero difference $`v`$ of two Pauli labels, symplectic transitivity gives

```math
\Pr\{v\in S_{\mathrm{out}}^\perp\}
=\frac{2^{M+k}-1}{4^M-1}\le2^{k-M}.
```

Thus the expected probability that another conditional-typical candidate has the true error's outer syndrome is at most

```math
2^{k-M+N[H(L\mid Y)+\eta]}
=2^{k-N(\mathcal I-\eta)}.
```

Treating differences that are harmless outer stabilizers as failures only weakens this upper bound. A decoder that chooses the unique candidate when one exists therefore has average one-round failure at most

```math
e^{-cN}+2^{k-N(\mathcal I-\eta)}.
```

The same outer code is used at every round. Sum the failure bounds over all $`D`$ rounds before fixing the code; the averaging argument then selects one code with that total bound. Neither an independent code at each round nor an internal decoding operation is required.

Reserve half the error budget for reading the archive. For the data with ideal records, choose

```math
\delta=\left(\frac{\epsilon}{2^{k+1}}\right)^2,
\qquad
N=\left\lceil\max\left\{
\frac{k}{\ell},\,
\frac{\ln(2D/\delta)}c,\,
\frac{k+\log_2(2D/\delta)}{\mathcal I-\eta}
\right\}\right\rceil.
```

Each term in the one-round failure bound is then at most $`\delta/(2D)`$. The total failure probability in the design ensemble is at most $`\delta`$, with $`N=O(k+\ln(D/\epsilon))`$ for the fixed channel and inner code.

## 3. Physical schedule, records, and quantum error

### 3.1 Chronology in each control gap

Initially encode $`k`$ logical qubits into the $`M=\ell N`$ outer qubits, encode the $`N`$ inner blocks, apply the first prescribed source Pauli frames, and dual-rail encode all $`qN`$ source qubits. The data occupies $`2qN`$ noisy wires.

After each of the first $`D-1`$ physical layers, perform this fixed sequence in the ideal control gap:

1. **Decode dual rail.** Invert all dual-rail encoders and undo that layer's prescribed source Pauli frames. Copy the $`qN`$ loss flags into fresh records, and reset every exposed flag wire to $`|0\rangle`$.
2. **Decode the inner blocks.** Invert their Clifford encoders. Copy the $`(q-\ell)N`$ inner syndrome bits into fresh records, and reset all these exposed syndrome wires to $`|0\rangle`$. The $`M`$ payload wires retain the raw Pauli $`L`$; no conditional correction is applied.
3. **Copy the cumulative outer syndrome.** Use the outer Clifford decoder to expose its $`M-k`$ syndrome wires, copy them to fresh records, and apply the outer encoder to restore the encoded layout while retaining the copied syndrome in its record. Do not reset these exposed outer syndrome wires: the purpose is to retain the accumulated outer Pauli frame.
4. **Re-encode for the next layer.** Re-encode the inner blocks using their reset syndrome wires, apply the next prescribed source Pauli frames, and dual-rail encode using the reset flag wires. For $`b<1`$, finish refreshing older records, encode the new history word as in Section 3.6 and prepare all live cells in the two-block form of Section 3.3 before the next wait. For $`b=1`$, keep the copied bits directly.

Each copied record is explicitly dephased at birth. One reusable scratch qubit suffices: CNOT the copied bit into the scratch wire and reset the scratch wire. Copying an inner syndrome and resetting its source already induces the same dephasing. This is a fixed replacement operation, with no outcome observed by the controller. Records subsequently remain classical, may be correlated with the data and reference, and never control the data before the endpoint.

Both reset steps are necessary. A retained loss flag or inner syndrome would otherwise enter the next encoder as a nonblank ancilla and change the claimed one-round channel. By contrast, preserving the outer syndrome state retains the cumulative Pauli trajectory needed for deferred recovery.

After the final layer, the unrestricted endpoint extracts the final flags and syndromes directly. No archive is needed for this last set.

### 3.2 Endpoint recovery

On each trajectory of the Pauli design ensemble, the outer data acquires a raw Pauli vector $`L_j`$ in round $`j`$. Inner syndrome extraction and reset have this same effect even when the payload already has an accumulated outer Pauli error: a decoded physical Pauli factors into a payload Pauli and an ancilla Pauli, independently of the payload state.

Let $`\sigma_j`$ be the cumulative outer syndrome, with $`\sigma_0=0`$. The endpoint forms

```math
\sigma_j\oplus\sigma_{j-1}
=\mathrm{syn}_{\mathrm{out}}(L_j).
```

Together with $`Y_j=(S_j,s_j)`$, this identifies the round's error whenever the conditional-typical decoder succeeds. The endpoint removes the product of the recovered Pauli errors and decodes the outer code. All nonlinear candidate selection, record zero-testing, and conditional corrections occur here. No internal computation of a syndrome-dependent logical representative is hidden in the construction.

### 3.3 One record construction for all fixed cold channels

A [stationary two-block cell](cold_archive.md#3-a-stationary-deterministic-classical-record) holds one coded bit for any fixed $`0\lt b\lt1`$. The linked construction gives a binary $`r\times r`$ matrix $`A`$ for $`r\ge10`$ with $`I+A`$ invertible and $`\mathrm{wt}(v)+\mathrm{wt}(Av)\ge r/10`$ whenever $`v\ne0`$. Initialize $`v=0`$ for a zero and $`v=e_1`$ for a one. Compute $`Av`$ into a reset block before each wait. After noise acts on both blocks, XOR the scratch into the record, apply $`(I+A)^{-1}`$ and reset the scratch. These operations use only CNOTs, swaps and resets.

Zero is stable. For any nonzero entering word the probability of reaching zero in one refresh is

```math
p^{\mathrm{wt}(v\oplus Av)}
(p^2+b^2)^{\mathrm{wt}(v\wedge Av)}
\le e^{-\kappa_b r/10},\qquad
\kappa_b=-\tfrac12\ln(p^2+b^2)>0.
```

Indeed $`p\le\sqrt{p^2+b^2}`$ and the XOR weight plus twice the AND weight equals the total weight of the two blocks. The estimate holds conditional on all earlier refreshes. Completing the last refresh at readout and testing whether the word is nonzero gives bit error at most $`D e^{-\kappa_b r/10}`$. At $`b=1`$ computational-basis records are exact.

### 3.4 Exact history accounting and fixed schedules

Each of the $`D-1`$ intermediate rounds produces one word of length

```math
d=\underbrace{qN}_{\text{dual-rail flags}}
+\underbrace{(q-\ell)N}_{\text{inner syndrome}}
+\underbrace{(\ell N-k)}_{\text{outer syndrome}}
=2qN-k.
```

First suppose these words reach the decoder intact. Every successful trajectory of Section 3.2 recovers the input exactly. The failure bound in Section 2.2 therefore gives average Bell infidelity at most $`\delta`$. Bell fidelity is linear in the channel, so one complete schedule of source frames has $`1-F_e(\Lambda_{\rm ideal})\le\delta`$ for the chosen outer code. Fix that schedule before storage. The normalized Choi-state bound and the pure-state trace-distance bound give

```math
\frac12\|\Lambda_{\rm ideal}-\mathrm{id}_{2^k}\|_\diamond
\le2^k\sqrt{1-F_e(\Lambda_{\rm ideal})}\le\epsilon/2.
```

The schedule uses the native channel and no runtime random key. At $`D=1`$ the endpoint reads the only word directly, so $`n=2qN`$ suffices. At $`b=1`$ one wire per archived bit gives $`n\le2qN+(D-1)d+1`$ including the reusable dephasing scratch.

### 3.5 Sharper accounting by classical-history coupling

Every birth word is explicitly dephased. The data never consult the stored words, so the ideal and physical histories can share the same birth words and conditional data-reference states. Only the words supplied to the final decoder can differ. If the chance of any discrepancy is at most $`\epsilon/2`$ conditional on each true history, the two recovered outputs coincide on the matched part and have trace distance at most one on the rest. This holds for every input and reference, giving

```math
\tfrac12\|\Lambda-\Lambda_{\rm ideal}\|_\diamond\le\epsilon/2.
```

The triangle inequality now gives the target error. Thus the archive needs error probability $`\epsilon/2`$ even though the data require a much smaller Bell infidelity.

### 3.6 Protecting each history word with a binary code

For $`0\lt b\lt1`$, use a binary linear code of length $`B\ge4d`$, dimension $`d`$ and minimum distance at least $`\lceil B/8\rceil`$. For a uniform binary generator matrix the expected number of nonzero messages with output weight below $`B/8`$ is at most $`2^{d-B[1-h_2(1/8)]}\lt1`$, where $`h_2`$ is binary entropy in bits. A matrix avoiding such messages has full rank. Fix one in systematic form.

Reset the new cells. Copy and dephase one birth bit on the first wire of each of the first $`d`$ cells. Initialize the remaining $`B-d`$ bits by CNOTs. Each cell uses the two blocks of Section 3.3 with

```math
r=\left\lceil\max\{10,\,10\ln(64D)/\kappa_b\}\right\rceil .
```

Each coded bit has error probability at most $`1/64`$. Conditional on the birth word, cells use independent noise and disjoint refresh registers. Nearest-word decoding succeeds with fewer than $`B/16`$ errors. Binomial domination and the relative-entropy bound give conditional word failure at most $`e^{-c_{\rm rec}B}`$, where

```math
c_{\rm rec}=\tfrac1{16}\ln 4+\tfrac{15}{16}\ln(20/21)\gt0,\qquad
B=\left\lceil\max\{4d,\ln(2D/\epsilon)/c_{\rm rec}\}\right\rceil.
```

A union bound over the $`D-1`$ archived words gives the $`\epsilon/2`$ allowance in Section 3.5. Counting all future word slots, cell scratch and the reusable dephasing wire proves Theorem 1 with

```math
n\le 2qN+2rB(D-1)+1=O\!\left(D[k+\ln(D/\epsilon)]\ln(2D)\right).
```

**A bare-qubit handoff under pure damping.** Fix $`p=1-b\lt1/2`$ with $`p\gt0`$, store one logical qubit for $`h`$ waits, and choose $`p\lt u\lt1/2`$. A fixed $`[[m,1]]`$ stabilizer code and $`m`$ dual-rail pairs give a schedule with

```math
n\le C h m\ln(2h),\qquad m_T=0,\qquad
e_\diamond\le C' h e^{-c m}.
```

In each gap unpack the rails, apply the inverse stabilizer encoder, and copy the $`m`$ loss flags and $`m-1`$ stabilizer syndrome bits. Reset the exposed ancillas, then Clifford-encode the bare data qubit for the next wait. The word goes to the classical archive above, with $`B=4(2m-1)`$. The final wait's word is read directly.

Averaged over random stabilizer codes, the probability that the erased set supports a nonidentity normalizer Pauli is at most

```math
\Pr\{\mathrm{Bin}(m,p)\gt um\}+2^{1-(1-2u)m}.
```

Indeed, a fixed nonzero Pauli belongs to the normalizer with probability $`(2^{m+1}-1)/(4^m-1)\le2^{1-m}`$, and a set of at most $`um`$ erasures contains at most $`4^{um}-1`$ nonidentity labels. Fix one code with at most this average failure probability. The same code serves all waits.

On every other mask, distinct Pauli errors on the erased sites have distinct stabilizer syndromes. Expand each Kraus operator of the native replacement on those sites in their Pauli basis. In any given syndrome branch all surviving terms give the same known logical Pauli on the exposed qubit, up to scalar factors. This holds on arbitrary data entangled with a reference. The endpoint inverts the product of those logical Paulis when the words are read correctly. The erasure mask is input-independent even for entangled rail groups, so the union of bad masks has probability at most $`h`$ times the one-wait bound. Adding the archive word failures gives the stated half-diamond bound directly. This pure-damping argument uses identity source frames. The general finite-inner-code construction above retains its fixed-frame selection.

At $`p=1/8`$, a schedule of $`h\ge2`$ waits as above has $`h-1`$ internal handoffs. The [separate-processor bound](syndrome_processor.md) then upper-bounds the zero-T reliability exponent per site by $`O(1/h)`$ at fixed duration. The construction guarantees an exponent of $`\Omega(1/[h\ln(2h)])`$ as the width increases. [Five-qubit native erasure checks](../verification/thermal/README.md)

## 4. Repetition inner codes and their exact boundary

Take the computational-basis $`[[r,1]]`$ repetition code with codewords $`|0^r\rangle`$ and $`|1^r\rangle`$. Here $`r`$ denotes repetition length; it is independent of the record-block length used in Section 3. Use the CNOT decoder with wire 1 as logical output. For a physical Pauli $`X^uZ^v`$,

```math
s_i=u_i\oplus u_1\quad(2\le i\le r),\qquad
L_X=u_1,\qquad L_Z=\bigoplus_{i=1}^r v_i.
```

Conditioned on the loss pattern $`S`$, erased sites have independent uniform $`u_i,v_i`$, while surviving sites have $`u_i=0`$ and independent $`v_i\sim\mathrm{Bernoulli}(z)`$.

| Loss pattern | Conditional logical entropy $`H(L\mid S,s)`$ |
|---|---:|
| No site erased | $`h_2((1-t^r)/2)`$ |
| At least one erased and one surviving site | $`1`$ |
| All sites erased | $`2`$ |

The middle row also holds when the chosen logical output wire is erased. If wire 1 survives, then $`L_X=0`$. Otherwise choose any surviving wire $`j`$; the observed syndrome gives $`L_X=s_j`$. Thus $`S,s`$ determine the logical X label. At least one erased $`v_i`$ makes the phase parity exactly uniform, independently of the syndrome. The conditional entropy is exactly one bit, so this event contributes exactly zero to $`1-H(L\mid S,s)`$. Computing the deterministic X adjustment belongs to the endpoint; no adaptive internal choice of surviving wire is required.

When every site is erased, the $`r-1`$ syndrome differences leave $`u_1`$ uniform, and the phase parity is independently uniform. Averaging the three cases gives

```math
I_r:=1-H(L\mid S,s)
=b^r\left[1-h_2\left(\frac{1-t^r}{2}\right)\right]-p^r.
```

Every fixed $`r`$ with $`I_r>0`$ meets Theorem 1. At $`r=1`$, this is the elementary dual-rail criterion

```math
2(1-b)+b\,h_2\left(\frac{1-a^2/b}{2}\right)<1.
```

**Proposition 2 — exact repetition-family positivity.** Some finite repetition length has $`I_r>0`$ if and only if $`a^4\gt b(1-b)`$.

**Proof.** The binary-entropy series gives, for $`0\le x\le1`$,

```math
1-h_2\left(\frac{1-x}{2}\right)
=\frac1{\ln2}\sum_{j\ge1}\frac{x^{2j}}{(2j-1)(2j)}.
```

Keeping its first term gives the lower bound below. For the upper bound use $`x^{2j}\le x^2`$ and the coefficient sum at $`x=1`$:

```math
\frac{x^2}{2\ln2}
\le1-h_2\left(\frac{1-x}{2}\right)\le x^2.
```

Consequently,

```math
\frac{(bt^2)^r}{2\ln2}-p^r
\le I_r\le(bt^2)^r-p^r.
```

If $`bt^2\le p`$, no length has positive score. If $`bt^2\gt p>0`$, every positive integer satisfying

```math
r>\frac{\ln(2\ln2)}{\ln[a^4/(b(1-b))]}
```

has positive score. If $`p=0`$, the assumed $`a>0`$ makes length one positive. Since $`bt^2=a^4/b`$, these cases prove the statement.

This proposition is a family-specific result, not a converse for arbitrary stabilizer inner codes or arbitrary memories with no internal T gates. The repetition criterion alone leaves the band

```math
1-b\lt a^2\le\sqrt{b(1-b)}
```

within the unrestricted cold feasibility region where the physical constraint $`a^2\le b`$ also holds. Parts of this band are already covered by other sufficient constructions; the figure shows their union. The remaining gap is not resolved by a general principle equating positive capacity with storage using no internal T gates: arbitrary encoding and recovery do not themselves supply a repeatable Clifford-only protocol or a deferred Pauli frame. For pure amplitude damping, $`a^2=b`$, Proposition 2 reduces to $`b>1/2`$.

![Cold-channel sufficient construction regions and unrestricted feasibility boundary](../verification/thermal/figures/cold_memory_regions.png)

The repetition curve marks the exact positivity boundary of Proposition 2. The gap to the unrestricted boundary is not labeled as an impossibility result for other inner codes.

## 5. An analytic point beyond the elementary hashing tests

Take

```math
b=\frac9{10},\qquad a^2=\frac8{25},\qquad t=\frac{16}{45}.
```

The native Pauli-twirled hashing score $`1-H(P_{\mathrm{twirl}})`$ is approximately $`-0.0265211986210579`$, with

```math
P_{\mathrm{twirl}}=\left(
\frac{1+2a+b}{4},\frac{1-b}{4},\frac{1-b}{4},\frac{1-2a+b}{4}
\right).
```

The one-block dual-rail score is also negative, but the first positive repetition length is three:

| Repetition length | $`I_r`$, bits per inner block |
|---:|---:|
| 1 | $`-0.0161035221963507`$ |
| 2 | $`-0.000636846323591781`$ |
| 3 | $`+0.0000628285755892471`$ |

The positive sign needs no floating-point entropy calculation. Here

```math
\frac{a^4}{b(1-b)}=\frac{256}{225},\qquad
\left(\frac{256}{225}\right)^3>\frac75>2\ln2.
```

The inequality $`\ln2<7/10`$ follows from

```math
e^{7/10}>1+\frac7{10}+\frac{(7/10)^2}{2}
+\frac{(7/10)^3}{6}>2.
```

The entropy lower bound therefore proves $`I_3>0`$; numerically it already gives $`I_3\ge0.0000624705107543691`$.

Minimality also has a rational certificate. For $`0\le x<1`$, bounding every series coefficient after the first by $`1/12`$ gives

```math
1-h_2((1-x)/2)
\le\frac{x^2/2+x^4/[12(1-x^2)]}{\ln2}.
```

Use $`\ln2>2(1/3+1/81)>69/100`$ and substitute $`x=(16/45)^r`$. The resulting rational upper bound on $`I_r`$ is strictly negative for $`r=1,2`$. The [repetition verifier](../verification/thermal/repetition_extension.py) checks these exact inequalities and enumerates the partial-erasure conditional distributions, including erased logical output wires.

Each length-three block uses six physical rails per noise layer. The small positive entropy gap affects the theorem's constants; this example establishes a strict extension of the sufficient region, rather than a small practical block size at high accuracy.

## 6. A certified Steane rate improvement

The same criterion applies to finite codes beyond repetition. At the parameter point in Section 5, use the standard $`[[7,1,3]]`$ Steane code [3], with stabilizer generators

```math
XXXXIII,\quad XXIIXXI,\quad XIXIXIX,\quad
ZZZZIII,\quad ZZIIZZI,\quad ZIZIZIZ
```

and logical representatives $`\overline X=XXXXXXX`$ and $`\overline Z=ZZZZZZZ`$. Exact probability enumeration and rational logarithm bounds certify

```math
\frac{164603598007}{10^{15}}
\le 1-H(L\mid S,s)
\le\frac{164603598019}{10^{15}}.
```

Thus the score is strictly positive. The relevant conditional hashing rate per dual-rail source site is $`\mathcal I/q`$. Comparison with length-three repetition gives

| Inner code | Certified score per inner block | Approximate score per dual-rail source site |
|---|---:|---:|
| Length-three repetition | $`[0.000062828575588,\ 0.000062828575590]`$ | $`0.0000209428585297`$ |
| Steane $`[[7,1,3]]`$ | $`[0.000164603598007,\ 0.000164603598019]`$ | $`0.0000235147997161`$ |

The certified relative rate gain lies between $`12.280755187\%`$ and $`12.280755200\%`$. This compares asymptotic conditional hashing rates. It does not assert the same percentage decrease in finite-memory width, whose constants also depend on concentration and decoding reliability. Rates per physical noisy qubit are half the displayed source-site rates because each source has two rails.

The [exact Steane verifier](../verification/thermal/steane_rate_certificate.py) uses local symbol numerators $`122,58,5,5,5,5`$ over $`200`$. The seven-site probability distribution therefore has exact denominator

```math
200^7=12800000000000000.
```

After grouping, only twenty distinct entropy terms remain. Each logarithm is enclosed using a rational atanh series with an explicit remainder bound, followed by directed rational rounding. The displayed intervals and rate comparison are recorded in the [saved certificate](../verification/thermal/expected/steane_rate_certificate_results.json); their signs do not depend on floating-point logarithms. The [finite-code enumerator](../verification/thermal/finite_inner_code_scan.py) computes the same distribution for other specified stabilizer generators and logical representatives. A finite search over such codes is not a converse outside the tested examples.

## 7. Provenance and limits

Dual-rail conversion of amplitude damping to a flagged erasure is established [1]. The repetition expression above is the dephrasure coherent information studied in [2], equation (15); Appendix F gives the corresponding positivity threshold for weighted repetition inputs. In that paper's notation, the phase-flip probability is this chapter's $`z`$ and the erasure probability is this chapter's $`p`$. Its threshold

```math
p<\frac{(1-2z)^2}{1+(1-2z)^2}
```

becomes $`a^4\gt b(1-b)`$. Proposition 2 includes an elementary proof for the unweighted stabilizer repetition family used by this memory.

The memory statement combines the finite conditional-entropy criterion with repeated inner decoding, reset of both kinds of exposed ancillas, cumulative outer syndromes, stationary cold records, and offline frame selection. Its width includes every persistent flag, syndrome, record scratch block, and data wire. The exact Steane certificate is a finite additional rate witness, not a claim to an optimal code or a complete phase diagram.

All storage controls here are ideal operations in global gaps. Initial encoding and final recovery are unrestricted endpoints. The result supplies neither a noisy-gate threshold nor a geometrically local implementation, and does not settle polynomial-width storage with no internal T gates throughout every positive-capacity cold channel.

## References

1. R. Duan, M. Grassl, Z. Ji, and B. Zeng, “Multi-Error-Correcting Amplitude Damping Codes,” *2010 IEEE International Symposium on Information Theory*, 2672–2676 (2010). [DOI](https://doi.org/10.1109/ISIT.2010.5513648); [arXiv](https://arxiv.org/abs/1001.2356).
2. F. Leditzky, D. Leung, and G. Smith, “Dephrasure Channel and Superadditivity of Coherent Information,” *Physical Review Letters* **121**, 160501 (2018), equation (15) and Appendix F. [DOI](https://doi.org/10.1103/PhysRevLett.121.160501); [arXiv v3](https://arxiv.org/abs/1806.08327v3).
3. A. Steane, “Multiple-Particle Interference and Quantum Error Correction,” *Proceedings of the Royal Society A* **452**, 2551–2577 (1996). [DOI](https://doi.org/10.1098/rspa.1996.0136); [arXiv](https://arxiv.org/abs/quant-ph/9601029).
