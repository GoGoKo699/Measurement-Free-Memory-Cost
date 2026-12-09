# One million damping layers with 156 live qubits

At independent loss probability $`p=1/8`$, a fixed circuit stores one unknown qubit for $`D=10^6`$ waits with half-diamond error below **0.082790**. It uses **73 quantum excitations on 146 rail sites, at most 156 live qubits, and at most 3,096 T or T† gates in each internal gap**. All fresh work qubits start in the computational zero state. The circuit retains no syndrome or flag across a wait.

The [32-excitation benchmark](rail_benchmark.md) minimizes the number of excitations at a target error of $`0.1`$. The circuit here uses more excitations to reduce both the site count and the prescribed gate budget. The following are certified upper bounds for particular circuits.

| Circuit | Excitations | Rail sites | Live qubits | T/T† per gap | Half-diamond error |
|---|---:|---:|---:|---:|---:|
| Protected estimate at the minimum excitation count | 32 | 2,048 | 4,096 | 40,664 | $`\lt 0.090901246`$ |
| Unequal five-qubit blocks | 73 | 146 | 156 | 3,096 | $`\lt 0.082790`$ |
| Three complete levels of five-qubit blocks | 125 | 250 | 260 | 5,332 | $`\lt 6.581\times10^{-7}`$ |

The building blocks are the five-qubit perfect code of [Laflamme et al.](https://arxiv.org/abs/quant-ph/9602019) and the dual-rail conversion of amplitude damping to flagged erasure used by [Duan, Grassl, Ji and Zeng](https://arxiv.org/abs/1001.2356). The calculations below specify the finite tree, its fixed measurement-free recovery circuit and its error over repeated noise layers. Every site experiences the same damping at each wait. Every gate in an internal gap is ideal, and only T and T† are charged. The initial encoder and final decoder are unrestricted. [Storage model](model.md) · [Damping model](thermal_model.md) · [Exact verifier](../verification/thermal/compact_dual_rail.py)

## 1. A loss flag on two rails

Encode a qubit by $`|x\rangle\mapsto |x,1-x\rangle`$. Independent pure damping on the two sites preserves that encoded state with probability $`1-p`$ and replaces it by the vacuum with probability $`p`$. In the loss branch the data are traced out. This holds with an arbitrary reference because the no-loss Kraus operator is scalar on the one-excitation subspace and the two one-loss Kraus operators trace out the rail position. The flag probabilities across disjoint pairs are consequently independent, even for entangled inputs.

After the wait, apply CNOT from the first rail to the second and then X to the second. A surviving pair becomes the original qubit and a zero flag. The vacuum becomes a zero qubit and a one flag. Thus each leaf of the code tree supplies a qubit and a known-basis erasure bit, using its original two sites.

## 2. Correcting two flagged children

Use the stabilizer generators and logical operators

```math
g_1=XZZXI,\quad g_2=IXZZX,\quad
g_3=XIXZZ,\quad g_4=ZXIXZ,\qquad
\bar X=XXXXX,\quad \bar Z=ZZZZZ .
```

Choose a fixed Clifford decoder mapping these generators to $`Z`$ on four syndrome wires and the logical representatives to $`X,Z`$ on the fifth wire. If the block suffered a Pauli $`E`$, its syndrome bits are $`s_a=[E,g_a]_{\rm sp}`$. The symplectic bracket is zero for commuting Paulis and one for anticommuting Paulis. Its residual data Pauli has X exponent $`[E,\bar Z]_{\rm sp}`$ and Z exponent $`[E,\bar X]_{\rm sp}`$. Copy each syndrome wire to a clean scratch bit with CNOT and reset the copy. This dephases the syndrome without a measurement or an external record. [Five-qubit decoder and single-error syndromes](coherent_recovery.md)

On each pair of positions $`i,j`$, the 16 Pauli labels have distinct four-bit syndromes. Indeed, the 15 nonidentity single-site errors have distinct nonzero syndromes, so a nonidentity Pauli supported on at most two sites cannot have zero syndrome. The syndrome map on a given pair is therefore an invertible binary linear map. For either residual data exponent, let $`L_{ij}(s)`$ be its linear form on the syndrome, obtained by inverting that map. For a singleton $`i`$, use the extension $`L_i=L_{ij}`$ for the first other position $`j`$ in index order. The choice agrees with every error supported at $`i`$.

Write $`e_i=1`$ when child $`i`$ is flagged. For each correction exponent compute a bit in a classical accumulator using

```math
u(e,s)=\bigoplus_{i=1}^5 e_i L_i(s)
\;\oplus\!\bigoplus_{1\le i\lt j\le5}
 e_i e_j\big[L_{ij}(s)\oplus L_i(s)\oplus L_j(s)\big].
```

It is zero when no child is flagged, equals $`L_i(s)`$ for a singleton, and equals $`L_{ij}(s)`$ for a pair. Apply the two accumulated bits to the bare data by controlled X and controlled Z. Any channel confined to the flagged children has Kraus operators expandable in Paulis on those positions. For at most two flags the distinct Pauli terms produce distinct syndromes. After dephasing, the circuit reverses the residual Pauli separately on every term, recovering the exact input, including its entanglement with a reference.

The parent flag is one whenever at least three children were flagged. On such a mask the circuit still outputs a qubit. Its local noise may be arbitrary. At the next node, each flagged child can therefore be treated as one damaged location. Induction on the tree shows that a zero root flag guarantees exact recovery. This argument conditions on the physical loss mask, whose probability is independent of the payload. It also applies when damaged child blocks share input entanglement, since the conditional operations act locally on their respective children.

## 3. An unequal tree at the million-wait target

For five independent child flags with probabilities $`x_1,\ldots,x_5`$, define the parent probability

```math
Q(x_1,\ldots,x_5)=
\sum_{\substack{S\subseteq\{1,\ldots,5\}\\|S|\ge3}}
\prod_{i\in S}x_i\prod_{j\notin S}(1-x_j).
```

Use three sizes of block. Each has the same five-qubit code and the same decoder.

| Block | Five children | Rail pairs | Five-qubit decoding nodes |
|---|---|---:|---:|
| $`A`$ | Five bare rail pairs | 5 | 1 |
| $`B`$ | Two bare rail pairs and three $`A`$ blocks | 17 | 4 |
| Root | One $`A`$ block and four $`B`$ blocks | 73 | 18 |

The exact rational calculation at $`p=1/8`$ gives

```math
\begin{aligned}
q_A&=Q(p,p,p,p,p)=263/16384,\\
q_B&=Q(p,p,q_A,q_A,q_A)=128196558781/140737488355328,\\
q_{73}&=Q(q_A,q_B,q_B,q_B,q_B)\lt 8.278908\times10^{-8}.
\end{aligned}
```

After each internal recovery, reset the other sites to zero and re-encode the root qubit by the inverse Clifford tree and the rail isometries. This returns every run to the code at the next noise entrance. For each wait the logical channel is a mixture of identity with weight $`1-q_{73}`$ and a channel of total weight $`q_{73}`$. Over $`D`$ waits the history with all zero root flags gives identity. Every other history still gives a trace-preserving channel when conditioned on its data-independent mask. Thus the total half-diamond error is at most $`1-(1-q_{73})^D\le Dq_{73}\lt0.082790`$. Every recovery is executed on every run.

## 4. Fixed gate slots and live width

Each linear form of the four syndrome bits is a parity computed by CNOTs into a reusable scratch bit. The five singleton terms for both data exponents cost at most ten Toffoli gates. For each of the ten pairs compute $`e_i e_j`$ once into a clean bit, then use it and the two respective syndrome parities to update the two accumulators. The ten products and twenty updates cost at most thirty Toffolis. Reset each temporary after its last use.

The five-input threshold costs three more Toffolis. Write

```math
M(a,b,c)=a\oplus[(a\oplus b)(a\oplus c)] .
```

This three-bit majority uses one Toffoli and Clifford gates. Form $`r=e_1\oplus e_2\oplus e_3`$ and $`k=M(e_1,e_2,e_3)`$. Then form $`v=r\oplus e_4\oplus e_5`$ and $`k'=M(r,e_4,e_5)`$. The ordinary integer weight of the flags is $`v+2k+2k'`$, which is at least three precisely when $`M(k,k',v)=1`$.

All 43 Toffolis act only on jointly dephased classical bits, including the two accumulators. Each can be replaced by a four-T relative-phase Toffoli. It performs the same permutation on classical registers, and its basis phases cancel on each diagonal sector even when the records are correlated with quantum data. The only gates coupling an accumulator to the data are Clifford gates. This gives $`18\times43\times4=3{,}096`$ T/T† slots per internal gap. The slot count is independent of the masks and syndrome values. [Four-T circuit on classical bits](rail_benchmark.md#4-circuit-budgets-and-the-higher-accuracy-comparison)

The incoming 146 rail sites hold the 73 data qubits and their flags after the rail decoder. A node works on five of these data wires in place. Its four syndrome bits reuse four of the five wires. The two correction accumulators, one parity temporary and one pair product occupy four scratch sites. After using and resetting them, the majority circuit can use two parity temporaries for the arguments of $`M`$, the two sum bits $`r,v`$ and three majority outputs. Its last output is copied back into an old flag site. Ten extra sites cover both stages and the one-at-a-time dephasing copy. Each completed node retains one qubit and one flag for its parent and releases its other sites. The re-encoder reuses these sites and prepares each second rail from zero. Hence live width is at most $`146+10=156`$, including the endpoints, and only the 73 rail excitations cross a wait.

## 5. Complete levels and longer lifetimes

With five identical children of flag probability $`z`$, the parent probability simplifies to $`f(z)=10z^3-15z^4+6z^5`$. Three complete levels use 125 rail pairs and $`25+5+1=31`$ recovery nodes. The same circuit then uses at most 260 live qubits and $`31\times43\times4=5{,}332`$ T/T† slots per gap. At $`p=1/8`$ the per-wait probability $`f(f(f(p)))\lt6.581\times10^{-13}`$ gives the last row of the comparison.

For any fixed $`0\lt p\lt1/2`$, $`f(z)\lt z`$ on $`0\lt z\lt1/2`$, as follows from $`f(z)-z=z(z-1)(2z-1)(3z^2-3z-1)`$. The iteration therefore reaches a fixed $`z_0\lt1/\sqrt{10}`$ after finitely many levels. Each additional level cubes $`\sqrt{10}\,z`$ or reduces it further, since $`f(z)\le10z^3`$. At depth $`h`$ the flag probability is consequently at most $`\exp(-c_p3^h)`$ for all large enough $`h`$. Choosing a complete tree with $`5^h=O_p([\ln(D/\epsilon)]^{\ln 5/\ln 3})`$ suffices for half-diamond error $`\epsilon`$. Its width and peak T count have the same order. The [sharp excitation construction](linear_rail_processing.md) attains logarithmic width and peak processing with a different code family.
