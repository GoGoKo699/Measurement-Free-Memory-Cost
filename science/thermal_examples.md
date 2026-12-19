# Noisy records under two waits of amplitude damping

The 17-qubit reference circuit implements the [cold deferred-recovery architecture](cold_archive.md) with four short syndrome records. It uses the [thermal channel and endpoint conventions](thermal_model.md). Every live wire undergoes the prescribed physical noise; all internal operations are fixed Clifford/reset operations.

## 1. Complete protocol

Use the standard five-qubit code with stabilizer generators

```math
XZZXI,\quad IXZZX,\quad XIXZZ,\quad ZXIXZ,
```

and logical Paulis $`X^{\otimes5},Z^{\otimes5}`$. Let $`E_s`$ be the unique weight-zero or weight-one Pauli with syndrome $`s`$.

Use four three-wire records, for a total width $`5+4\cdot3=17`$. Store one logical qubit for two physical layers, with

```math
a=\frac{31}{32},\qquad b=a^2=\frac{961}{1024},
\qquad p=\frac{63}{1024}.
```

All data frames are identity. After the first native noise layer, coherently copy the four absolute syndrome bits. Dephase each copied bit using one of its own initially blank record wires, reset that scratch wire, and fan out the bit to encode it as $`000`$ or $`111`$. No syndrome-dependent correction is applied internally.

Expose all data and records to the second noise layer. At the endpoint, OR each three-wire record to obtain a read syndrome $`r`$, extract the final data syndrome $`f`$, apply

```math
E_{r\oplus f}E_r,
```

and decode. The dephasing, fanout, and all other internal operations are fixed Clifford/reset operations. Endpoint OR and conditional correction are allowed by the model.

A true one-record disappears with exact probability

```math
p^3=\frac{250047}{1073741824}.
```

This small example uses three-wire repetition records for one layer, not the [stationary asymptotic gadget](cold_archive.md). Its physical noise is outside the conservative universal range of the [native archive theorem](cold_archive.md), so it is checked directly.

## 2. Exact channel and diamond certificate

The [native-channel verifier](../verification/thermal/fixed_memory.py) evaluates the native channel on the joint logical reference and five data qubits, conditioning only as a mathematical decomposition on the dephased first syndrome. It sums every final syndrome and every possible corrupted record read. It does not replace the physical noise by its Pauli twirl.

At these dyadic parameters, every superoperator coefficient, syndrome projector, and normalized Choi entry is rational. Exact integer arithmetic gives

```math
1-F_e=0.01786831010106201\ldots.
```

The logical Bloch map has a diagonal linear part and only a $`Z`$-translation:

```math
(x,y,z)\mapsto
(0.9775381154961703\,x,\,
0.977560477916302\,y,\,
0.9734281661832797\,z+c_Z),
```

```math
c_Z\approx-3.7490252773\times10^{-7}.
```

These decimals describe an exactly rational Choi certificate; all 16 entries are in the [exact certificate](../verification/thermal/expected/exact_fixed_memory_results.json).

For an analytic error bound, Pauli-twirl the recovered logical channel only as a mathematical comparison. That comparison channel has half-diamond error $`1-F_e`$. Its difference from the actual recovered channel is
$`A\mapsto\mathrm{Tr}(A)c_Z Z/2`$, with diamond norm $`|c_Z|`$. Therefore

```math
1-F_e\le e_\diamond
\le1-F_e+\frac{|c_Z|}{2},
```

```math
\boxed{
0.01786831010106201\ldots
\le e_\diamond
\le0.017868497552325877\ldots
<0.0178685.
}
\qquad\text{(E1)}
```

The [integer construction](../verification/thermal/exact_fixed_memory.py) checks the bound exactly; the full numerator and denominator are retained in the [certificate](../verification/thermal/expected/exact_fixed_memory_results.json).

This final strict inequality is checked with rational arithmetic. It is not based on an optimizer tolerance. An [independent integer verifier](../verification/thermal/audit_fixed_memory.py) constructs signed integer Pauli matrices and direct endpoint Kraus maps, without importing the first verifier's decoding matrices or floating-point construction; all 16 normalized Choi entries match exactly.

For context, a single unencoded qubit through the same two physical layers has Bell infidelity approximately 0.0605771541595461. The encoded example's approximately 0.0178683 is a useful implementation check. The comparison uses different hardware widths and is not a hardware break-even claim.

## 3. Shorter records under native damping

Does a noisy history buy anything that even the best endpoint decoder could not obtain by simply leaving the code alone? For the same five-qubit encoder and two native damping waits as above, **five record qubits suffice**. The comparison includes arbitrary joint final recovery on the five idle data qubits. It holds with the prescribed encoder and ideal internal gates.

| Midpoint operation | Peak width | Half-diamond error |
|---|---:|---:|
| Leave the code untouched | 5 | Greater than 0.01685178 for every decoder |
| Write the syndrome and deny the decoder access to the records | 9 | Greater than 0.02722568 for every data-only decoder |
| Write four independent parities | 9 | Below 0.017116 with Pauli recovery |
| Add their overall parity | 10 | Below 0.016590 with Pauli recovery |

Writing a syndrome and then ignoring it removes coherence between syndrome sectors. Leaving the code untouched preserves that coherence at the midpoint. The two lower bounds alone do not order the controls. Nine wires already improve on the specific 17-wire repetition and OR circuit in Section 1. The ten-wire comparison also beats the untouched control. No claim of minimum width or optimality over encoders follows.

### Construction and score

Use the syndrome order in Section 1, with generator zero giving the least significant bit. Map the first syndrome $`s=(s_0,s_1,s_2,s_3)`$ to

```math
w(s)=(s_0,\ s_2,\ s_0\oplus s_3,\ s_0\oplus s_1\oplus s_3).
```

For ten wires append $`s_0\oplus s_1\oplus s_2`$, the XOR of all four entries. The first four forms are invertible. Copy the commuting checks coherently onto four fresh zeros, change basis by CNOTs and optionally accumulate the parity on a fifth zero. A controlled stabilizer between Hadamards on a record wire writes its eigenvalue bit. The zeros survive the first wait, the data frame stays fixed, and all records experience the second wait. There are no internal T gates.

Read the full noisy word $`r`$ in Z. Dropping the explicit dephasing step in Section 1 is exact for this readout. For each output bit, the adjoint of amplitude damping maps a diagonal effect to a diagonal effect. Hence the probability operator for any word has zero matrix elements between distinct written words. Cross terms between different first syndromes vanish even in the conditional state of the reference and data. The conditional weight is zero unless every one in $`r`$ was present in $`w(s)`$. Otherwise it is

```math
L(r\mid s)=b^{|r|}(1-b)^{|w(s)|-|r|}.
```

Here vertical bars count ones. The extra parity flag is evidence for the decoder. No readout is rejected.

Let $`C_{sf}`$ be the subnormalized reference and logical Choi block obtained by projecting the first syndrome to $`s`$, damping the data again, projecting the final syndrome to $`f`$, applying $`E_f`$ and decoding. For each received pair $`(r,f)`$ form

```math
C_{rf}^{\rm obs}=\sum_s L(r\mid s) C_{sf}.
```

Choose the logical Pauli that gives greatest overlap with the normalized Bell state after conjugating this block on its logical half. These decisions maximize total Bell fidelity within this class of Pauli corrections because each summand can be optimized separately. Break ties in order I, X, Y, Z. The [exact decision tables](../verification/thermal/expected/compact_records.json) use row $`r`$ and character $`f`$, both zero-based, with the first written form in bit zero.

The [integer verifier](../verification/thermal/compact_records.py) computes every block, transition weight and decision without twirling the data. Each recovered Choi matrix is real symmetric and supported on the diagonal and antidiagonal. The bound of Section 2 therefore applies. The nine- and ten-wire Bell infidelities are approximately 0.01711578832 and 0.01658962726. Adding half the absolute Z translation gives upper bounds below 0.017116 and 0.016590 respectively.

### Why arbitrary data-only recovery cannot close the gap

Let $`R`$ be the normalized joint state of a Bell reference and the five output data qubits. For the untouched code, apply the native data channel twice. For the discarded record, insert the map $`A\mapsto\sum_s P_s A P_s`$ between waits, where $`P_s`$ are the syndrome projectors. Tracing out the copy gives exactly this map, independent of subsequent trace-preserving record noise.

For a recovery $`\mathcal D`$, pull the Bell projector back through the decoder. The resulting effect satisfies

```math
M=(\mathrm{id}\otimes\mathcal D^*)(|\Omega\rangle\langle\Omega|),
\qquad M\ge0,\qquad \mathrm{Tr}_{\rm ref}M=I_{32}/2 .
```

Thus any Hermitian $`Y`$ with $`I_2\otimes Y-R`$ positive definite gives

```math
F_{\rm e}=\mathrm{Tr}(RM)\lt\mathrm{Tr}(Y)/2 .
```

The [two rational witnesses](../verification/thermal/data_only_dual.py) give strict upper bounds 0.98314821015294 for the untouched code and 0.972774311291805 after discarding the write. The verifier reconstructs the full matrices, checks vanishing entries between parity blocks and proves both blocks positive definite by exact leading principal minors. Symmetry only compresses the witness data. No symmetry of the recovery is assumed. The Bell input gives half-diamond error at least $`1-F_{\rm e}`$, proving the table.

The ten-wire margin over the untouched bound is small. For the [laboratory proposal](../experiment/README.md) the [phase-flip comparison](record_basis.md) offers a larger signal and a simpler circuit.
