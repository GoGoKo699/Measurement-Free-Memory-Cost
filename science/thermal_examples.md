# A fixed native-noise memory with 17 qubits

This example implements the [cold deferred-recovery architecture](cold_archive.md) with four short syndrome records. It uses the [thermal channel and endpoint conventions](thermal_model.md). Every live wire undergoes the prescribed physical noise; all internal operations are fixed Clifford/reset operations.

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
$`A\mapsto\operatorname{Tr}(A)c_Z Z/2`$, with diamond norm $`|c_Z|`$. Therefore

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
