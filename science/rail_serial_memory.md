# Reliable serial access to classical records under pure damping

The rare decoder in the [linear rail-processing construction](linear_rail_processing.md) may need an erasure mask and its Bell outcomes many waits after they were produced. A record can wait across many rounds if its missing symbols are repaired a few at a time. The more delicate operation is reading a *specified* bit. The bit's own row could be the most damaged row at every read. The construction below recovers the bit from its column, one sampled row at a time.

## 1. Resource and reliability statement

Let $`r`$ be the number of classical message bits and let $`0\lt p\lt1`$ be the probability that a physically excited site decays during a wait. Sites damp independently in space and time. All persistent auxiliary records are jointly classical in the specified computational basis at each noise entrance. They may be correlated with the quantum data. Their physical sites count toward the total width, and their classical excitations are permitted in addition to the prescribed one-excitation quantum groups. The gaps allow ideal global Cliffords, fixed-state replacement and counted T or T-dagger gates. [Noise and controller conventions](thermal_model.md)

**Serial memory lemma.** For any fixed $`a\gt0`$ there is a fixed schedule with $`O_{p,a}(r)`$ sites and at most $`O_{p,a}(r)`$ prescribed T or T-dagger gates in **every gap**. A read or write to a prespecified message address takes $`O_{p,a}(r)`$ waits. Over $`D`$ waits, a common storage failure has probability $`O(D e^{-ar})`$. For each access begun before such a failure, the probability that the access fails while the storage bound continues to hold is $`O(e^{-ar})`$, uniformly in the prior history. Every certified read gives the stored bit. The schedule runs for its full length on every trial.

Consequently a fixed circuit with $`P(r)`$ scalar Boolean instructions, $`O(r)`$ work bits and $`P`$ polynomial can be executed in $`O(rP(r))`$ waits, with the same width and maximum gate count per gap. The instructions must specify their operand addresses in advance. Stored control bits can still select the results of gates. The polynomial latency is affordable when a slow job arrives with probability $`e^{-\Omega(r)}`$ per wait.

## 2. Maintaining a partially erased product code

Choose a power of two $`B=\Theta(\sqrt r)`$. We will increase the constant in $`B^2/r`$ to set the error exponent. The component code $`C`$ has length $`B`$, rate at least $`1/2`$ and a fixed linear-cost erasure decoder. A decoder pass uses a parity check whenever all but one of its symbols are known. In that case the parity determines the missing symbol exactly. Call the symbols obtained in this way *certified*. On every mask the pass preserves all previously certified symbols.

Here is a component code with the needed quantitative guarantee. Make $`B/2`$ binary parity checks, giving each symbol eight distinct check neighbors selected uniformly and independently across symbols. For $`s\le\tau B`$ with $`5s\le B/2`$, the probability that some set of $`s`$ symbols has at most $`5s`$ neighbors is at most

```math
 \binom Bs\binom{B/2}{5s}(10s/B)^{8s}
 \le [C_0(s/B)^2]^s .
```

For sufficiently small constant $`\tau\gt0`$, the sum over $`s`$ is less than one. Fix such a graph with more than $`5s`$ neighbors for every set of $`s\le\tau B`$ symbols. The $`8s`$ incidences then include more than $`2s`$ checks touching exactly one erased symbol. At most eight such checks touch the same symbol. One parallel pass therefore recovers at least $`s/4`$ distinct symbols. At a check of any degree, prefix and suffix ORs determine whether every other incident symbol is known. XORs supply the candidate parity. The total cost is $`O(B)`$ because the graph has $`8B`$ incidences. Thus a constant number of passes contracts every small erased set by any fixed factor $`\theta\gt0`$, and $`O(\log B)`$ passes fully recover it. The check rank is at most $`B/2`$, which proves the rate claim.

Store a word of $`C\otimes C`$ as a $`B`$-by-$`B`$ array. Every row and column belongs to $`C`$. Fix a systematic information set for $`C`$. Its Cartesian square supplies at least $`B^2/4`$ message cells. Set any unused inputs to zero. A complete fresh message can be encoded into a second array by CNOTs from the message bits into the fixed generator coordinates, using $`O(B^2)`$ space. Only the charged gate count is constrained in an ideal gap.

**Native erasure flags.** Store a certified zero or one as $`10`$ or $`01`$ on paired sites, and an unknown cell as $`00`$. Use a fixed number $`d`$ of copies per cell. After a wait, OR the first rails and the second rails separately. A surviving excitation gives the certified value. Losing every copy gives $`00`$. Regenerate all copies during the gap. Thus a known cell suffers a detected erasure with probability $`\pi=p^d`$, independently for different cells conditional on their current values. An unknown cell stays unknown. Fresh known bits are converted to paired rails by NOTs and CNOTs. Fixed OR and regeneration circuits cost $`O(d)`$ per cell. The representation includes its own status information through every noisy wait.

**Contraction of the whole array.** Choose $`\delta\gt0`$ with $`\delta/\tau\le\tau/2`$. One maintenance step applies the constant number of passes for factor $`\theta`$ to every row, then to every column. Write $`E`$ for the initial erased set and suppose $`|E|\le\delta B^2`$. At most $`(\delta/\tau)B`$ rows initially have more than $`\tau B`$ erasures. After row processing all other rows together have at most $`\theta |E|`$ residual erasures. A column that still exceeds $`\tau B`$ erasures must contain at least $`\tau B/2`$ of these residual ones. There are at most $`2\theta|E|/(\tau B)`$ such columns, containing at most $`2\theta |E|/\tau`$ erasures in all. The other columns contract to at most $`\theta |E|`$ erasures altogether. Choose $`\theta`$ small enough that

```math
 |E_{\rm after}|\le(\theta+2\theta/\tau)|E|\le |E|/2 .
```

The maintained array begins completely certified. After a successful maintenance step at most $`\delta B^2/2`$ cells are missing. The next fresh losses are conditionally dominated by a $`{\rm Bin}(B^2,\pi)`$ random variable, by sampling potential losses even at already unknown coordinates. Choose $`d`$ with $`p^d\lt\delta/4`$. A Chernoff bound gives conditional probability at most $`e^{-c_1 B^2}`$ that the next input exceeds $`\delta B^2`$ missing cells. Summing up to the first violation gives probability at most $`D e^{-c_1B^2}`$ over $`D`$ waits. While that bound on the erased set holds, each gap costs $`O(B^2)`$ gates for maintenance. The same prescribed gates also run when it fails.

## 3. Reading one bit with exponentially small failure

Hold the message fixed while reading systematic cell $`(i,j)`$. A trial samples rows for $`T_0=\lceil C_1 B\rceil`$ waits and then decodes column $`j`$. Reset a column buffer to $`B`$ unknown slots at the start of each trial. Give each slot $`B`$ copies of its paired rails. OR and regenerate them at every wait. Even conditional on the past, the probability that an occupied slot loses its certificate in one wait is $`p^B`$. The probability of any such loss in the trial is at most $`B(T_0+1)p^B=e^{-\Omega_p(B)}`$. The buffer costs $`O(B^2)`$ sites and gates per gap.

At each sampling gap, after the current array erasures are fixed, use $`\log_2 B`$ fresh, independent, uniformly mixed bits to select a row $`h`$. A fixed multiplexer copies that row's surviving values and flags. Apply $`O(\log B)`$ peeling passes to this copy. If position $`j`$ becomes certified, copy the certificate into slot $`h`$. This costs $`O(B^2)`$ for selection and storage and $`O(B\log B)`$ for row decoding, all in the same ideal gap. Repeated visits to the same row give the same value. Routine array maintenance continues.

The sampling bound must account for the way damaged rows change with time. Until the storage bound fails, at most $`\kappa B`$ rows have more than $`\tau B`$ erasures, where $`\kappa=\delta/\tau\le\tau/2`$. If the buffer lacks more than $`\tau B`$ certificates, at least $`(\tau-\kappa)B`$ of its missing slots correspond to rows decodable *at that tick*. The fresh draw therefore adds a new certificate with conditional probability at least $`u=\tau-\kappa`$.

First couple to a buffer that loses no certificates during this trial. After reaching the target or encountering a storage violation, count every subsequent draw as a success in the probability comparison. The resulting count stochastically dominates $`{\rm Bin}(T_0,u)`$ by successive conditioning. A trial that ends short with storage intact had fewer than $`B`$ successes. Choose $`C_1 u\gt2`$. The binomial lower tail is $`e^{-\Omega(B)}`$. Adding the probability of a real buffer loss bounds failure of a trial with intact storage by $`e^{-c_2 B}`$ for some $`c_2\gt0`$ and large $`B`$. This argument uses the state available at each draw, without conditioning on future storage success.

At the end of the trial, run the full component decoder on the buffered column. At most $`\tau B`$ unknown slots guarantee certification of cell $`i`$. A certificate obtained on a larger mask is also exact. Run $`B`$ trials using independent fresh row choices and reset the buffer before each. Retain the first certificate in an answer slot with $`\Theta(B^2)`$ copies of its paired rails, refreshed at every wait. Its loss event costs at most $`O(B^2 p^{\Theta(B^2)})`$ over one read. On every history with intact storage and no answer so far, the next trial has the same failure bound. Hence

```math
 \Pr(\text{no trial certifies and storage stays intact})
 \le (e^{-c_2B})^B=e^{-c_2B^2}.
```

Each read uses $`O(B^2)`$ waits and at most $`O(B^2)`$ sites and charged gates in any one gap. Choosing $`B^2/r`$ and the answer repetition constant sufficiently large makes each of the storage and access exponents exceed $`ar`$, with slack to absorb polynomial factors. Fixed Toffoli decompositions implement the Boolean operations in a constant number of T or T-dagger slots per nonlinear gate. Fresh replacements discard intermediate scratch. All branches run the same gates even after a certificate has been stored.

## 4. Writes and slow packet service

To toggle a message bit by a protected bit $`v`$, add $`v`$ times that bit's fixed product-code generator column. Swap the paired rails under control of $`v`$ at each affected cell, including all copies. Swapping $`00`$ preserves the unknown status. Every certified position now agrees with the updated codeword, with the same erased set. To overwrite, read the old bit and toggle by its XOR with the new bit. A constant number of operands can each have $`\Theta(B^2)`$ refreshed copies. A prescribed AND, XOR or copy on given message addresses therefore takes $`O(r)`$ waits including operand reads and the write.

A new mask and its Bell outcomes can instead be encoded directly as a fresh complete record. If a snapshot must cross one wait before its admission decision, store it in the paired-rail product format first. The next gap can conditionally move the surviving certificates and their erasures into a pending slot using $`O(r)`$ charged gates. Charge the one-wait storage tail to every new snapshot before selecting rare arrivals. This also covers an arrival decision correlated with the snapshot. Initialize empty slots and the service tape as known encoded zero words, with separately protected occupancy bits.

For a solver with $`P(r)`$ scalar instructions and $`O(r)`$ work bits, lay out its tape in a constant number of arrays. Allocate a fixed $`O(r)`$ waits per instruction for reads and writes. Count scalar copies and XORs when determining the service *time*, including those inside a dense binary matrix computation. The total service time remains polynomial. Conditional operations act on the stored values inside a fixed circuit.

Suppose the probability of a packet in each wait is at most $`e^{-cr}`$ conditional on the prior history up to the first failure. Choose a constant $`J`$ and fixed epochs of $`W=\mathrm{poly}(r)`$ waits, long enough for $`J`$ complete services. Collect arriving packets in order in one bank of $`J`$ slots while processing the previous bank. Service every slot on schedule, including empty ones as dummies. Repetition-protect the constant-size slot counter and status bits. Admission, register selection, boundary operations and incorporation of a fixed-size completed Pauli correction cost $`O(r)`$ charged gates per gap, alongside the routine service and maintenance. At most $`2J`$ packets and one solver tape are live. At the unrestricted endpoint, repeated noiseless maintenance fully certifies each remaining array in $`O(\log B)`$ passes by the same contraction. The endpoint can then finish both banks without additional noisy waits.

For any specified $`J+1`$ times in an epoch, successive conditioning bounds the probability of arrivals at all of them before a failure by $`e^{-(J+1)cr}`$. Union bound over the choices and over at most $`D`$ epochs. Including storage and the polynomially many possible scalar operations per epoch, the total additional failure probability is bounded by

```math
 O\big(D\,\mathrm{poly}(r)e^{-ar}\big)
   +D\big(W e^{-cr}\big)^{J+1}.
```

If $`D/\epsilon\le \mathrm{poly}(r)e^{Ar}`$, choose the archive constants so $`a\gt A`$ and choose $`J`$ with $`(J+1)c\gt A`$. The bound then fits any fixed positive fraction of $`\epsilon`$ for sufficiently large $`r`$. The bank size, archive multiplier and number of operations per gap grow only by constant factors.

The finite check exhausts all 16 words and 512 erasure masks of the three-by-three even-parity product code, including every masked single-bit toggle. It compares each certificate to all compatible codewords and checks the stopped-sampling bound against a small adaptive example. [Reproduce the finite RAM checks](../verification/thermal/linear_rail_ram.py)
