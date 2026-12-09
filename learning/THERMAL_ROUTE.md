# Learning route: the noise acting on the records

This route extends M24–M30 of the [existing milestone map](MILESTONES.md). The educational anchor remains John Watrous, *The Theory of Quantum Information* (2018), through the [common source bridge](WATROUS_BRIDGE.md). The thermal channel, record construction, and resource theorems are proved in the research chapters linked below.

## Start from the same device

The device stores an unknown state while all its persistent data and controller records are noisy. Cliffords and fixed-state resets are free, internal T gates are counted, and final decoding is unrestricted. Changing the noise does not give the controller a protected register.

Read the [thermal model](../science/thermal_model.md). Distinguish transverse retention $`a`$, excitation retention $`b`$, and equilibrium population $`\tau`$. Explain why $`a^2\le b`$, why $`T_1,T_2`$ alone do not specify equilibrium, and why a cold zero remains zero.

## Compare the two archives

The [depolarizing archive](../science/clifford_lifetime.md) uses growing trees of noisy records and pays exponential width. The [cold archive](../science/cold_archive.md) stores a classical bit as zero versus nonzero, refreshes a two-block linear code with a fixed circuit, and pays logarithmic width per reliable record.

The logical payload is never copied. Only stabilizer syndrome information is copied and explicitly dephased. The conditional-history proof permits those histories to depend on the logical input; the uniform diamond bound controls their sum.

At this point one should be able to account for every record and scratch wire, explain why an incomplete record batch is read across both blocks, and identify the extra logarithm in total archive width.

## Follow the inner-code information

Read [finite inner codes](../science/thermal_inner_codes.md). Track the loss flags $`S`$, inner syndrome $`s`$, and logical Pauli $`L`$. The sufficient criterion is $`\ell-H(L\mid S,s)>0`$. All side information is archived in noisy physical records; conditional corrections are deferred.

For repetition, separate no erasures, partial erasures, and total erasure. In the partial-erasure case a surviving site and the syndrome determine the logical X label even if the anchor site was erased. Derive the repetition score and understand why its positivity boundary is a family boundary, rather than a classification of all memories.

The [finite certificates](../verification/thermal/README.md) then compare repetition with a Steane inner code. A higher asymptotic conditional hashing rate does not directly specify the same proportional improvement in finite memory width.

## Understand the converse's remaining allowance

Read the [coherence converse](../science/thermal_converses.md). Complete computational dephasing at any cut makes the recovered channel entanglement-breaking. High Bell fidelity therefore requires transverse Pauli mass at every cut. Thermal noise consumes that mass, while a T gate can increase the coefficient norm by at most a fixed factor.

For the cold proof, include the physical identity coefficient in the potential. For the warm proof, omit it to obtain strict multiplicative contraction. The unrestricted endpoint may have coefficient norm exponential in width, which explains the remaining weakness of the pure-damping bound at larger logarithmic-width constants.

## Connect the theorem to a finite circuit

Read the [17-qubit example](../science/thermal_examples.md). Follow the two physical noise layers, four three-wire records, endpoint OR operations, syndrome differences, and final correction. The two integer implementations reconstruct the same logical Choi matrix.

The resulting understanding target is a comparison across channels with the same resources: identify what is proved by a circuit, what is forced by a converse, what is inherited from channel coding, and which gaps remain.

## Count excitations separately from live width

Read the [fixed-excitation theorem](../science/rail_excitations.md) and the [million-round benchmark](../science/rail_benchmark.md). Explain why one excitation on 64 rail sites can store a six-bit quantum address, and what the vacuum tells the decoder after loss. Account separately for excitations, sites, noisy records, and T gates inside a gap.

Compare the [nearly linear decoder](../science/rail_processing.md) with the [linear per-gap construction](../science/linear_rail_processing.md). Trace an ordinary round into the running sum of Pauli corrections and a rare round into the packet queue. Explain why the endpoint needs only the combined correction, and how a [serial read from noisy classical memory](../science/rail_serial_memory.md) can take many waits while the gate budget in each wait stays linear.

Then apply the same loss probability, one-million-wait horizon and half-diamond error target to the [73-excitation circuit](../science/compact_dual_rail.md). Explain why moving from a large rail address to dual rails reduces width and decoding work while increasing the excitation count. In the [unrestricted comparison](../science/interpretation.md#the-unrestricted-pure-damping-comparison), identify the extra assumption in the matching rail lower bound and the cost of passing quantum data and records between successive blocks. In the [necessary block test](../science/block_extraction.md), each interval has its own optimal encoder and decoder. In the [processor bound](../science/syndrome_processor.md), one qubit and a classical syndrome physically leave each stage. Explain which operations a repeatable circuit must pay for at the interface.
