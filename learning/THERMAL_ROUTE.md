# Learning route: the noise acting on the records

This route extends M24–M30 of the [milestone map](MILESTONES.md) and uses the same [Watrous bridge](WATROUS_BRIDGE.md). Follow one question through the constructions. If a memory saves an error syndrome for later, what keeps that record usable until the final decoder reads it?

## Compare the two archives

Every data, syndrome and scratch qubit is noisy. Between waits the device has free Cliffords and fixed-state preparations, and every prescribed T or T-dagger gate counts. In the thermal channel, distinguish transverse retention $`a`$, excitation retention $`b`$ and equilibrium population $`\tau`$. Compare two channels that replace a site at the same rate. Sending a replaced site to the ground state makes a stored zero stable. Sending it to the maximally mixed state lets a zero turn into a one. [Memory model](../science/model.md) · [Changing only the replacement state](../science/thermal_model.md#changing-only-the-replacement-state)

Under depolarization, the Clifford-only archive maintains a syndrome bit in a growing tree of noisy copies. Under cold relaxation a stored zero stays zero, and the two-block archive can encode a bit as zero versus nonzero. Trace one syndrome through both constructions. Which physical sites coexist at a refresh? Why do the records suffice to recover the unknown logical state, including its entanglement with a reference? At fixed payload, accuracy and sufficiently weak noise, the cold construction uses $`O(D\log^2 D)`$ width for $`D`$ waits. [Depolarizing archive](../science/clifford_lifetime.md) · [Cold archive](../science/cold_archive.md)

For a worked circuit, follow the four three-wire records through two waits and the final correction in the [17-qubit example](../science/thermal_examples.md). For the noise region, track how the loss flags and inner syndrome reduce uncertainty about the logical Pauli in the [inner-code criterion](../science/thermal_inner_codes.md). The [coherence converse](../science/thermal_converses.md) gives constraints imposed by the channel on any memory in its stated regime.

## What logarithmic width buys under pure damping

Begin with one excitation delocalized over 64 rail sites. Its position can encode a six-qubit state. Loss leaves a distinguishable vacuum. Compare two circuits for one qubit, one million waits, per-site loss $`1/8`$ and half-diamond error at most $`0.1`$. Which circuit minimizes fixed quantum excitation count? Which has smaller certified budgets for physical width and gates per gap? [32-excitation circuit](../science/rail_benchmark.md) · [73-excitation circuit](../science/compact_dual_rail.md)

There is also an occupation law for general encodings. At the same loss rate, count the mean number of excited sites in the entire memory, including records and scratch, just before each wait of a one-qubit Bell experiment. At fixed target error the minimum time average grows as $`\Theta(\log D)`$. This covers superpositions of different occupations. The finite 32-excitation optimum uses a fixed quantum occupation with any extra records jointly classical. [Mean total occupation](../science/pure_damping_converses.md#mean-total-excitation-at-loss-probability-one-eighth) · [Fixed-excitation theorem](../science/rail_excitations.md)

Now follow the [linear per-gap construction](../science/linear_rail_processing.md). With $`r`$ quantum excitations within an additive constant of the minimum, it uses $`O(r)`$ live qubits and $`O(r)`$ T gates in every internal gap. An ordinary wait contributes Bell information to a running Pauli correction. A rare wait puts its mask and surviving Bell bits in a queue for later processing. The [arbitrary-rank completion routine](../science/rail_processing.md#3-decoding-in-a-fixed-measurement-free-circuit) solves the masked equations. The [noisy classical memory](../science/rail_serial_memory.md) lets the circuit spread that work over many waits within the per-gap gate budget.

## Where the gate lower bound stops

At logarithmic width, fixed loss $`1/8`$ and error $`0.1`$, the rail gate order is $`\Theta(D\log D)`$. For general encodings the lower bound is $`\Omega(D/\log D)`$, and the rail circuit supplies the $`O(D\log D)`$ upper bound. Can a payload kept jointly encoded across waits beat that upper order? [Unrestricted comparison](../science/interpretation.md#the-unrestricted-pure-damping-comparison)

Compare two ways of dividing a memory into stages. The [block-extraction lemma](../science/block_extraction.md) allows each interval its own optimized encoder and decoder. The [processor bound](../science/syndrome_processor.md) requires a physical handoff after each wait of one data qubit and a classical syndrome to a separate processor. Identify which registers actually pass to the next stage, and which operations must be charged when two stages are wired together.
