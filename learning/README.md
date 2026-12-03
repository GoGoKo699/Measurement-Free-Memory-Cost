# Learning guide

**Question:** what processing must a noisy device perform while it is retaining unknown quantum information?

The single educational anchor is **John Watrous, *The Theory of Quantum Information* (2018)**, shared with [Lattice Memory Certification](https://github.com/GoGoKo699/Lattice-Memory-Certification). Start with the [Watrous bridge](WATROUS_BRIDGE.md) for selected sections, notation and a complete two-qubit algebra example. It separates textbook foundations from the project's Pauli-envelope argument, code constructions and inherited uncertainty/recovery results.

Start the scientific account with the [memory model](../science/model.md) and [interpretation](../science/interpretation.md). The [guessing-score chapter](../science/guessing_processing.md) gives the delayed-basis application and its recovery comparison. The [moment chapter](../science/moment_processing.md) then retains the actual noise probabilities to strengthen the processing ledger; its [quantitative inverse](../science/guessing_decay.md) gives finite score bounds and fixed-moment and stronger full-profile decay exponents. The [reliability converse](../science/reliability_processing.md) adds absorbing rank extinction and a cumulative-rank requirement. The [weak-noise bounds](../science/weak_noise_tradeoff.md) then combine it with [Tanner recovery](../science/tanner_memory.md) to determine the minimum width and the gate order at long-batch width.

The [30-milestone map](MILESTONES.md) has 12 background/preliminary targets and 18 narrative/innovation targets. M01–M12 assemble states, channels, noise, controls, records and endpoints into the exact model. M13–M23 develop the envelope, bottleneck, continuing-processing ledger and absorbing reliability mechanism. M24–M30 compare constructions, introduce the score-based premise and its exponential-moment strengthening, and synthesize the resource frontier. Each target gives its question, dependencies, conceptual connection and scientific sources.

For a specialist route, read the [model](../science/model.md), [Pauli envelopes](../science/pauli_envelopes.md) and [control cost](../science/control_cost.md), then compare [Clifford-only storage](../science/clifford_lifetime.md), [five-qubit coherent recovery](../science/coherent_recovery.md) and [constant-iteration Tanner recovery](../science/tanner_memory.md). The [score transfer](../science/guessing_processing.md) uses the same full-output envelope and budget rather than changing the storage model.

The route ends with the ability to distinguish physical width, noisy time and charged processing; explain why a free final decoder does not eliminate interior interval constraints; identify which assumptions a guessing score does and does not test; and explain how fixed Boolean decoding, reference-safe resets, residual errors and code-length availability combine into a matching-order construction. The map expresses common scientific understanding targets, not any reader's progress or assessment history.

## Thermal extension

The [thermal reading route](THERMAL_ROUTE.md) extends M24–M30 without changing the common Watrous anchor or the thirty-milestone numbering. It compares noisy classical records across channels, derives the native deferred-frame construction and inner-code criterion, and connects the coherence converse to the exact 17-qubit certificate.
