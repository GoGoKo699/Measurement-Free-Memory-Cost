# Learning guide

A quantum memory can correct errors between waits or carry their syndromes forward to the final decoder. The data and those records live on the same noisy hardware. Start with the [nine-qubit example](../science/record_basis.md). Why does using only the last pair erase the difference between Z and X records? Why does that still give a different score from holding the original code intact? Check the [proposed controls](../experiment/README.md#score-the-same-shots-with-identical-rules), then use the [memory model](../science/model.md) to see which qubits and gates count when the circuit can change.

Under independent depolarization, a Clifford-only memory needs exponentially many sites to preserve one qubit over a growing number of waits. At logarithmic width and fixed weak noise, the reliability lower bound and a counted recovery circuit give the same order of internal work. Under sufficiently weak cold relaxation and dephasing, zero is stable, so a Clifford circuit can keep the syndrome archive with polynomial width. [Clifford-only lifetime](../science/clifford_lifetime.md) · [Matching depolarizing bounds](../science/weak_noise_tradeoff.md) · [Cold archive](../science/cold_archive.md)

At logarithmic width under pure damping, a rail circuit distributes the decoding of rare loss patterns over later waits. The open question is whether a payload kept jointly encoded across waits can use fewer total T gates than rails. The [thermal reading route](THERMAL_ROUTE.md) follows the syndrome records and leads to the [unrestricted comparison](../science/interpretation.md#the-unrestricted-pure-damping-comparison).

## Foundations and proofs

The shared textbook anchor is **John Watrous, *The Theory of Quantum Information* (2018)**. The [Watrous bridge](WATROUS_BRIDGE.md) gives selected sections, notation and a worked two-qubit example. The [30-milestone map](MILESTONES.md) connects 12 background targets on states, channels, noise and control with 18 targets on the proofs and constructions.

For the depolarizing proof, follow the contraction of [Pauli envelopes](../science/pauli_envelopes.md) through the [gate-count argument](../science/control_cost.md) and the [reliability bound](../science/reliability_processing.md). To see how a circuit pays for correction, begin with the [five-qubit decoder](../science/coherent_recovery.md), then examine how [Tanner recovery](../science/tanner_memory.md) attains the matching order.

## Two ways to test the role of a record

1. In the [biased Pauli circuit](../science/biased_pauli.md#3-a-zero-t-circuit-with-different-block-sizes-over-time), compare the first and last waits. Which message needs more protection per bit? Why can the circuit change its code size before it knows the correction? When [several syndromes share a word](../science/biased_pauli.md#fitting-the-exact-quadratic-ceiling), why does the first write determine the noise at readout? Then follow the [information proof](../science/pauli_information.md) to see what any successful circuit must retain.
2. In the [detector comparison](../science/flagged_loss.md#6-exact-thresholds-for-imperfect-reports), fix loss at 40% and the alarm probability at 50%. At 75% sensitivity, compute the two conditional survival probabilities. Check how the same data and report can reach either of two receivers as a marginal channel. Why does that force an error floor? Then trace one stored report at 99% sensitivity.

## Optional application

An external verifier can ask for an entire BB84 string after revealing the bases at the end of storage. Follow how the observed success probability bounds internal processing under the same device assumptions, then how retaining the distribution of surviving Pauli rank strengthens the score bound. [Guessing and recovery](../science/guessing_processing.md) · [Moment bounds](../science/moment_processing.md) · [Score decay](../science/guessing_decay.md) · [Lattice Memory Certification](https://github.com/GoGoKo699/Lattice-Memory-Certification)
