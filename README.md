# Measurement-Free Memory Cost

**When can a quantum memory afford to postpone error correction?**

A memory can correct errors as they occur or save clues about them for a final decoder. Each clue is a *syndrome*, a record of which checks failed. The difficulty is that the records wait on the same noisy hardware as the data.

**What the noise does to a stored record can change the cost of the entire memory.** With the same replacement probability and the same qubit budget, changing only the replacement state takes the optimal number of internal T gates from $`\Theta(D\log D)`$ to zero over $`D`$ waits. A nine-qubit circuit illustrates why the fate of a record matters.

## [The gate cost of weak reset pairs](science/weak-pair-gates.md)

Storing order √B qubits for B² ticks with one weak pair per tick requires at least order B² T or inverse T gates, even with an unrestricted decoder. The [joint analysis](science/weak-pair-gates.md) connects this model with [Quantum-Memory-Reset-Polarization](https://github.com/GoGoKo699/Quantum-Memory-Reset-Polarization).

## A test with nine qubits

Encode one qubit with two partners. After each wait, undo the encoding, set the partners aside as a syndrome pair and start again with fresh partners. Correct only at readout. Compare this with holding the original three-qubit code intact. Expose every wire to independent phase flips in every wait.

**Changing only the storage basis of the old pairs reverses which strategy wins.** A phase flip preserves a Z label and can change an X label. With four waits and flip probability $`1/16`$ per wire per wait, the predicted mean success over six input states is

| Pairs used at readout | Restart with Z records | Hold | Restart with X records |
|---|---:|---:|---:|
| Optimal for each circuit | 97.10% | 92.62% | 91.26% |
| All four in both restart circuits | 97.10% | 92.62% | 91.21% |
| Latest three in both | 93.91% | 92.62% | 91.26% |
| Final pair only in both | 88.50% | 92.62% | 88.50% |

Hold always uses its single active pair. Ignoring the old pairs erases the predicted difference between the restart circuits. The [four-wait theorem](science/record_basis.md) gives the strict error ordering for every $`D\ge4`$ and every flip probability strictly between zero and one half. It holds both with optimal joint final recovery for each circuit and with the same all-pairs decision rule on both restart circuits.

The [platform-independent proposal](experiment/README.md) starts with five qubits and two waits. The [reference circuits](verification/record_circuit.py) use only terminal measurements. All predictions above assume ideal gates and count every trial. Hardware results belong in a separate experimental paper.

Under [pure amplitude damping](science/thermal_examples.md#3-shorter-records-under-native-damping), the record can itself lose excitations. After the first of two waits, write four syndrome bits and their parity into five noisy qubits. With the specified five-qubit encoder and loss rate $`63/1024`$, this ten-qubit circuit beats **every** final decoder on the same code left untouched.

## How the noise changes memory cost

The examples fix the encoders. We now optimize over all allowed memories, including ones that never write an explicit history. Width counts every live qubit, including records, scratch and controllers. Every site is exposed in each wait. Between waits, global Clifford gates and fixed input-independent state preparations are free. We charge each T or T-dagger gate. **A memory using zero internal T gates can still record syndromes and reset qubits.** Initial encoding and final recovery may be arbitrary. The error guarantee includes inputs entangled with a reference. [Storage model](science/model.md)

Give two memories the same budget of $`D^2`$ live qubits to store one qubit for $`D`$ waits with half-diamond error at most $`0.1`$. In each wait, each site is independently replaced with probability $`1/256`$ and otherwise left alone. Change only the state supplied by a replacement.

| Replacement state | Optimal total internal T count for large $`D`$ | How the memory meets the target |
|---|---:|---|
| Maximally mixed | $`\Theta(D\log D)`$ | A circuit using $`O(\log D)`$ qubits corrects errors during storage. The gate lower bound holds throughout the larger width budget. |
| Ground state | Zero | A stored zero is stable. A Clifford circuit uses $`O(D\log^2 D)`$ qubits to preserve a noisy syndrome history and defers nonlinear decoding to readout. |

The depolarizing gate order persists under any fixed polynomial width ceiling $`D^c`$ with $`c>0`$. At zero internal T count, depolarizing noise requires exponential width. The ground-state replacement channel in the table combines relaxation with dephasing. [Matched comparison](science/thermal_model.md#changing-only-the-replacement-state) · [Depolarizing bounds for varying payload, noise and accuracy](science/weak_noise_tradeoff.md) · [Clifford-only lifetime](science/clifford_lifetime.md)

### How rare can the second error be?

Keep the same payload, error target and $`D^2`$ width budget. Hold the total nonidentity Pauli probability at $`3/1024`$, as in the maximally mixed example. Let Z be the most frequent error and let $`v`$ be the combined X and Y probability. These are the errors that flip a stored syndrome bit. For independent draws the optimal processing cost changes even when $`v`$ tends to zero.

| Probability of flipping a record per wait | Optimal total internal T count for large $`D`$ |
|---|---:|
| $`v=a\ln D/D`$, fixed $`0\le a\le1/4`$ | Zero |
| $`v=(\ln D+\ln\ln D)/(4D)`$ | $`\Theta(D\ln\ln D)`$ |
| $`v=a\ln D/D`$, fixed $`a\gt1/4`$ | $`\Theta(D\ln D)`$ |

At $`a=1/4`$, the memory writes several syndromes into [one shared noisy word](science/biased_pauli.md#fitting-the-exact-quadratic-ceiling). Its error tends to zero and its width stays below $`0.975726D^2`$ for all sufficiently large $`D`$. The optimal leading coefficient remains unknown. [Width and gate tradeoff](science/biased_pauli.md#trading-width-for-processing) · [Quadratic-width transition](science/biased_pauli.md#4-the-transition-at-quadratic-width) · [Information bound](science/pauli_information.md)

### What can a loss report buy?

Each site independently loses its state with probability 40% per wait and immediately returns to zero. Each detector raises an alarm with probability 50% per site per wait. Keep the alarm rate fixed and vary the fraction $`s`$ of actual losses detected, with $`1/2\le s\le1`$. Every report wire counts, and stored reports face the same noise as the data.

**With unrestricted processing, arbitrarily accurate storage for every finite duration is possible exactly when $`s>3/4`$.** At or below this threshold a single wait forces at least 25% half-diamond error for one qubit at any width. Above it, active recovery works at logarithmic width for fixed accuracy. At 99% sensitivity even zero internal T gates suffice at polynomial width. The exact zero-T threshold remains open. [Detector model](science/flagged_loss.md) · [Two exact thresholds](science/flagged_loss.md#6-exact-thresholds-for-imperfect-reports)

## Research focus

**Can a jointly encoded qubit beat the rail gate count under pure amplitude damping?** Remove the reports and fix the survival probability of an excitation at $`b=7/8`$. Change only the factor $`a`$ by which a wait attenuates the off-diagonal entries of a qubit. Store one qubit with half-diamond error at most $`0.1`$. The entries give optimal total internal T counts for large $`D`$ and sufficiently large fixed $`C`$.

| Channel | Width ceiling $`C\log_2 D`$ | Width ceiling $`D^2`$ |
|---|---|---|
| Ground-state replacement, $`a=b`$ | $`\Theta(D\log D)`$ | Zero |
| Pure amplitude damping, $`a=\sqrt b`$ | $`\Omega(D/\log D)`$ lower bound, $`O(D\log D)`$ upper bound | Zero |

Both channels can protect a long syndrome history. The difference at small width is in what we can prove. Replacement occurs with a fixed probability independent of the input. Under pure damping, loss depends on the state. The [matched comparison](science/interpretation.md#the-unrestricted-pure-damping-comparison) explains why the stronger replacement bound stops here.

The [rail architecture](science/pure_damping_converses.md#5-optimal-gate-order-at-logarithmic-rail-width) achieves the optimal $`\Theta(D\log D)`$ gate count within its class. The same lower bound holds for [a separate syndrome processor](science/syndrome_processor.md) when a linear number of prescribed stages each use fresh independent workspace, pass on a bare qubit and send only a classical syndrome to the processor. Whether a general encoding can use $`o(D\log D)`$ gates remains open. [Unrestricted interval bound](science/thermal_converses.md#24-quadratic-interval-bound) · [Necessary block test](science/block_extraction.md)

## One qubit for one million waits

For a concrete comparison, use pure damping with independent loss probability $`1/8`$ per excitation per wait. The target is half-diamond error at most $`0.1`$, including all loss histories. Two circuits meet it under identical noise and gate rules.

| Circuit | Quantum excitations per wait | Peak live qubits, at most | T/T-dagger per internal gap, at most | Half-diamond error below |
|---|---:|---:|---:|---:|
| [Minimum fixed excitation count](science/rail_benchmark.md) | 32 | 4,096 | 40,664 | 0.090901246 |
| [Concatenated dual rails](science/compact_dual_rail.md) | 73 | 156 | 3,096 | 0.082790 |

The first circuit packs a quantum address into the position of each excitation. The second spends more excitations, uses just two sites per address, and corrects losses in small five-qubit blocks. The lower bound proves that 32 is the minimum fixed excitation count for the quantum register. Additional noisy classical records count toward width. The width and gate entries are budgets for these particular circuits. [Excitation converse](science/rail_excitations.md) · [Finite certificates](verification/thermal/README.md)

For fixed loss below one half and fixed payload, the asymptotic rail construction attains the optimal excitation count $`r`$ to within an additive constant using $`O(r)`$ live qubits and at most $`O(r)`$ T gates **in every internal gap**. The schedule spreads the decoding of rare erasure patterns over later waits. [Processing theorem](science/linear_rail_processing.md) · [Noisy classical memory](science/rail_serial_memory.md)

## Read the science

| Question | Reading route |
|---|---|
| When does a noisy history help? | [Identical readout rules](science/record_basis.md#5-using-the-same-rule-for-both-records) → [experimental controls](experiment/README.md#score-the-same-shots-with-identical-rules) → [native damping](science/thermal_examples.md) |
| Why is continuing processing necessary under depolarization? | [Pauli envelopes](science/pauli_envelopes.md) → [payload and time](science/control_cost.md) → [reliability](science/reliability_processing.md) |
| What changes under correlated Pauli errors? | [Joint fault bounds and a uniform circuit](science/biased_pauli.md#5-correlated-pauli-faults) |
| What does a counted correction circuit do? | [Five-qubit recovery](science/coherent_recovery.md) → [Tanner recovery and batching](science/tanner_memory.md) |
| Where can thermal noise support a quantum memory? | [Feasibility boundary](science/thermal_model.md) → [channel-dependent converses](science/thermal_converses.md) → [9-, 10- and 17-qubit circuits](science/thermal_examples.md) |
| What can an external test say about processing? | [Optional application to delayed-basis guessing](learning/README.md#optional-application) |

The [learning guide](learning/README.md) connects the [Watrous textbook bridge](learning/WATROUS_BRIDGE.md), [30 milestones](learning/MILESTONES.md), and [thermal reading route](learning/THERMAL_ROUTE.md). The [literature comparison](references/RELATED_WORK.md) identifies the inherited codes, decoders, and converse techniques. The [machine-readable guide](llms.txt) indexes the full proofs.

## Reproduce the finite checks

```bash
python3 -m pip install -r verification/requirements.txt
python3 verification/run_all.py
python3 verification/check_learning.py
```

The [verification guide](verification/README.md) covers the finite identities and circuit certificates. The [resource figures](verification/Graph/README.md) include independent checks of the plotted bounds. Gate budgets assume ideal processing between noise layers. Their physical implementation time and gate faults require a hardware model.

## Purpose and contact

The project is currently under collaboration, and the manuscript is being written. For questions, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
