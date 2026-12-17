# Measurement-Free Memory Cost

**How much work must a quantum memory do between noisy waits to preserve an unknown qubit?** A device can correct errors as they occur, or keep a history of error syndromes for the final decoder. The data, the syndrome records and the controller all occupy the same noisy hardware.

Width counts every live qubit. Every site is exposed in each wait. The main comparisons use independent noise across sites and waits. In the gaps, global Clifford gates and fixed-state preparations independent of the input are free. Every prescribed T or T-dagger gate in those gaps counts. Initial encoding and final recovery may be arbitrary. The error guarantee includes inputs entangled with a reference. [Storage model](science/model.md)

## How the noise changes memory cost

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
| $`v=a\ln D/D`$, fixed $`0\le a\lt1/4`$ | Zero |
| $`v=(\ln D+\ln\ln D)/(4D)`$ | $`\Theta(D\ln\ln D)`$ |
| $`v=a\ln D/D`$, fixed $`a\gt1/4`$ | $`\Theta(D\ln D)`$ |

At exactly $`a=1/4`$, the minimum zero-T width is $`\Theta(D^2)`$. The constant needed to fit the exact ceiling remains open. [Width and gate tradeoff](science/biased_pauli.md#trading-width-for-processing) · [Quadratic-width transition](science/biased_pauli.md#4-the-transition-at-quadratic-width) · [Information bound](science/pauli_information.md)

### What can a loss report buy?

Suppose each site independently loses its state with probability 40% per wait and immediately returns to zero. A detector with 95% sensitivity and 1% false positives permits arbitrarily accurate storage with zero internal T gates at polynomial width. With equally frequent losses but uninformative reports, one wait forces at least 25% half-diamond error for one qubit at every width and gate count. The example charges every report wire and stores the history on noisy carriers. [Detector model and proof](science/flagged_loss.md)

## Research focus

**Can a jointly encoded qubit beat the rail gate count under pure amplitude damping?** Fix the loss probability at $`1/8`$ per site per wait, half-diamond error at most $`0.1`$, and a width ceiling of $`C\log_2 D`$ for a sufficiently large fixed $`C`$. Every encoding needs $`\Omega(D/\log D)`$ total internal T gates. A circuit with one excitation per rail group achieves $`O(D\log D)`$, and this order is optimal within that architecture. [Unrestricted interval bound](science/pure_damping_converses.md#lifetime-and-gate-consequences) · [Rail gate bounds](science/pure_damping_converses.md#5-optimal-gate-order-at-logarithmic-rail-width)

A circuit that hands off one bare data qubit and sends a classical syndrome to a separate processor after each prescribed one-wait stage also needs $`\Omega(D\log D)`$ gates. Whether keeping the payload jointly encoded across waits can achieve $`o(D\log D)`$ remains open. Any such circuit must contain increasingly long intervals that admit highly accurate transmission with few internal T gates and separately chosen encoders and decoders. [Processor bound](science/syndrome_processor.md) · [Necessary block test](science/block_extraction.md) · [Research agenda](science/interpretation.md#the-unrestricted-pure-damping-comparison)

## One qubit for one million waits

Each excitation is lost independently with probability $`1/8`$ per wait. The target is half-diamond error at most $`0.1`$, including all loss histories. Two circuits meet it under identical noise and gate rules.

| Circuit | Quantum excitations per wait | Peak live qubits, at most | T/T-dagger per internal gap, at most | Half-diamond error below |
|---|---:|---:|---:|---:|
| [Minimum fixed excitation count](science/rail_benchmark.md) | 32 | 4,096 | 40,664 | 0.090901246 |
| [Concatenated dual rails](science/compact_dual_rail.md) | 73 | 156 | 3,096 | 0.082790 |

The first circuit packs a quantum address into the position of each excitation. The second spends more excitations, uses just two sites per address, and corrects losses in small five-qubit blocks. The lower bound proves that 32 is the minimum fixed excitation count for the quantum register. Additional noisy classical records count toward width. The width and gate entries are budgets for these particular circuits. [Excitation converse](science/rail_excitations.md) · [Finite certificates](verification/thermal/README.md)

For fixed loss below one half and fixed payload, the asymptotic rail construction attains the optimal excitation count $`r`$ to within an additive constant using $`O(r)`$ live qubits and at most $`O(r)`$ T gates **in every internal gap**. The schedule spreads the decoding of rare erasure patterns over later waits. [Processing theorem](science/linear_rail_processing.md) · [Noisy classical memory](science/rail_serial_memory.md)

## Read the science

| Question | Reading route |
|---|---|
| Why is continuing processing necessary under depolarization? | [Pauli envelopes](science/pauli_envelopes.md) → [payload and time](science/control_cost.md) → [reliability](science/reliability_processing.md) |
| What changes under correlated Pauli errors? | [Joint fault bounds and a uniform circuit](science/biased_pauli.md#5-correlated-pauli-faults) |
| What does a counted correction circuit do? | [Five-qubit recovery](science/coherent_recovery.md) → [Tanner recovery and batching](science/tanner_memory.md) |
| Where can thermal noise support a quantum memory? | [Feasibility boundary](science/thermal_model.md) → [channel-dependent converses](science/thermal_converses.md) → [17-qubit native example](science/thermal_examples.md) |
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
