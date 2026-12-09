# Measurement-Free Memory Cost

**What must a quantum memory do during a wait to keep an unknown qubit usable?** Data, syndrome bits and the controller all occupy noisy hardware. A device can correct errors between waits, or save enough information for a final decoder to correct them later. The choice trades physical qubits against the number of non-Clifford gates executed while the information is in storage.

The project counts every live qubit and every prescribed internal T or T-dagger gate. Independent noise acts on all sites in every wait. Between waits, global Clifford operations and input-independent fixed-state preparations are free. Encoding and final recovery may be arbitrary. The accuracy requirement covers inputs entangled with a reference. [Storage model](science/model.md) · [Thermal noise conventions](science/thermal_model.md)

## How the noise changes memory cost

| Storage task | What the constructions and lower bounds establish |
|---|---|
| Independent depolarization | At fixed sufficiently weak nonzero noise, one qubit, and fixed small error, logarithmic width suffices. At a sufficiently large constant times that width, the optimal total T count is $`\Theta(D\log D)`$ over $`D`$ waits. With zero internal T gates the required width is exponential in $`D`$. [Matching bounds](science/weak_noise_tradeoff.md) · [Clifford-only lifetime](science/clifford_lifetime.md) |
| Cold relaxation and dephasing | A stored zero is stable. A Clifford circuit can use that asymmetry to maintain a noisy syndrome archive and defer nonlinear recovery to the endpoint. At fixed payload, accuracy and sufficiently weak noise it uses $`O(D\log^2 D)`$ width and zero internal T gates. [Archive circuit](science/cold_archive.md) · [Larger sufficient noise region](science/thermal_inner_codes.md) |
| Pure amplitude damping at logarithmic width | With one excitation per quantum rail group, $`\Theta(D\log D)`$ total T gates are necessary and sufficient at fixed loss below one half and fixed accuracy. General encodings have a lower bound of $`\Omega(D/\log D)`$. The rail circuit supplies the unrestricted upper bound. [Interval converse](science/pure_damping_converses.md#lifetime-and-gate-consequences) · [Rail construction](science/linear_rail_processing.md) |

For a payload of $`k`$ qubits, the depolarizing result also tracks the noise strength $`\gamma`$ and target error $`\epsilon`$. When $`0<\gamma\le1/20`$ and $`\gamma D`$ is sufficiently large, the optimal gate order at long-batch width is $`\Theta(\gamma D[k+\ln((1+\gamma D)/\epsilon)])`$. This includes small payloads whose main expense is reliability over many waits. [Uniform width and gate bounds](science/weak_noise_tradeoff.md)

## One qubit for one million waits

Each excitation is lost independently with probability $`1/8`$ per wait. The target is half-diamond error at most $`0.1`$, including all loss histories. Two circuits meet it under identical noise and gate rules.

| Circuit | Quantum excitations per wait | Peak live qubits, at most | T/T-dagger per internal gap, at most | Half-diamond error below |
|---|---:|---:|---:|---:|
| [Minimum fixed excitation count](science/rail_benchmark.md) | 32 | 4,096 | 40,664 | 0.090901246 |
| [Concatenated dual rails](science/compact_dual_rail.md) | 73 | 156 | 3,096 | 0.082790 |

The first circuit packs a quantum address into the position of each excitation. The second spends more excitations, uses just two sites per address, and corrects losses in small five-qubit blocks. The lower bound proves that 32 is the minimum fixed quantum excitation count. The width and gate entries are budgets for these particular circuits. [Excitation converse](science/rail_excitations.md) · [Finite certificates](verification/thermal/README.md)

The asymptotic peak-processing question for the sharp-count rail construction is settled. For fixed loss and payload it attains the optimal excitation count $`r`$ to within an additive constant using $`O(r)`$ live qubits and at most $`O(r)`$ T gates **in every internal gap**. The schedule spreads the decoding of rare erasure patterns over later waits. [Processing theorem](science/linear_rail_processing.md) · [Noisy classical memory](science/rail_serial_memory.md)

## Research focus

**Can a general encoding retain one qubit under pure damping with logarithmic width and $`o(D\log D)`$ total internal T gates?** Fix loss at $`1/8`$ and half-diamond error at $`0.1`$. The rail gate order also holds when a prescribed stage follows each wait with a one-qubit handoff and sends its classical syndrome to a separate quantum processor. Any improvement must contain growing intervals that transmit a qubit with high accuracy and few internal T gates. A payload kept jointly encoded across waits remains a candidate. [Processor bound](science/syndrome_processor.md) · [Necessary block test](science/block_extraction.md) · [Research agenda](science/interpretation.md#the-unrestricted-pure-damping-comparison)

## Read the science

| Question | Reading route |
|---|---|
| Why is continuing processing necessary under depolarization? | [Pauli envelopes](science/pauli_envelopes.md) → [payload and time](science/control_cost.md) → [reliability](science/reliability_processing.md) |
| What does a counted correction circuit do? | [Five-qubit recovery](science/coherent_recovery.md) → [Tanner recovery and batching](science/tanner_memory.md) |
| Where can thermal noise support a quantum memory? | [Feasibility boundary](science/thermal_model.md) → [channel-dependent converses](science/thermal_converses.md) → [17-qubit native example](science/thermal_examples.md) |
| What can an external test say about processing? | [Delayed-basis guessing](science/guessing_processing.md) → [moment bounds](science/moment_processing.md) → [score decay](science/guessing_decay.md). The test is shared with [Lattice Memory Certification](https://github.com/GoGoKo699/Lattice-Memory-Certification). |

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
