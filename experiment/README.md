# Proposed experiment | How long is an error record useful?

An encoded qubit has to survive several waits. After each wait we can set aside two qubits that tell us where a phase error may have occurred. During the next wait those records are as exposed as the data. Does restarting the code help once the old records can themselves be wrong?

**Prediction.** At the proposed settings, with the same phase noise on every qubit, storing the records in the Z basis should beat leaving a three-qubit code intact. Rotating only the old records into the X basis should reverse that comparison. The [finite theorem](../science/record_basis.md) gives the best achievable errors for the specified ideal circuits, including arbitrary joint recovery at the end. All numbers here are predictions. The hardware implementation, calibration, observations and uncertainties belong in a separate experimental paper.

## Start with five qubits

Use one central qubit and two pairs. The machine needs Clifford gates, control over relative phases, and terminal readout of all wires. The central qubit interacts with each partner. Additional routing and idle time must be measured on the chosen device.

1. Prepare a signed X, Y or Z eigenstate on wire 0. Initialize wires 1–4 to zero.
2. Apply CNOTs from 0 to 1 and 2, then Hadamards on 0, 1 and 2. Run the first noise interval on **all five** wires.
3. Invert the encoder. Wires 1 and 2 now hold the first syndrome. Leave them alone in the Z arm. In the X arm apply a Hadamard to each. Apply no correction.
4. Encode wire 0 with wires 3 and 4. Run the second interval on **all five**, including the old pair. Invert the second encoder. Undo the storage rotation on 1 and 2 in the X arm.
5. Measure all four partners in Z and the central qubit along the prepared axis. Use the two pairs to determine the correction at readout. No intermediate measurement, reset, classical record or feedback is required.

In the **hold** control, keep 0, 1 and 2 encoded across both intervals and decode once. Keep the other wires present and exposed. Match total elapsed time, including the internal gate window, using scheduled idles. For longer sequences give each new wait its own pair. Preserve every finished pair until final readout.

## What a device should show

Inject an independent Z with probability $`p`$ on each wire in each interval. Physically run each interval. The table reports the **mean probability of recovering the prepared sign**, averaged equally over all six inputs. Higher is better.

| Run | Wires | Waits | Injected rate | Z record | Hold | X record |
|---|---:|---:|---:|---:|---:|---:|
| Commissioning | 5 | 2 | 1/5 | 87.58% | 83.89% | 83.06% |
| Primary comparison | 9 | 4 | 1/16 | 97.10% | 92.62% | 91.26% |
| Weak-noise extension | 17 | 8 | 1/32 | 98.50% | 92.96% | 90.55% |

The first two rows deliberately amplify the signal beyond the rate range of the [asymptotic Pauli results](../science/biased_pauli.md). The third uses their upper rate limit. Each record arm uses 8, 16 or 32 CNOTs before routing, in the order shown. Hold uses four. Choose the nine-wire comparison for the main run because the smaller predicted gap is 1.36 percentage points and the circuit needs half as many CNOTs as the extension.

At two waits, extra measurements below and above $`p=0.08479`$ can probe the predicted change of sign for X versus hold. The ideal difference near the crossing is very small. Treat this scan as exploratory. At eight waits and $`p=1/32`$, the three oldest X pairs cannot change the optimal decision. Test the age dependence by also scoring the same shots with those pairs forced into the decision rule.

## How much gate noise can hide the effect?

Restarting the code costs twelve extra CNOTs in the nine-wire run. As a planning check, follow each CNOT, including those at the endpoints, independently with a uniformly chosen nonidentity two-qubit Pauli with probability g. Keep the prescribed phase flips, the ideal decision rules and otherwise perfect operations. The [calculation](../verification/record_gate_noise.py) propagates these faults through the actual reference gates, sums the distribution over all 512 readout strings and scores all six inputs.

| Fault probability g | Z record | Hold | X record | Z minus hold |
|---|---:|---:|---:|---:|
| 0 | 97.10% | 92.62% | 91.26% | +4.49 points |
| 0.5% | 93.51% | 91.77% | 88.02% | +1.74 points |
| 1% | 90.18% | 90.93% | 85.03% | −0.75 points |

Differences use unrounded values. The basis effect can remain visible even after the advantage over hold disappears. Before scaling up, repeat this comparison with the lab's routing, gate, idle and readout model. A vendor's average gate infidelity cannot be substituted directly for g. These are illustrative noise assumptions, with no device-independent hardware threshold.

## Freeze the decoder before collecting data

At the primary setting the Z arm uses all four pairs. The X arm uses the most recent three. Hold uses its only active pair. For each used pair, count one if it reads 11. An odd count prescribes a logical X. This reverses the measured sign on the Y and Z axes and leaves the X axis unchanged. The [general rule](../science/record_basis.md#2-what-one-noisy-pair-tells-the-decoder) depends on the chosen rate and the age of a pair. The fault masks never enter it.

Record one success or failure per attempted trial. Include every syndrome. Score missing or leaked readouts as failures and report their frequency separately. Keep the raw six input scores visible. If the ideal logical X error has probability $`e`$, the two X inputs always succeed and the other four succeed with probability $`1-e`$, giving mean $`1-2e/3`$. On hardware the raw score includes preparation and readout errors. It cannot by itself certify half-diamond error or a reusable quantum output.

## Controls and decision rule

* **Check the injection.** Draw a fresh mask for each independent trial and keep it inaccessible to the decoder. Verify the compiled gate sequence preserves the noise locations. Reject compiler substitutions that cancel known faults against later operations. Calibrate isolated X and Z eigenstates at each record age, including readout confusion, relaxation and correlated faults. In the ideal model the X label flips with probability $`[1-(1-2p)^\ell]/2`$ after $`\ell`$ extra waits and the Z label never flips.
* **Separate gate costs.** Interleave the three arms, all six inputs and a zero-injection run. Match timing and mapping between record arms, including the extra rotations. In a control run, apply each record's two Hadamards back to back just before storing it in Z. Keep both gates in the compiled schedule. Include an equal-duration bare qubit. Rotate which physical partners hold the oldest pair. A zero-injection or rotation penalty comparable to the observed effect prevents clean attribution to storage noise.
* **Measure the value of the record.** Rescore the same record shots using only the final pair. This isolates what the old readout contributes to this decoder. A separate physical hold circuit is essential because discarding earlier decisions still leaves the code restarts in place.
* **Plan precision.** One possible design uses 40 randomized blocks with 400 fresh trials per input per arm, or 96,000 per arm for the primary setting. Budget controls separately. For independent trials and equal counts $`N`$ per arm, subtract $`\sqrt{\ln(40)/N}`$ from each of the two observed differences, Z minus hold and hold minus X. Hoeffding's inequality for a difference of means and a union bound give simultaneous one-sided coverage of at least 95%. At the proposed count the subtraction is 0.62 percentage points. This calculation assumes independent masks and shots. For repeated masks, drift or correlated batches, plan the sample size and intervals with independent blocks as units before the main run.
* **Decide in advance.** Claim the full ordering only if both simultaneous lower limits are positive and the controls support the interpretation. If only Z beats X, report the basis comparison with its own uncertainty. If either comparison to hold fails, publish the signed differences and investigate the control data. Keep any retuned decoder analysis separate from the frozen test.

## Circuit and reproducibility

The [OpenQASM 2 generator and scorer](../verification/record_circuit.py) use the Python standard library. The commands below emit one trajectory and score an example readout, respectively.

```bash
python3 verification/record_circuit.py X +Y 2 1/5 --seed 42
python3 verification/record_circuit.py X +Y 2 1/5 --bits 11100
```

The scorer expects a complete binary readout. Count any missing or flagged leakage trial as a failure before calling it. Use `--` before the arm for a negative input, for example `--seed 42 -- Z -Y 2 1/5`. The example seed is for replay only. The generator uses increasing wire order, central bit first. Reverse a device string if it prints classical bit zero last. Each pair of barriers marks a noise interval. The file specifies Z injections and leaves physical delay, synchronization, layout and timing padding to the lab. Run the [gate audit](../verification/audit_record_circuit.py) and [probability checks](../verification/verify_record_basis.py) before adapting the circuit.

For reproducibility, retain the final compiled circuits, calibration snapshots, physical layout, timing, raw outcomes and mask-generation seeds with the experimental study. The primary plots should show the three six-state scores with intervals and the measured label-flip probability versus record age.

## Relation to experiments

[Schindler et al.](https://doi.org/10.1126/science.1203329) implemented repeated phase-error correction with feedback and ancilla reset. [Ristè et al.](https://doi.org/10.1038/ncomms7983) implemented both repetition-code parity measurements on five superconducting qubits. [Brown et al.](https://arxiv.org/abs/2605.06792) studied the timing of stabilizer readout in encoded Hamiltonian simulation. The specific question here is whether the storage basis of unmeasured, aging syndrome pairs changes the benefit of restarting a memory, counting every trial. Even a successful observation would leave asymptotic gate lower bounds and native device lifetime as separate questions.
