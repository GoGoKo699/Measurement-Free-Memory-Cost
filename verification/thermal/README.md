# Thermal-memory finite verification

The [thermal model](../../science/thermal_model.md), [cold archive](../../science/cold_archive.md), [finite inner codes](../../science/thermal_inner_codes.md), [converses](../../science/thermal_converses.md), and [native example](../../science/thermal_examples.md) contain the general proofs. This directory checks their finite channel identities, constructions, and certificates.

## Run

From the repository root:

    python3 -m pip install -r verification/requirements.txt
    python3 verification/run_all.py

The top-level command runs the existing depolarizing checks and the thermal suite. To run the thermal checks alone:

    python3 verification/thermal/run_all.py

Run without Python -O, because the certificates use assertions. Generated results and logs go to output/, which is ignored by Git. The expected/ certificates are never replaced by a verification run. File-mode outputs are deleted immediately before each child runs, so stale files cannot pass a missing-write regression.

## Core checks

| Verifier | Finite evidence |
|---|---|
| [syndrome_archives.py](syndrome_archives.py) | Native receiver and bath probes, occupation filters, the flagged instruments in the [processor bound](../../science/syndrome_processor.md), and native reset Kraus maps for all one- and two-site erasures on a five-qubit code |
| [channel_algebra.py](channel_algebra.py) | Kraus-frame lower bounds, thermal factorizations, cold record averages, and a small averaged-channel archive |
| [thermal_envelopes.py](thermal_envelopes.py) | Exact thermal rank loss and entanglement-breaking hazards, plus 1,024 three-site checks of the [dephasing probe](../../science/thermal_converses.md#24-quadratic-interval-bound) at the disk boundary |
| [stationary_record.py](stationary_record.py) | Exact extinction product, finite-field graph codes, normalized refresh, physical-thinning enumeration, and the r=8 example |
| [stabilizer_compiler.py](stabilizer_compiler.py) | Executed conditional-expectation compiler and the exact ten-qubit code certificate |
| [repetition_extension.py](repetition_extension.py) | Conditional logical-error distributions and rational sign certificates |
| [steane_rate_certificate.py](steane_rate_certificate.py) | Integer probabilities and rational logarithm bounds for the Steane rate refinement |
| [fixed_memory.py](fixed_memory.py) | Direct native-channel simulation of the finite memory |
| [exact_fixed_memory.py](exact_fixed_memory.py) | Rational Choi matrix and analytic half-diamond certificate |
| [audit_fixed_memory.py](audit_fixed_memory.py) | Independent all-integer Choi reconstruction from direct endpoint Kraus maps |
| [compact_records.py](compact_records.py) | [Decision tables and exact Choi matrices](expected/compact_records.json) for 9 and 10 wires, with [rational witnesses](data_only_dual.py) against arbitrary data-only recovery |
| [rail_benchmark.py](rail_benchmark.py) | Exact exclusion of 31 excitations, finite-field codes and cloner identities, outward error bounds and the 32-excitation circuit budget |
| [compact_dual_rail.py](compact_dual_rail.py) | Two-erasure correction in a five-qubit block, unequal child erasure probabilities, exact million-wait error bounds, and the width and internal gate ledger |
| [rail_masks.py](rail_masks.py) | Exhaustive ordinary and global decoding on 4,096 erasure masks, conditional logical-label counts, and the local-repair overlap example |
| [linear_rail_flags.py](linear_rail_flags.py) | Direct physical CSS dimensions on all 512 masks of nine shared groups, plus cumulative Pauli corrections with residual errors |
| [linear_rail_ram.py](linear_rail_ram.py) | Product-code erasure recovery, masked writes, certified reads and a finite adaptive sampling bound |

The [dual-rail certificate](expected/compact_dual_rail_results.json) checks a second implementation at the same loss rate, horizon and accuracy target. See the [circuit and resource comparison](../../science/compact_dual_rail.md) for the 73-excitation schedule.

The [rail benchmark certificate](expected/rail_benchmark_results.json) verifies one million waits at loss probability 1/8, including the compact circuit's error below 0.090901246 and its budget of 40,664 T gates per gap. The [mask certificate](expected/rail_masks_results.json) identifies 1,168 masks where a global solve succeeds using partial records after ordinary decoding fails. The [arbitrary-rank completion circuit](../../science/rail_processing.md#3-decoding-in-a-fixed-measurement-free-circuit) supplies the solver for rare masks.

For the [linear per-gap theorem](../../science/linear_rail_processing.md), the [CSS flag certificate](expected/linear_rail_flags_results.json) checks both Pauli sectors and the [serial memory certificate](expected/linear_rail_ram_results.json) checks the erasure and read/write primitives. The worst-gap complexity and long-run reliability follow from the proofs.

The small averaged-channel archive in channel_algebra.py and the fixed native circuit in fixed_memory.py are different checks. The 17-qubit reference and [shorter records](../../science/thermal_examples.md#3-shorter-records-under-native-damping) all use the same two native damping waits. The shorter circuits change the recorded parities and the terminal correction rule.

The [exact native certificate](expected/exact_fixed_memory_results.json) has a=31/32, b=961/1024, two noisy layers, and half-diamond error strictly below 0.0178685. The independent audit does not import the first implementation's decoder matrices or logical residuals. It reads the committed certificate and matches every normalized Choi entry exactly.

The [Steane certificate](expected/steane_rate_certificate_results.json) bounds the conditional hashing score at b=.9,a²=.32 by [0.000164603598007,0.000164603598019]. Its improvement over three-qubit repetition is a coding-rate comparison, not a proportional finite-memory-width claim.

## Optional code scan and figure

The [finite-code scan](finite_inner_code_scan.py) is exploratory. Its negative results are not converses. To reproduce its saved output:

    python3 verification/thermal/run_all.py --extended

The [region figure](figures/cold_memory_regions.png) shows the union of established sufficient tests and the cold feasibility boundary. Its [SVG](figures/cold_memory_regions.svg) and [boundary data](figures/cold_memory_regions.json) are committed.

    python3 -m pip install -r verification/Graph/requirements.txt
    python3 verification/thermal/plot_regions.py --check

This command regenerates the figure only under output/ and compares the numeric boundaries with committed data. The existing figure CI job runs it. Updating committed figure artifacts is a separate explicit operation:

    python3 verification/thermal/plot_regions.py --write-expected

All finite checks use the stated ideal-control model. They do not replace the asymptotic proofs, establish a complete thermal classification, or test noisy elementary gates.
