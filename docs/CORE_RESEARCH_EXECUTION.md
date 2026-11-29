# Remaining core research execution

The active goal is to finish the remaining core research cases and merge pending
PRs in dependency order. Branches created for this work start `ricardo/`.

Completion requires each backlog acceptance criterion supported by executed
evidence, reviewed changes and an assigned/labeled PR. Hardware/reference
requirements remain explicit; compile-only or synthetic fixtures do not close
scientific/runtime acceptance. Rejected optimization variants are legitimate
experimental outcomes, with measurements and reasons retained.

| Case | State | Dependencies / acceptance focus |
| --- | --- | --- |
| B01, B06, B09, B02 | Integrated in [#54](https://github.com/ricardoleal20/modena/pull/54), [#53](https://github.com/ricardoleal20/modena/pull/53), [#55](https://github.com/ricardoleal20/modena/pull/55), and [#56](https://github.com/ricardoleal20/modena/pull/56) | Scoped acceptance applies to the evaluated providers, diagnostics and native scratch workloads. |
| B03 | Integrated in [#57](https://github.com/ricardoleal20/modena/pull/57); all 96 prototype comparisons rejected in each measured protocol | [Verification and source epochs](B03_VERIFICATION.md), [timing and resource evidence](B03_PACKED_LAYOUT.md). The experiments evaluated scalar packed execution. |
| B04 | Integrated in [#59](https://github.com/ricardoleal20/modena/pull/59); geometry and initialized MACE parity evidenced | [Natural-rebuild follow-up](scientific-hardening/B04-NATURAL-REBUILDS.md) measured whole-step gains on moderate cells and confirmed the fallback overhead limit is still unmet. |
| B05 | Electrostatics calibration and the direct-Ewald optimization integrated in [#60](https://github.com/ricardoleal20/modena/pull/60) and [#71](https://github.com/ricardoleal20/modena/pull/71) | The [neutral ionic follow-up](scientific-hardening/B05-NEUTRAL-IONIC-FOLLOWUP.md) finds tuned direct Ewald faster at matched `1e-3` accuracy on the tested 64- and 216-ion cases. Shared phase reduction sped up single-thread 64-water NPT by 1.32–1.38× across two cutoffs. |
| B07 | Integrated in [#64](https://github.com/ricardoleal20/modena/pull/64); pressure Diagnostic | The v3 history follow-up rejects inconsistent topology. The [neutral-water NVE window](scientific-hardening/B07-RESULTS.md#neutral-water-nve-pressure-window) passed its direct Ewald checks. The tested SPME mesh failed conservative matching, and wider scientific acceptance remains Failed. |
| B08 | Molecular NPT integrated in [#66](https://github.com/ricardoleal20/modena/pull/66); rigid-gas gate passed | The [extended 64-water comparison](scientific-hardening/B08-DENSITY-SAMPLING-FOLLOWUP.md) passed coordination and RDF margins at both timesteps. Density remained inconclusive with an effective sample size as low as 9.29. |
| B10 | FCC aluminium reference and conservative-model workflow integrated in [#76](https://github.com/ricardoleal20/modena/pull/76) | The [refined evaluation](scientific-hardening/B10-AL-FCC-PROTOCOL.md#refined-dataset-and-model-evaluation) completed 28 labels and three passing controls. One acquired compression label passed QE convergence and entered a re-fit. The surrogate stayed paused because uncertainty exceeded its budget. |
| B11 | Resident Lennard-Jones NVE verified on Apple M3 Pro Metal | Twelve device tests and the CLI timestep refinement passed. The [paired reproduction](superpowers/specs/2026-11-29-b11-resident-gpu-design.md#reproduction-on-the-integrated-core) at 2,048 atoms measured 0.527 ms/step and median speedups of 3.40× over one CPU thread and 1.79× over host GPU CSR. The CPU was faster at 256 atoms in the original ladder. |
| B12 | Rank-local NVE and typed migration verified on two and four MPI ranks | Trajectories passed serial comparison. The single-host timing was 3.073 ms/step at two ranks and 5.851 at four for 3,072 atoms. See [the B12 evidence](superpowers/specs/2026-11-29-b12-mpi-local-halos-design.md). |

Source of truth: docs/research/2026-11-05-core-improvements/phase3_analysis/ACCEPTANCE-BACKLOG.md.
Execute per-case design, plan, implementation/review, validation and publication;
do not repeat closed B01/B02/B06/B09 work or overwrite prior evidence. Address
available independent work before asking for an external resource. No spending,
weight downloads or destructive actions inferred from the request.

## Selected domain and resource inventory (2026-11-06)

Historical observations at the original planning date follow. Integration and
evidence status for later work is recorded in the table above.

The user selected **FCC aluminium** for B10 before labels/model evaluation.
The known ASE venv has ASE/NumPy but no Torch/FAIR-Chem; pw.x is absent from
PATH. Local OpenMPI5.0.10 is available, and system metadata identifies Apple
M3 Pro with Metal. These inventory observations do not prove a current GPU
run, MPI trajectory, DFT convergence or ML inference. Fortran16.2 and make
are present; a Quantum ESPRESSO installation still needs preparation.

B04 has advanced from design preparation to independent work in its separate
worktree; its acceptance remains pending. B05 design preparation is available,
with implementation and acceptance pending. B03's packed prototypes use scalar
execution with an equivalent serial interleaved control. Production-auto remains
a separate control; results cannot reject unimplemented parallel/SIMD designs.

## B03 experiment delivery (2026-11-06)

Both frozen protocols retain 1,344 invocations each, plus 32 separate pilot
invocations. All 96 comparisons per protocol fail the fixed >=5% median full-step
gain and >=4/5 favorable-pair criterion; zero independent reproduction runs
trigger. Masks/identity, independent force/energy/virial and full-step/timestep
gates pass in the reviewed evidence. Large Cluster4 retained memory and timing
regressions reinforce rejection. The primary protocol retains snapshot Values
during steps; the separate snapshot-free protocol emits no vectors/full-state
SHA. No results are pooled across protocols and no candidate is promoted.

Final tested implementation epoch is `885a2ac26a3ac8a5f40f51a11dcd5095529ce5da`.
Task 3 freshly passes Python 3.12.8 benchmark discovery 47 tests (including 10 layout
tests and mandatory real Rust executable contracts), scoped benchmark Rust
7 integration + 4 example tests, fmt/clippy and Rust 1.90. Production core remains
tree `39b46c7496c6820219056fe38a821378a32633e8`, and Rust sources are unchanged
since reviewed `66af0e4`. Historical measured executable `5001bb6` and driver/audit
epochs stay intact; the fresh CI-contract executable `822b000` is a distinct epoch.
See [B03 verification](B03_VERIFICATION.md) for exact commands, hashes, counts,
resources and preserved artifact receipts. These checks do not establish a
remote CI result; the known Actions account/billing lock remains.

All three tasks and the final whole-branch review approved B03, delivered in
assigned/labeled open PR #57 against B02. [Review closure](B03_REVIEW.md) records
all controller decisions, the nonblocking writer Minor, workflow archive and
actual Community billing failure before any job step. Main CI's base-main
filter excludes the stacked PR. No additional merge was performed. B04 is
already active; do not restart it or treat B03 as completing the eight-case goal. B05/B07/B08/B10/B11/B12 still require their actual source,
implementation, validation, independent review and PR evidence. B10 remains
FCC aluminium; build-only GPU/MPI checks and unvalidated DFT/ML fixtures cannot
close their scientific/runtime requirements.
