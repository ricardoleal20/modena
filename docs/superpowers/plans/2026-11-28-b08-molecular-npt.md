# B08 Molecular Monte Carlo Implementation Plan

> Use the subagent-driven development workflow to implement and review each engineering boundary. Execute the scientific checks against frozen inputs and retain the full results.

**Goal**. Support and assess isotropic NPT for periodic rigid SPC/E water in MODENA.

**Architecture**. Build each trial in separate native state. Commit the new cell, positions, forces, neighbor list and native model by swapping only when the move accepts. Constrained BAOAB handles the intervening fixed-volume dynamics.

**Tech stack**. Rust 1.90 minimum, existing ChaCha12 and native electrostatics, Python validation tools, independent matched reference.

**Spec**. [B08 molecular Monte Carlo design](../specs/2026-11-28-b08-molecular-npt-design.md).

## Constraints

Branch `ricardo/b08-molecular-npt`. Preserve the atomic MC code path, checkpoint format and random sequence, legacy scalar observables and B07 pressure availability rules. Use existing dependencies. Validate the stated orthorhombic native rigid-water and constrained BAOAB domain explicitly. Actual gates and evidence determine B08's scientific status.

## Task 1. Independent molecular geometry

Work in `crates/modena-core/src/barostat/molecular.rs` and wire its module in `crates/modena-core/src/barostat.rs`. Use `constraint_geometry` as the bonded-image authority. The geometry object owns the validated `Constraints` and minimum shortest side. Implement `new(&System, Constraints, cutoff: f64) -> Result<Self>` and `trial(&self, &System, log_volume_delta: f64) -> Result<Option<System>>`. Add a coherent public geometry interface and docs if useful for library callers. `None` denotes a finite, out-of-domain proposed volume. `Some` carries an independent trial system. Keep the result's forces unevaluated at this stage and document that precondition for callers.

- [ ] Write tests for two split waters in a noncubic orthorhombic box. Compute their expected mass centers independently from given whole-molecule coordinates. At proposed scales 0.9 and 1.1 check fractional centers modulo the proposed cell, all three minimum-image bond vectors, exact unchanged velocity bytes and the expected volume. Run the targeted tests to confirm the new functionality is absent, then implement it.
- [ ] Test a below-boundary contraction, a rounded no-op, missing/overlapping waters, loose bonds, unequal constraint count, nonfinite state and a nonorthorhombic cell. A rejected trial leaves the borrowed live state untouched. Confirm the represented candidate maintains all declared rigid lengths by checking candidate bond-image lengths as well as the old lengths. Record the selected tolerance and any domain boundaries before using the geometry for numerical sampling.
- [ ] Run targeted `modena-core` tests, formatting and relevant warnings-denied Clippy. Review and commit Task 1 once the geometry behavior can be exercised and its public contract is stable.

## Task 2. Atomic commitment from the runner

Modify `crates/modena-core/src/{barostat.rs,runner.rs,io/input.rs,config/validation.rs}`. Reuse the same native model builder and `NeighborList` pair policy for both active and spare force models. Introduce the separate `molecular_monte_carlo` input variant with the same numeric field names and unit conversions as atomic MC. Use the controller's own checkpoint kind, parameter comparison, counters and RNG validation. Extend the runner hook with managed model swapping via a default compatibility path for existing controllers. Make unsupported direct invocation fail visibly if it could bypass the transaction.

- [ ] First test acceptance, energy rejection, geometry rejection, evaluation errors and rounded no-ops using a test force model that records its cache changes. Use a distinct old and trial model and compare both mechanical and force/neighbor state. Check unchanged force model identity on rejection and swap on successful trial.
- [ ] Implement fixed interval and symmetric log-volume proposals. Carry the actual accepted E/F/W/S result to the B07 runner path. The exponent uses the measured `ln(V'/V)` and independent molecule count. Advance proposal RNG only on scheduled attempts and make its history deterministic and checkpointed. Validate before mutation and complete acceptance counters before swapping.
- [ ] Add runner tests for real/reduced units, positive matched BAOAB temperature, invalid topology and cell domain, pressure-output timing, and continuous versus split v3 checkpoint history. Retain the hardening checks for legacy atomic MC and all other barostats.

## Task 3. Predeclared independent acceptance

- [ ] Freeze the analytic gas and interacting liquid protocols in source and a manifest before sampling. Record temperatures, pressure and units, minimum volume, move width and timing, seeds, timesteps, force/reference descriptors, observables, uncertainty and resource bounds.
- [ ] In a zero-interaction water fixture, run the exact production trial kernel and compare its measured volume CDF and moments with an independent truncated Gamma oracle. Verify intramolecular distances and rotate/translate initially wrapped water. Retain all chains, proposal counts and failed/inconclusive outcomes. Test finite forward/reverse log ratios independently.
- [ ] Resolve a pinned SPC/E reference. Compare common snapshot energies up to a fixed offset, forces and volume differences with matched real/reciprocal and exclusion settings before sampling liquid. Evaluate density and oxygen RDF by matched ensemble at two timesteps and multiple seeds. Include effective samples and confidence limits. Failed prerequisites block dependent acceptance.

## Task 4. Ship the measured result

- [ ] Document supported scope, selected inputs, complete evidence and unsupported cases. Keep the pressure tensor diagnostic, even when the molecular MC measure passes. Run repository CI and review the final diff. Open an assigned/labeled B08 PR and integrate it after the dependency queue where the required checks and accepted scope permit. Preserve historical B05 and B07 records.
