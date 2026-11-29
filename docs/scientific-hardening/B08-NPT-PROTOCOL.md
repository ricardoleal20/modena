# B08 volume measure and reference preflight

The [paired liquid follow-up](B08-LIQUID-DENSITY-RDF.md) completed both timesteps. Coordination and RDF passed their comparison margins. Density remains inconclusive at the achieved sample size.

## Ideal rigid-gas case

The gas gate targets the molecular Monte Carlo kernel at reduced temperature 1 and pressure 0.01. Use four disjoint rigid water triples in a cubic cell. The trial model contributes exactly zero energy, forces and virial. The fixed guard radius is 2, so trial edges greater than 4 are admissible and the analytic support is `V > 64`. Use O–H length 1 and H–O–H angle 109.47°, with the ordinary MODENA water masses. Use symmetric log-volume increments with half-width 0.8. Every call attempts a move and any rejected call contributes its retained volume to the chain.

Register eight independent seeds `401` through `408`. Start them at cubic volumes `128, 216, 343, 512, 512, 729, 1000, 1331` respectively. Place centers at fractional triples `(1/4,1/4,1/4)`, `(1/4,3/4,3/4)`, `(3/4,1/4,3/4)`, `(3/4,3/4,1/4)` with distinct fixed rotations. Before the first draw, record the complete position, velocity, masses, constraints and cell files. An equivalent boundary-image representation of the same state is a deterministic comparison and is excluded from sample-size accounting. Use 4,096 burn-in attempts and 65,536 retained attempts per seed. Sample one volume per retained attempt, including repeats, without thinning or replacing chains.

The independent `bench/b08_ideal_volume.py` oracle calculates moments and the CDF of Gamma shape 5, rate 0.01, conditioned on this support. Probe the empirical CDF at volumes 200, 300, 500, 700 and 900. Report per-seed means, mean squared deviations about the analytic mean, empirical CDFs and autocorrelation diagnostics. Use positive-pair ESS for volume and each observable. Require pooled ESS of at least 1,000 for each quantity, at least 100 per chain, and report the eight estimates separately. Use the mean and standard error of the eight independent chain estimates with a multiplier 4.5 to form the confidence intervals. For acceptance, require every interval to lie within 2% of the analytic mean, 8% of the analytic variance or 0.02 absolute CDF error, as applicable. Intervals crossing an acceptance boundary are inconclusive unless they fall entirely outside the allowed range. Keep original chain outcomes and verify rigid distances separately. Freeze the exact harness and machine identifiers before launching the gate.

The Rust example `b08_ideal_water` calls the managed production barostat hook with independent zero-interaction models and cutoff 2. Initial velocities are all zero. Record all 69,632 draws per chain as little-endian float64 volumes. Verify all 12 intramolecular distances after every attempt with an absolute tolerance of 1e-10 in reduced length. For the equivalent-image control, add one whole cell edge to selected Cartesian coordinates of the H atoms at seed 401. Require bitwise agreement of the retained volumes for the first 1,024 attempts and the same distance tolerance. `bench/b08_analyze_ideal.py` computes the statistical gates from the binary logs with FFT autocovariances and the initial positive sequence estimator.

The gate probes the sampled distribution in `dV` with the volume guard represented explicitly. The ideal ensemble can populate the boundary region, so it is sensitive to both boundary handling and the Jacobian.

### Ideal-volume result

The release run of `14037c8` passed all seven statistical gates over 524,288 retained draws. The measured mean was 501.6535, with interval [498.3486, 504.9584] and reference 500.2360. The variance about the exact mean was 50,196.36, with interval [49,077.05, 51,315.68] and reference 49,920.64. All five CDF intervals lay within the registered limits. The smallest pooled effective sample size was 76,702.8. Between 66.92% and 67.30% of attempts accepted by seed. The largest bond error was 4.60e-14 in reduced length and the equivalent-image run matched all 1,024 volumes bit for bit. Raw chains, per-chain results, analytic checks and the source receipt are in `target/b08-evidence/final-science-14037c8/`.

## Runner limits and continuation

The molecular controller validates fixed initial geometry and the current box before using native electrostatics. Direct Ewald bounds the reciprocal search to two million candidate index triples and estimates at most 50 million atom–mode phase evaluations. SPME bounds each mesh axis to 4,096 planes and caps its primary grids and influence arrays at 128 MiB per model. Total memory also includes other state, FFT plans and scratch. A proposal over a reciprocal resource limit returns an error before force evaluation or commitment, preserving the active neighbor data and the controller's random history. Review and regressions also exercised exact restart after a neighbor-bin crossing, invalid proposal phase, very large periodic anchor coordinates and an expansion that exceeds the dense grid budget.

## Independent liquid reference preflight

The local isolated Python 3.12.8 environment initialized OpenMM 8.6.1 on the `Reference` platform and evaluated the one-particle potential `x²` at `x=0.25 nm` as `0.0625 kJ/mol`. The native runtime reports Reference, CPU and OpenCL platforms. This checked installation with an actual force-provider call. Liquid snapshot and trajectory gates have yet to run.

| Reference input | SHA-256 |
| --- | --- |
| OpenMM 8.6.1, CPython 3.12 macOS universal2 wheel | `1ab4a634ae3d0b0784dc5731ae5efb658ec92baf0e4a139c72f6510309791d22` |
| NumPy 2.2.6, CPython 3.12 macOS arm64 wheel | `de749064336d37e340f640b05f24e9e3dd678c57318c7289d222a8a2f543e90c` |
| Installed OpenMM `spce.xml` | `8e95edc367de822c045985a039dfce565213adc09bcfdbb62652a454a6cf79c6` |

The downloaded wheel hashes matched the [OpenMM](https://pypi.org/project/OpenMM/8.6.1/) and [NumPy](https://pypi.org/project/numpy/2.2.6/) release records. The actual wheels and runtime receipt are retained under `target/b08-tools/openmm-wheels/`.

Use the SPC/E geometry and charges for both engines. The reference must explicitly match the MODENA force-shifted LJ function and zero intramolecular exclusions. The standard SPC/E XML alone does not provide that shifted-force Hamiltonian. Independently compare electrostatics convergence and cutoff behavior before matching liquid trajectories. Freeze the liquid parameters and evidence gates after Hamiltonian review and before its numerical outcomes.

### Frozen snapshot gate

Use 64 waters with initial density 0.997 g/cm³. Generate the production water lattice and displace each rigid water by the deterministic 0.13 Å sinusoidal perturbation in `b08_water_snapshot.rs`. Use the unchanged base and volume ratios 0.92 and 1.08 produced by the molecular geometry. Pass the exact cells and coordinates to OpenMM. Use 5.5 Å for both real-space cutoffs, 0.65 Å⁻¹ for Ewald screening, no LJ tail correction and no switching function. Compare the separate LJ and Coulomb contributions. The two engines use their native physical Coulomb conversion constants.

Run native direct Ewald at reciprocal cutoffs 7 and 8 Å⁻¹ and native SPME at the mesh settings derived from 6 and 12 Å⁻¹. Run independent OpenMM PME on the Reference platform with cubic meshes 48³, 64³ and 80³. The finest mesh is the reference for cross-engine comparisons. Record all raw terms and the actual native mesh. For each comparison take the maximum over snapshots of absolute energy error per water, component force RMS, absolute component force error, and the error in total energy change relative to the base volume. The last metric directly checks sensitivity of the MC exponent to Hamiltonian disagreement.

| Comparison | Energy per water (kcal/mol) | Component RMS (kcal/mol/Å) | Component max (kcal/mol/Å) | Volume energy change (kcal/mol) |
| --- | ---: | ---: | ---: | ---: |
| LJ | 1e-10 | 1e-10 | 1e-9 | 1e-8 |
| Direct Ewald convergence, 7 vs 8 Å⁻¹ | 2e-7 | 2e-6 | 2e-5 | 2e-5 |
| OpenMM PME convergence, 64³ vs 80³ | 2e-5 | 4e-4 | 3e-3 | 0.002 |
| Direct Ewald 8 Å⁻¹ vs OpenMM 80³ | 4e-5 | 7e-4 | 5e-3 | 0.004 |
| Native SPME 12 Å⁻¹ vs OpenMM 80³ | 3e-4 | 0.015 | 0.075 | 0.03 |

The native 6 Å⁻¹ SPME and OpenMM 48³ results are diagnostic. All listed gates must pass to use this snapshot set as the prerequisite for the planned matched trajectory comparison. The selected cutoff and cell sizes define a finite-system, shifted-force SPC/E benchmark. These comparisons establish only the force and energy evaluation on the registered snapshots.

### Snapshot result

The registered comparison ran on source `d85528c` with Rust 1.100 and OpenMM 8.6.1 Reference. LJ passed, with a largest force component difference of 8.62e-14 kcal/mol/Å. The native direct Ewald and OpenMM convergence gates passed. For native direct Ewald versus OpenMM, component force RMS reached 2.63e-5 kcal/mol/Å and the largest volume energy change discrepancy was 1.54e-5 kcal/mol.

The native 12 Å⁻¹ SPME candidate failed the energy-per-water gate. Its maximum difference was 0.00129988 kcal/mol per water, against the registered limit of 0.0003. Its force RMS and volume energy change discrepancy passed at 0.00309 kcal/mol/Å and 0.02392 kcal/mol, respectively. The frozen snapshot gate therefore failed for this SPME setting. Raw native snapshots, all three OpenMM resolutions and the comparison report are in `target/b08-evidence/snapshot-d85528c/`. The repeated comparison at `093056e` on the merged dependency lockfile gave the same gate outcomes.

### Direct Ewald liquid pilot

The passing direct-Ewald comparisons justify exercising the coupled path with that solver. Run the 64-water structure at 298.15 K and 1 atm with the same screened electrostatics, LJ cutoff, masses and exclusions as the snapshot gate. Use reciprocal cutoff 7 Å⁻¹ in MODENA and mesh 80³ on OpenMM Reference. Start the reference at the native initial frame. The independent baths use Langevin BAOAB and Langevin Middle, respectively, with a 0.5 fs timestep and a 5 ps⁻¹ friction coefficient. Attempt a molecular volume move every 20 steps. MODENA uses the registered log-volume proposal. OpenMM evaluates a separate symmetric-in-volume proposal with rigid coordinate scaling and the same exclusive minimum edge of 11 Å.

`bench/b08_liquid_pilot.py` records the native trajectory, independent OpenMM oxygen positions and volume/density series for 200 steps at one seed. At each registered sample, compare all 192 bond lengths against the rigid geometry and require maximum error below 1e-6 Å. This preflight checks data alignment, unit transport, constraints and the ability to execute the interacting runs. The matched density and RDF gate requires equilibrated trajectories, multiple independent seeds and both timesteps.

The pilot at `cb1d02a` completed with 11 aligned samples per engine. The maximum bond errors were 1.24e-8 Å for MODENA and 1.50e-8 Å for OpenMM. Both runs changed volume. Measured program wall times on Apple M3 Pro were 11.6 s for the native release CLI and 4.6 s for OpenMM Reference. Each used one engine thread while the B10 calculations were active on the same machine. These timings characterize this short run with the observed machine load. The raw deck, trajectories and record are under `target/b08-evidence/liquid-pilot-cb1d02a/`.

The final core at `14037c8` reproduced the pilot observables exactly and repeated the snapshot comparison with identical gate outcomes. Its independent pilot wall times were 7.6 s and 2.1 s. This variation supports using separately controlled timings for a performance claim. The repeat artifacts are in `target/b08-evidence/liquid-pilot-14037c8/` and `target/b08-evidence/final-science-14037c8/`.

### Reciprocal cutoff follow-up

For the same three registered snapshots, direct Ewald at 5 Å⁻¹ met the original direct-versus-OpenMM limits. The 4 and 4.5 Å⁻¹ variants exceeded those limits. At 5 Å⁻¹ the maximum force component RMS error was 2.61e-5 kcal/mol/Å and the volume energy-change error was 0.000545 kcal/mol. The median initial evaluation was 21.5 ms at 5 Å⁻¹ and 55.6 ms at 7 Å⁻¹.

At steps 20, 100 and 200 from the interacting pilot, direct Ewald at 5 Å⁻¹ again met the tolerances. The largest force component RMS difference was 2.59e-5 kcal/mol/Å and the largest relative energy-change difference was 0.000320 kcal/mol. The median initial evaluation was 17.3 ms at 5 Å⁻¹ and 44.8 ms at 7 Å⁻¹. SPME at 20 Å⁻¹ also met the snapshot tolerances in both sets. This follow-up identifies settings for the longer campaign. The data and exact modified comparison harnesses are in `target/b08-evidence/reciprocal-cutoff-pilot-2ac82d2/` and `target/b08-evidence/reciprocal-holdout-2ac82d2/`.
