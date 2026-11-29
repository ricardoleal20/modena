# B08 volume measure and reference preflight

## Ideal rigid-gas case

The gas gate targets the molecular Monte Carlo kernel at reduced temperature 1 and pressure 0.01. Use four disjoint rigid water triples in a cubic cell. The trial model contributes exactly zero energy, forces and virial. The fixed guard radius is 2, so trial edges greater than 4 are admissible and the analytic support is `V > 64`. Use O–H length 1 and H–O–H angle 109.47°, with the ordinary MODENA water masses. Use symmetric log-volume increments with half-width 0.8. Every call attempts a move and any rejected call contributes its retained volume to the chain.

Register eight independent seeds `401` through `408`. Start them at cubic volumes `128, 216, 343, 512, 512, 729, 1000, 1331` respectively. Place centers at fractional triples `(1/4,1/4,1/4)`, `(1/4,3/4,3/4)`, `(3/4,1/4,3/4)`, `(3/4,3/4,1/4)` with distinct fixed rotations. Before the first draw, record the complete position, velocity, masses, constraints and cell files. An equivalent boundary-image representation of the same state is a deterministic comparison and is excluded from sample-size accounting. Use 4,096 burn-in attempts and 65,536 retained attempts per seed. Sample one volume per retained attempt, including repeats, without thinning or replacing chains.

The independent `bench/b08_ideal_volume.py` oracle calculates moments and the CDF of Gamma shape 5, rate 0.01, conditioned on this support. Probe the empirical CDF at volumes 200, 300, 500, 700 and 900. Report per-seed means, mean squared deviations about the analytic mean, empirical CDFs and autocorrelation diagnostics. Use positive-pair ESS for volume and each observable. Require pooled ESS of at least 1,000 for each quantity, at least 100 per chain, and report the eight estimates separately. Use the mean and standard error of the eight independent chain estimates with a multiplier 4.5 to form the confidence intervals. For acceptance, require every interval to lie within 2% of the analytic mean, 8% of the analytic variance or 0.02 absolute CDF error, as applicable. Intervals crossing an acceptance boundary are inconclusive unless they fall entirely outside the allowed range. Keep original chain outcomes and verify rigid distances separately. Freeze the exact harness and machine identifiers before launching the gate.

This protocol does not establish any property of liquid water. The gate probes the sampled distribution in `dV` with the volume guard represented explicitly. The ideal ensemble can populate the boundary region, so it is sensitive to both boundary handling and the Jacobian.

## Independent liquid reference preflight

The local isolated Python 3.12.8 environment initialized OpenMM 8.6.1 on the `Reference` platform and evaluated the one-particle potential `x²` at `x=0.25 nm` as `0.0625 kJ/mol`. The native runtime reports Reference, CPU and OpenCL platforms. This checked installation with an actual force-provider call. Liquid snapshot and trajectory gates have yet to run.

| Reference input | SHA-256 |
| --- | --- |
| OpenMM 8.6.1, CPython 3.12 macOS universal2 wheel | `1ab4a634ae3d0b0784dc5731ae5efb658ec92baf0e4a139c72f6510309791d22` |
| NumPy 2.2.6, CPython 3.12 macOS arm64 wheel | `de749064336d37e340f640b05f24e9e3dd678c57318c7289d222a8a2f543e90c` |
| Installed OpenMM `spce.xml` | `8e95edc367de822c045985a039dfce565213adc09bcfdbb62652a454a6cf79c6` |

The downloaded wheel hashes matched the [OpenMM](https://pypi.org/project/OpenMM/8.6.1/) and [NumPy](https://pypi.org/project/numpy/2.2.6/) release records. The actual wheels and runtime receipt are retained under `target/b08-tools/openmm-wheels/`.

Use the SPC/E geometry and charges for both engines. The reference must explicitly match the MODENA force-shifted LJ function and zero intramolecular exclusions. The standard SPC/E XML alone does not provide that shifted-force Hamiltonian. Independently compare electrostatics convergence and cutoff behavior before matching liquid trajectories. Freeze the liquid parameters and evidence gates after Hamiltonian review and before its numerical outcomes.
