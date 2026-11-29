# B08 extended liquid density sampling

The first liquid campaign ran for 5 ps of burn-in and 15 ps of production. Coordination and RDF passed their comparison margins. Density was inconclusive and the minimum scalar effective sample size was 7.82. Use a separate campaign with the same 64-water Hamiltonians and statistical limits to increase density sampling.

Use seeds 715 through 718 at each of 0.5 fs and 0.25 fs. Burn 10 ps and retain 50 ps of production with observations every 0.05 ps. Both engines attempt a volume move every 0.005 ps. Preserve the native symmetric log-volume proposal, the independent OpenMM symmetric volume proposal and the same minimum cell edge, in addition to the constraints, friction, pressure and temperature. Run at most three independent seed/timestep pairs at a time. Retain all eight jobs, evaluate the existing density, coordination, RDF, stationarity, bond and effective-sample-size limits, and analyze this campaign on its own.

## Reference platform checks

The longer run uses the optimized direct Ewald release and OpenMM 8.6.1 CPU with one thread and deterministic forces. Check the CPU reference against OpenMM Reference using five archived snapshots from the first liquid campaign. Apply the earlier OpenMM convergence limits to both Coulomb and Lennard-Jones terms at fixed mesh 80³. Also run 400 steps on both platforms at 0.25 fs with the tighter move spacing and record the maximum sampled bond error.

All five platform comparisons passed. The largest differences were `1.67e-5` kcal/mol per water, `2.14e-5` kcal/mol/Å component RMS and `1.79e-4` kcal/mol/Å for any component. The largest change in the energy difference between those archived snapshots was `7.13e-4` kcal/mol. The 400-step pilot took 2.77 s on Reference and 0.66 s on CPU. Both had bond errors below `1.50e-8` Å. The full 200-step native plus CPU pilot passed at 0.5 fs with the new interval, and the default analysis reproduced the archived results exactly. The checks are in `target/b08-evidence/cpu-reference-check.json` and `target/b08-evidence/liquid-extended-preflight/`.

On the same five archived configurations, apply a contraction and expansion of 1.2% of the volume to the rigid molecular centroids. Compute each proposal's energy change separately on CPU and Reference. All ten comparisons met the existing `0.002` kcal/mol energy difference bound for Lennard-Jones, Coulomb and their sum. The largest error was `2.051e-4` kcal/mol. The detailed check is in `target/b08-evidence/cpu-reference-with-paired-volume-check.json`.

The longer campaign changes duration, move cadence and OpenMM platform together. It uses four seed-level replicates per contrast and reuses each root seed across the two timestep strata. Earlier campaign and pilot trajectories are outside those contrasts. The frozen longer run at `077d8a2b` retains OpenMM oxygen positions and measured maximum bond errors. The updated reproducer saves all OpenMM atom positions and recomputes the bond check during analysis when the new archive field is present. Step zero records the shared seed geometry before OpenMM's initial constraint projection and falls outside the production window.

## Measured extended campaign

All eight paired jobs completed and retained 1,001 production samples each. The maximum recorded bond errors were `1.52e-8` Å in MODENA and `1.49e-8` Å in OpenMM. The aggregate outcome was **Inconclusive** under the registered limits.

| Timestep | MODENA mean density (g/cm³) | OpenMM mean density (g/cm³) | Paired difference interval (g/cm³) |
| --- | ---: | ---: | --- |
| 0.5 fs | 0.90858 | 0.90796 | [−0.02889, 0.03011] |
| 0.25 fs | 0.91005 | 0.91297 | [−0.03047, 0.02463] |

Both engine comparisons and both within-engine timestep comparisons crossed at least one boundary of the ±0.03 g/cm³ density margin. Three of the four density stationarity intervals passed. The 0.25 fs MODENA interval crossed the margin at [−0.04936, 0.03631] g/cm³. Four chains had density effective sample size below 20. The minimum was 9.29 for MODENA at 0.25 fs with seed 717.

All four oxygen RDF and coordination comparison margins passed. Their largest upper bounds were 0.0541 for RDF RMS and 0.0796 molecules for the signed coordination contrasts. Coordination passed all stationarity intervals, and its minimum effective sample size was 31.17.

The source revision, OpenMM 8.6.1 CPU and NumPy 2.2.6 ran with MODENA binary SHA-256 `f2e8365be365d9c29288573b91c49c94248992489051dc0ac716e934b03f4277`. The retained manifest, eight run statuses, samples and analysis are under `target/b08-evidence/liquid-extended-077d8a2b/`. The campaign exited with status 1 for the aggregate scientific decision and recorded status 0 for all paired jobs. Reanalysis with the current reproducer matched the retained report exactly.

Run the same registered protocol from the repository root in an environment with the pinned OpenMM and NumPy versions.

```sh
python3 bench/b08_liquid_campaign.py path/to/modena path/to/results --profile extended --openmm-platform CPU
```

Run `bench/b08_liquid_campaign.py` with the tested Ewald release, Python 3.12, NumPy 2.2.6 and OpenMM 8.6.1. Use `--profile extended --openmm-platform CPU` to select the longer campaign. The runner records the exact release hash and the registered parameters before launching workers.
