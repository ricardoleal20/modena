# B08 matched liquid-water density and RDF

Compare 64 rigid SPC/E waters with shifted-force LJ and matched exclusions in MODENA and OpenMM Reference 8.6.1 at 298.15 K and 1 atm. Use the accepted follow-up setting of 5 Å⁻¹ for direct Ewald in MODENA. Use the fixed 80³ reference mesh in OpenMM. Both use screening of 0.65 Å⁻¹ and a 5.5 Å real-space cutoff. The short direct cutoff comparisons and liquid pilot are recorded in the [B08 evidence](B08-NPT-PROTOCOL.md).

For both 0.5 fs and 0.25 fs timesteps, launch seeds 611 through 614. At each timestep use 5 ps of burn-in and 15 ps of production. Initialize all chains from the same fixed water geometry. Initialize OpenMM from the matching native starting frame and use independent bath, velocity and barostat streams. Use the respective constrained Langevin integrators and 5 ps⁻¹ friction. Attempt a volume move every 0.01 ps. Sample cells and coordinates every 0.05 ps. Each series retains 301 production frames including the burn-in boundary. Each engine uses one thread and at most two independently launched pairs run in parallel.

The independent OpenMM chain uses a fixed symmetric volume proposal and an explicit exclusive 11 Å lower edge bound. MODENA draws symmetric log-volume proposals. Compare oxygen RDF bins of width 0.05 Å through 5.4 Å, normalized by the exact shell volume, instantaneous cell volume and the number of unordered oxygen pairs. The first-shell count is the mean number of oxygens within 3.35 Å of each oxygen.

Compare matched engines at both timesteps and compare both timesteps within each engine. Calculate the paired differences for density and first-shell count by replicate, and the seedwise RDF RMS difference in bins centered at or above 2.2 Å. Apply a multiplier of 4.5 to the standard error over the four replicates. The complete intervals must lie inside 0.03 g/cm³ for density, 0.25 molecules for first-shell count and 0.15 for RMS of the dimensionless RDF. Also require at least 20 effective observations per chain for density and first-shell count and apply the same scalar limits to the retained first-half versus second-half contrasts. Require all sampled rigid distances to lie within 1e-6 Å. A result with inadequate sampling or a stationarity interval crossing a limit is inconclusive.

The runner `bench/b08_liquid_campaign.py` uses the frozen release binary and the isolated OpenMM environment. A separate 200-step preflight exercises file I/O and aggregation for seed 611. Record all trajectory samples, the exact executable hash, package versions, raw reports and failed cases.

## Measured liquid results

All eight paired jobs completed. The maximum sampled bond error was `1.54e-8` Å in MODENA and `1.49e-8` Å in OpenMM. Each trajectory contributed 301 production observations. The scientific result was **Inconclusive**.

| Timestep | MODENA mean density (g/cm³) | OpenMM mean density (g/cm³) | Paired difference interval (g/cm³) |
| --- | ---: | ---: | --- |
| 0.5 fs | 0.90982 | 0.90403 | [−0.01476, 0.02634] |
| 0.25 fs | 0.90904 | 0.91452 | [−0.03707, 0.02611] |

Coordination and oxygen RDF passed the margins for all four engine and timestep contrasts. Their largest upper bounds were 0.145 molecules for coordination and 0.099 for RDF RMS. The 0.5 fs density contrast lay within the 0.03 g/cm³ margin. The 0.25 fs density contrast and both within-engine timestep density contrasts crossed this margin. All four density stationarity comparisons crossed a limit. The minimum effective sample size was 7.82 for density and 19.12 for coordination, against the required 20.

The records are in `target/b08-evidence/liquid-campaign-358210a/` with per-seed `pair.json` and `samples.npz`, the frozen `manifest.json`, and `analysis.json`. MODENA ran the release binary with SHA-256 `d6edaeb007c75f9b145dd8fc99acf0bc93400e35883cfd834f9d01638ad8163f`. The reference used OpenMM 8.6.1 in Reference mode with NumPy 2.2.6. The process exit code was 1 because the aggregate scientific criteria were inconclusive, and all eight paired job statuses were zero.

The archived OpenMM samples contain oxygen coordinates and the recorded maximum rigid bond error. The complete MODENA XYZ contains all atom coordinates. Future bond checks reject nonfinite coordinates before updating the maximum.
