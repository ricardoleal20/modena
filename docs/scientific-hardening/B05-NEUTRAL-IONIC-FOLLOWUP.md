# B05 paired neutral ionic snapshot follow-up

Compare the four neutral 64-ion cubic and orthorhombic displaced snapshots with seeds 31 and 59 from the frozen B05 roster. Keep both the original origin and a translation by fractional coordinates `(0.37, 0.61, 0.83)`. Evaluate the whole real plus reciprocal Coulomb model. The real cutoff is 0.49 times the minimum cell edge, and `a = 2.2` is the original normalization length.

First compare direct Ewald with dimensionless `(κa, kcut a)` pairs `(5.5, 64)` and `(6, 80)`. Require agreement within `1e-8` in absolute force RMS, maximum force, per-atom energy, per-atom scalar virial and maximum per-atom tensor error. Require relative force RMS within `1e-6`. Only a converged reference can qualify a mesh setting.

The SPME matrix crosses `κa = 3, 3.6, 4.2` with `kcut a = 64, 80, 96, 128`. At each registered force target, require absolute RMS at most target divided by `a²`, relative RMS at most target, maximum per-atom force error at most ten times target divided by `a²`, and per-atom energy error at most target divided by `a`. Apply ten times target divided by `a` to scalar and tensor virial errors. All eight evaluations must satisfy every limit. This scope isolates neutral small cells. The original charged, special-pair, 216-ion and default-selection results remain in the frozen campaign.

The timing reuses each initialized model and neighbor list. After five warmup evaluations, record five batches of five complete model evaluations with one Rayon thread. Include force reset, real-space force, reciprocal evaluation and tensor calculation. Compare against the converged `(5.5, 64)` direct control. Retain all candidates and per-snapshot timing ranges.

The matched-target timing comparison also evaluates direct Ewald with `κa = 2.4, 3, 3.6, 4.2` and `kcut a = 12, 16, 20, 24, 32, 40`, at the same real cutoff. Apply identical error gates to both methods. Within each tested matrix compare the fastest setting that meets the target across all eight evaluations, ranked by the median of the per-snapshot timing medians. Use the high-accuracy control as the comparison reference for all settings.

## Measured results

The direct controls agreed across all eight evaluations. The largest differences were `1.97e-14` in per-atom energy, `6.05e-13` in maximum force and `1.40e-13` in per-atom tensor virial. Eight SPME settings passed every `1e-3` limit. The fastest of those used `κa = 3.0` and `kcut a = 64`, with maximum relative force RMS `4.51e-4`. The fastest direct setting at the same target used `κa = 3.0` and `kcut a = 20` and had maximum relative force RMS `3.92e-4`. These timings precede the shared argument reduction below and rank only the tested settings.

| Target | Fastest measured SPME | Fastest measured direct Ewald |
| --- | ---: | ---: |
| `1e-3` | 4.147 ms/evaluation | 0.898 ms/evaluation |
| `1e-4` | No setting passed all limits | 1.682 ms/evaluation |

At `1e-3`, the tuned direct Ewald evaluations were 3.67–5.87× faster across individual paired inputs. At `1e-4`, direct Ewald reached a maximum relative force RMS of `3.32e-5` with `κa = 3.6` and `kcut a = 24`. This fixed-snapshot comparison covers four small neutral cells on one host, with B08 and B10 calculations running concurrently. The complete timings, raw errors and hashes are in `target/b05-evidence/neutral-ionic-equal-target/`.

## Reproduction

Use the retained frozen fixtures and the paired CPU example.

```sh
cargo build --release --locked -p modena-core --example spme_ionic_ladder
python3 bench/b05_equal_accuracy.py target/release/examples/spme_ionic_ladder target/b05-evidence/task8-frozen-20261110-v1 target/b05-evidence/neutral-ionic-rerun
```

## Shared argument reduction in direct Ewald

The reciprocal force and energy-only paths now compute sine and cosine together with `libm::sincos` for each phase. This reduces the two independent argument reductions to one, with the same order of force and energy accumulation.

Compare Rust 1.100 release builds before and after the change on the 64-water B08 molecular NPT deck. Run 300 steps with one Rayon thread, alternating build order across five paired repeats per reciprocal cutoff. At 5 Å⁻¹ the paired median speedup was 1.322×, with a range of 1.295–1.348×. At 7 Å⁻¹ it was 1.378×, with a range of 1.238–1.390×. All ten pairs produced byte-identical XYZ and pressure output and equal full-rate energy diagnostics. The 17 electrostatics, strain and molecular-NPT integration tests passed. Raw inputs, logs and binary hashes are in `target/b05-evidence/shared-ewald-phase/`.

## Neutral 216-ion size comparison

Select the same two displacement seeds and translations from the frozen cubic and orthorhombic 216-ion fixtures. Keep the numerical limits, direct convergence pair, tuned direct candidate roster and timing batches. At this size test SPME with `kcut a = 48, 64, 80` at each of `κa = 3, 3.6, 4.2`. Use the shared-argument-reduction Ewald code for both the timed direct settings and the convergence controls. Register this as a new size comparison with four fixtures at two origins each. Run the same driver with `--replicas 3` and a new results directory.

All eight direct reference convergence checks passed. At `1e-3`, the fastest eligible SPME setting was `κa = 3, kcut a = 64` at a median 6.230 ms per evaluation. Tuned direct Ewald used `κa = 2.4, kcut a = 16` at 3.974 ms and ran 1.47–2.97× faster across the eight individual inputs. That direct setting also met `1e-4`, with worst relative RMS force error `3.34e-5`. The closest tested mesh at that target reached relative RMS `1.24e-4` and no SPME setting met every criterion at `1e-4`. The ratios describe this single host run alongside other validation work. The 64-ion experiment above used a separate executable and timing run. Raw per-snapshot batches, errors and build identity are in `target/b05-evidence/neutral-216-matched-target/`.
