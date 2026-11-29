# B11 resident GPU velocity Verlet

The initial domain is unconstrained, single-species shifted-force Lennard-Jones in a fixed periodic orthorhombic cell with velocity Verlet and f32 device state. The existing host-integration GPU offload supplies the all-pairs force shader and a performance control. Its seven existing tests executed on a 14-core Apple M3 Pro GPU with Metal in the preflight at `4940a3d`.

The device state owns positions, velocities, forces and per-atom scratch. Initialization uploads positions, velocities and fixed parameters, then evaluates the starting force on the device. Every subsequent step enqueues half kick plus wrapped drift, pair force, then the closing half kick. The initial version uses the all-pairs gather throughout. It has no per-step host neighbor build. The batches are submitted without mapping device state. An explicit observation copies the requested state into staging and fences the queue. Record pipeline submissions, initial upload bytes, later upload bytes and mapped readback bytes.

The library path must expose a real resident step and explicit observation. The runner path must make the execution mode an explicit request, report errors for unsupported configurations and preserve the global step and output cadence. If full-rate conservation statistics are emitted, collect their scalar inputs at the same physical steps as the CPU path. A requested frame or checkpoint may synchronize state at its configured cadence.

Compare on an actual Metal device. Start with the existing single-precision snapshot tolerance of 1e-3 with a unit force scale floor and the 256-atom C1 NVE fixture. Verify convergence over the same physical duration at timesteps 0.004 and 0.002 in reduced units. Preserve signed energy error and baseline CPU and current host-offload results. Verify explicit observation equivalent to the corresponding step after an unobserved batch. The transfer count after a batch of at least 32 steps must show zero full-state mappings and uploads between the initial upload and the requested observation.

Benchmark the actual run loop against the serial native and existing GPU offload controls at matched atom counts and output cadences. Separate initial device startup, use a completed submission fence at the end of every timed repeat, and record both execution and requested observation transfers. Record losses as well as gains.

## Initial resident execution

The first 32-atom test ran 32 steps on Metal with zero state readback and zero additional uploads before observation. A complete mapped observation was 1,408 bytes. The trajectory and forces matched bit for bit between one unobserved batch and observations every four steps. The final positions, velocities, forces, potential and virial passed the f64 CPU comparison. Both tests executed with a real GPU required. These checks cover the device step API.

The full-rate history maps 12 bytes per completed step. The 72-atom test compared 261 compact records and explicit observations at each step. The maximum normalized relative error over the three recorded scalars was 9.58e-8 against the registered tolerance of 2e-6. The final states matched bit for bit. The 256-atom CLI exercise checks a fixed duration of 1.2 reduced time units at both 0.004 and 0.002. The maximum absolute energy change divided by initial kinetic energy must stay below 0.005 at each timestep, and the finer step's value must stay below 70% of the coarser value.

On Metal, the CLI returned normalized maximum energy changes of 0.00043370 and 0.00011741 at the two timesteps. Both values passed and their ratio was 0.271. The records contained 301 and 601 samples, including the initial sample from the same compact reduction. The runs each uploaded 6,272 bytes and mapped full state at nine observation points. The total mapped lengths were 104,988 and 108,588 bytes including both full snapshots and compact energies. Oversized FCC and XYZ inputs and an initial f32 energy overflow failed before any output was opened. The separate unsupported electrostatics check also preserved the output file.

The release ladder records 200 steps, one warmup and five timed repeats for each CPU, host all-pairs GPU, host CSR GPU and resident run at 256, 864 and 2,048 atoms. Use one host Rayon thread. Record all timings, including cases where resident all-pairs loses to the CPU or the CSR path.

| Atoms | CPU f64 | Host GPU all-pairs | Host GPU CSR | Resident GPU |
| --- | ---: | ---: | ---: | ---: |
| 256 | 0.3024 | 0.4215 | 0.3944 | 0.4579 |
| 864 | 1.1737 | 0.8208 | 0.6670 | 0.4609 |
| 2,048 | 3.3305 | 1.6190 | 1.5791 | 0.6454 |

Values are milliseconds per step, using the median of five wall-time means at `2b716bbe` on a 14-core Apple M3 Pro GPU with Metal. Both local validation campaigns were active during measurement. The ladder excludes device setup and the initial force. It includes full-rate conservation records and the resident path's final fenced full-state observation. File output is outside this timing protocol. At 2,048 atoms the resident run was 5.16× faster than the single-thread CPU and 2.45× faster than host GPU CSR. The CPU remained faster at 256 atoms. Raw repeats and transfer counts are retained in `target/b11-evidence/ladder-2b716bbe/`.

## Reproduction on the integrated core

Rebuild the release ladder on `451b08d9` and execute the 2,048-atom, 200-step workload on the same Metal device. In each of five paired repeats, run single-thread CPU f64, host GPU CSR and resident GPU in a different order. Each invocation warms up with one separate trajectory. Time the complete in-process loop with full-rate conservation records and the resident path's final fenced observation. The local B10 DFT calculations were active during the measurement.

| Engine | Median wall-time mean (ms/step) | Median paired speedup of resident GPU | Range across pairs |
| --- | ---: | ---: | ---: |
| CPU f64 | 1.7907 | 3.40× | 3.36–3.44× |
| Host GPU CSR | 0.9444 | 1.79× | 1.56–1.82× |
| Resident GPU | 0.5268 | | |

Every timed run reported the ladder's Healthy endpoint energy-drift verdict. The resident path uploaded zero bytes during the timed interval, with 92,512 mapped bytes across the compact history and final full-state observation and two compute submissions. The twelve resident GPU regression tests also passed with a hardware adapter required on the integrated core. The timings above describe the paired 2,048-atom case. The earlier ladder sampled three sizes while the B08 and B10 campaigns were active.

Build and run with `RAYON_NUM_THREADS=1`. Invoke `gpu_ladder ENGINE 2048 200 1` for each engine and repeat the orders `cpu gpu-csr resident`, `resident gpu-csr cpu`, `gpu-csr resident cpu`, `cpu resident gpu-csr` and `resident cpu gpu-csr`. The executable hash, raw CSVs, device logs and paired statistics are in `target/b11-evidence/paired-integrated-451b08d9/`. The hardware test log is `target/b11-evidence/integrated-gpu-88aeb5cb.log`.
