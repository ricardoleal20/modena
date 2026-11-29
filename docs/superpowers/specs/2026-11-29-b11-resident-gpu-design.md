# B11 resident GPU velocity Verlet

The initial domain is unconstrained, single-species shifted-force Lennard-Jones in a fixed periodic orthorhombic cell with velocity Verlet and f32 device state. The existing host-integration GPU offload supplies the all-pairs force shader and a performance control. Its seven existing tests executed on a 14-core Apple M3 Pro GPU with Metal in the preflight at `4940a3d`.

The device state owns positions, velocities, forces and per-atom scratch. Initialization uploads positions, velocities and fixed parameters, then evaluates the starting force on the device. Every subsequent step enqueues half kick plus wrapped drift, pair force, then the closing half kick. The initial version uses the all-pairs gather throughout. It has no per-step host neighbor build. The batches are submitted without mapping device state. An explicit observation copies the requested state into staging and fences the queue. Record pipeline submissions, initial upload bytes, later upload bytes and mapped readback bytes.

The library path must expose a real resident step and explicit observation. The runner path must make the execution mode an explicit request, report errors for unsupported configurations and preserve the global step and output cadence. If full-rate conservation statistics are emitted, collect their scalar inputs at the same physical steps as the CPU path. A requested frame or checkpoint may synchronize state at its configured cadence.

Compare on an actual Metal device. Start with the existing single-precision snapshot tolerance of 1e-3 with a unit force scale floor and the 256-atom C1 NVE fixture. Verify convergence over the same physical duration at timesteps 0.004 and 0.002 in reduced units. Preserve signed energy error and baseline CPU and current host-offload results. Verify explicit observation equivalent to the corresponding step after an unobserved batch. The transfer count after a batch of at least 32 steps must show zero full-state mappings and uploads between the initial upload and the requested observation.

Benchmark the actual run loop against the serial native and existing GPU offload controls at matched atom counts and output cadences. Separate initial device startup, use a completed submission fence at the end of every timed repeat, and record both execution and requested observation transfers. Record losses as well as gains.

## Initial resident execution

The first 32-atom test ran 32 steps on Metal with zero state readback and zero additional uploads before observation. A complete mapped observation was 1,408 bytes. The trajectory and forces matched bit for bit between one unobserved batch and observations every four steps. The final positions, velocities, forces, potential and virial passed the f64 CPU comparison. Both tests executed with a real GPU required. These checks cover the device step API.
