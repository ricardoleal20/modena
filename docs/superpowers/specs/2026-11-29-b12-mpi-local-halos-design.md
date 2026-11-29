# B12 persistent MPI local state

The initial domain is a homogeneous or typed pair potential with velocity Verlet in a fixed periodic orthorhombic cell. Each owned atom has one rank, an exact `u64` ID, a species, mass, charge and Cartesian state. The legacy two-rank driver retains a replicated-system control for force and trajectory checks.

Halo exchange sends only atoms whose positions can be within the interaction radius plus skin of the receiving rank. Compute admission against the periodic distance to the recipient's subdomain. Each edge of the decomposition must support the one-rank halo. Preserve each peer's send order and retained local indices to place reverse forces. Keep the local combined view and neighbor list across steps. Rebuild when identities or pair policy change, or when the skin displacement criterion requires it. Report sent and received atoms, bytes and rebuild counts.

Each rank applies the first half kick and wrapped drift only to its owned atoms. Before force evaluation, classify ownership from the new Cartesian positions and migrate only the atoms with a new owner. Use an integer count exchange and typed point-to-point payloads. Transfer the complete mechanical state needed for the closing half kick. Accept periodic, multi-domain and diagonal migrations. The exchange must include empty ranks. Sort the resulting local order by global ID for predictable communication and observation. Compute global energy, virial, kinetic energy, mass and momentum by scalar reductions.

Use exact wire identity at and beyond 2^53, including u64 maximum. On real 2- and 4-rank trajectories, force atoms across rank and periodic boundaries. Compare ownership, forces, energy, virial, mass and momentum with a replicated serial reference at fixed tolerances. Benchmark strong and weak scaling on the available host and distinguish rank-local communication measurements from multi-node throughput.

## Typed identity evidence

The former float encoding at `17c378e` omitted a real Lennard-Jones interaction when two neighboring ranks used IDs 9,007,199,254,740,992 and 9,007,199,254,740,993. All four ranks reported zero energy instead of −0.5939006503806857. The typed position/identity messages preserve those IDs and exercise near-maximum and maximum u64 IDs, empty ranks and reverse forces. The full legacy two-rank trajectory remains a separate test.

## MPI trajectory and halo results

The halo fixture passed under Open MPI with two and four ranks. The filtered halo sent 5 of 7 full-halo records on two ranks and 10 of 21 on four ranks, while forces, energy and virial agreed with the serial reference within `1e-10`. The test also covered diagonal admission, buffer reuse and invalidation, and exact reverse-force routing. A separate constructor regression rejects a radius at the rounded edge on a 14-cell axis, where the independent owner and minimum-image calculations can place an interacting pair on nonneighboring ranks.

The rank-local driver matched 64 serial velocity Verlet steps at both rank counts within a relative tolerance of `1e-9` with unit scale floor. The fixture preserved typed IDs, species, mass and charge through rank and periodic crossings, included empty ranks and exercised a direct multi-domain jump on four ranks. It rejected duplicate IDs and overflow of the reduced mass. Optional element strings and atomic numbers are left unspecified in the local `System`. The supported integration is native pair NVE in a fixed orthorhombic cell.

## Single-host scaling

Run `cargo build --locked --release -p modena-core --features mpi --example mpi_local_scaling` and launch the executable using `mpiexec -n 2 target/release/examples/mpi_local_scaling 12 8 8 200`. Replace the rank count with `4` for strong scaling and double the second replica count to `16` for weak scaling. The fixture initializes rank-local FCC state and executes twenty warmup and 200 timed Verlet steps, one Rayon thread per rank, preserving the total mass and recording communication and energy change. The timing is the maximum elapsed time across ranks. Results are medians of three interleaved runs on Apple M3 Pro and Open MPI 5.0.10. The concurrent aluminium reference and water validation were active on the host.

| Atoms | MPI ranks | ms/step | Outgoing bytes/step | Halo records per 200 steps | Rank rebuilds per 200 steps | Atom migrations per 200 steps |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3,072 | 2 | 3.073 | 114,760 | 358,400 | 184 | 161 |
| 3,072 | 4 | 5.851 | 362,704 | 1,132,800 | 553 | 399 |
| 6,144 | 4 | 8.790 | 477,457 | 1,491,200 | 595 | 563 |

The measured strong-scaling speedup from two to four ranks was 0.525×. Weak-scaling efficiency was 35.0% at 1,536 atoms per rank. On this host the extra ranks increased both the communication volume and local neighbor rebuilds. The counters include outgoing halo counts, forward records, reverse force records and migration records. MPI framing, migration count collectives and reductions are outside the byte count. The energy change per atom was `9.62e-7` in both strong-scaling runs and `1.19e-6` in the weak-scaling run. Raw repeats are in `target/b12-evidence/scaling-6e9d3e16/`. The study covers one host and two small rank grids.
