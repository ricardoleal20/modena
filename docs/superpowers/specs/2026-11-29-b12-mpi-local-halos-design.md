# B12 persistent MPI local state

The initial domain is a homogeneous or typed pair potential with velocity Verlet in a fixed periodic orthorhombic cell. Each owned atom has one rank, an exact `u64` ID, a species, mass, charge and Cartesian state. The legacy two-rank driver retains a replicated-system control for force and trajectory checks.

Halo exchange sends only atoms whose positions can be within the interaction radius plus skin of the receiving rank. Compute admission against the periodic distance to the recipient's subdomain. Each edge of the decomposition must support the one-rank halo. Preserve each peer's send order and retained local indices to place reverse forces. Keep the local combined view and neighbor list across steps. Rebuild when identities or pair policy change, or when the skin displacement criterion requires it. Report sent and received atoms, bytes and rebuild counts.

Each rank applies the first half kick and wrapped drift only to its owned atoms. Before force evaluation, classify ownership from the new Cartesian positions and migrate only the atoms with a new owner. Use an integer count exchange and typed point-to-point payloads. Transfer the complete mechanical state needed for the closing half kick. Accept periodic, multi-domain and diagonal migrations. The exchange must include empty ranks. Sort the resulting local order by global ID for predictable communication and observation. Compute global energy, virial, kinetic energy, mass and momentum by scalar reductions.

Use exact wire identity at and beyond 2^53, including u64 maximum. On real 2- and 4-rank trajectories, force atoms across rank and periodic boundaries. Compare ownership, forces, energy, virial, mass and momentum with a replicated serial reference at fixed tolerances. Benchmark strong and weak scaling on the available host and distinguish rank-local communication measurements from multi-node throughput.

## Typed identity evidence

The former float encoding at `17c378e` omitted a real Lennard-Jones interaction when two neighboring ranks used IDs 9,007,199,254,740,992 and 9,007,199,254,740,993. All four ranks reported zero energy instead of −0.5939006503806857. The typed position/identity messages preserve those IDs and exercise near-maximum and maximum u64 IDs, empty ranks and reverse forces. The full legacy two-rank trajectory remains a separate test.
