# modena-cli

The command-line interface to **MODENA**, a molecular dynamics engine in Rust.
The executable is named `modena`. It reads TOML configurations and writes XYZ
trajectories and CSV thermodynamic logs.

From a [source checkout](https://github.com/ricardoleal20/modena), with Rust 1.90
or newer:

```sh
cargo install --locked --path crates/modena-cli
modena --help
modena check -i examples/argon_nve.toml
modena run -i examples/argon_nve.toml
modena run --diagnostics-json -i examples/argon_nve.toml
```

Example paths refer to files in that checkout. Output paths are relative to
the input file. See the
[quickstart](https://github.com/ricardoleal20/modena#build-and-run) and
[validation scope](https://github.com/ricardoleal20/modena/blob/main/docs/VALIDATED_SCOPE.md)
before interpreting results. MODENA is in early development.

Energy diagnostics include every integration step in reduced units. NVE
advisories require explicit `run.energy_error_thresholds` and otherwise remain
`Uncalibrated`; NVT/NPT have no NVE verdict. The optional JSON flag exposes the
whole report and a separate `run metadata = {JSON}` line (core ensemble, DOF,
pressure convention and optional provider identity). The energy diagnostics line
retains its existing format. See the [B06 metric definitions](https://github.com/ricardoleal20/modena/blob/main/docs/B06_ENERGY_DIAGNOSTICS.md).

For rigid-water NPT, try `modena run -i examples/chemical/water_npt.toml`.
Set `pressure_jsonl = "results/pressure.jsonl"` under `[run]` to record
diagnostic pressure tensors at the thermo cadence. Choose a separate output
path. The [migration guide](https://github.com/ricardoleal20/modena/blob/main/docs/releases/b07-pressure-api.md)
explains how this differs from the scalar CSV pressure and how v3 checkpoints
preserve pressure history.

## Workbench

MODENA Workbench is the official graphical interface. All browser assets
are bundled with the CLI. No separate frontend installation is needed.

```sh
modena workbench
modena workbench --no-open --port 8765
modena workbench -i examples/workbench/argon.toml
modena workbench -i examples/argon_nve.toml -o run.html
```

The first command opens the simulation builder in your default browser.
Choose an argon preset, change the parameters and select **Run simulation**.
Use **Download TOML** to save a reusable input. The second command prints a
private URL for manual opening. Keep the terminal running until you finish.

With `-i`, open the printed URL and select **Start**. Use **Step** while
ready or paused. **Stop** ends integration and leaves the report available
to download. With `-i` and `-o`, the CLI creates a new standalone HTML file
without starting a server. Workbench disables configured output writers.
See the [Workbench guide](workbench/README.md) for details and tests.

## Experimental ART-MTS

The `art-mts` command runs the coupled quartic oscillator experiment with
adaptive or fixed resolution. It accepts its own strict TOML schema, prints
one JSON summary, and optionally saves the accepted steps in a new CSV file.
Only a completed run exits successfully. A limit or exhausted menu reports
the last accepted state and exits with a nonzero status.

```sh
modena art-mts --input examples/art_mts/f64.toml --trace f64.csv
modena art-mts --input examples/art_mts/binding.toml --validated-filters
modena art-mts --input examples/art_mts/f64.toml --reuse
```

Both switches are opt-in for adaptive `estimate` or `interval` runs.
`--validated-filters` enables the two rejection tests adapted from
[ART-MTS v1.1.0](https://github.com/ricardoleal20/art-mts-method/tree/v1.1.0)
and preserves the order of surviving candidates. MODENA's `--reuse` adds
priority for previously accepted pairs, with fresh checks and fallback to the
ranked search. This can change the accepted trajectory. Set `reuse = true`
in `[search]` to enable it in the input file.

Here `--trace` resolves from the working directory. See the
[exercises and input schema](../../examples/art_mts/README.md)
for the adaptive, fixed, binding-energy and menu exhaustion cases.
The bounds apply only to the experimental quartic model.

## Resident GPU velocity Verlet

Build with the optional GPU backend and request resident integration explicitly.

```sh
cargo build --locked --release -p modena-cli --features gpu
./target/release/modena run --resident-gpu -i examples/argon_nve.toml
```

The resident mode supports fresh, fixed orthorhombic NVE runs for up to 8,192
free atoms with one shifted-force Lennard-Jones species and equal masses.
Use velocity Verlet and a cutoff shorter than half every edge. The device
keeps positions, velocities and forces in f32. The host reads compact
conservation records for every step and full state at requested output
boundaries. The CLI and thermo CSV report scalar pair pressure and virial.
Pressure JSONL identifies the unavailable tensor component and leaves the
endpoint scalar and interval null. The run prints host transfer counts and
reports a configuration error for unsupported inputs.

## Native LJ snapshot

`modena snapshot` reads exactly one strict JSON request from stdin and writes
one JSON response to stdout. It computes energy and forces through the existing
native shifted-force LJ pair model, without integration, velocities, simulation
configuration or output files. Errors have nonzero status and diagnostics on
stderr, without a partial response on stdout.

```sh
modena snapshot <<'JSON'
{
  "protocol": "modena-native-lj-v1",
  "units": {"length": "angstrom", "energy": "eV", "force": "eV/angstrom"},
  "atomic_numbers": [18, 18],
  "positions_angstrom": [[0, 0, 0], [4, 0, 0]],
  "cell_angstrom": [[20, 0, 0], [0, 20, 0], [0, 0, 20]],
  "pbc": [true, true, true],
  "sigma_angstrom": 3.4,
  "epsilon_ev": 0.0103,
  "cutoff_angstrom": 8.5,
  "skin_angstrom": 0.3
}
JSON
```

The response has exactly `protocol`, `units`, `energy_ev` and
`forces_ev_per_angstrom` (N rows of three values). Units/protocol match the
request; no stress property is exposed. The example returns energy about
-0.00897848103 eV and first-atom x force about +0.00560861341 eV/Angstrom.
The pair convention is U_sf(r) = U(r) - U(rc) + (r-rc) F(rc), with
F(r) = -dU/dr and zero interaction at/above rc.

All fields are required; unknown fields and trailing JSON are rejected.
Only homogeneous atomic numbers 1..118, finite N×3 positions, full PBC and
positive finite diagonal orthorhombic cells are supported. Sigma/cutoff must be
positive, epsilon/skin nonnegative, all finite. Cutoff plus skin must be at
most half each box length. Minimum-image neighbor pairs with squared distance
below 1e-14 Angstrom² are rejected rather than silently skipped. Input is
limited to 8 MiB, 100000 atoms and a dense native neighbor grid of 1000000 cells.
The snapshot streams candidates and stores at most 1000000 distinct half-pairs
within cutoff plus skin. Its single pair vector requests at most 16 MB on a
64-bit host (1000000 pairs of indices); this is not a total memory or CPU limit.
Neighbor construction fails before appending pair 1000001. Ordinary MD uses
its existing unrestricted neighbor list. Large periodic positions are reduced
with remainder arithmetic before binning;
overflow/nonfinite evaluation fails explicitly. There are no optional ASE or
NumPy dependencies for this command. The optional
[`modena.ase.ModenaCalculator`](../../python/README.md#modena-as-an-optional-ase-calculator)
consumes this protocol.

## Optional ASE EMT provider

Install the optional calculator in a local environment and discover its exact pins:

```sh
python3 -m venv .venv-ase
.venv-ase/bin/python -m pip install 'ase>=3.26,<4'
modena provider-info --python "$PWD/.venv-ase/bin/python" --timeout-ms 30000
```

`provider-info` writes one strict core JSON descriptor: installed ASE/NumPy
versions, EMT source SHA-256, bridge protocol, task, composition, units and
capabilities. Copy its exact `ase_version` and `model_sha256` into `[model]`
with `type="ase_emt"`, `composition="total"`, explicit per-atom
`atomic_numbers=[29,29,29,29]` for a one-cell FCC Cu structure, and the selected
`python` executable. Set `units="real"` and structure `mass=63.546` explicitly.
No chemical numbers or masses are inferred from cosmetic element labels.
The [Python example](../../python/README.md#optional-ase-emt) renders a complete
input using discovered pins.

This first provider supports seven standard metals (Al, Ni, Cu, Pd, Ag, Pt, Au),
fully periodic fixed-cell unconstrained NVE/NVT and total energy/forces/stress.
PBC is exactly `[true,true,true]`; only `asap_cutoff=false` is supported.
Charges, topology/electrostatics additions, constraints and barostats are rejected.
The provider manages neighbors. By default it starts a fresh Python process
for each snapshot. Set `transport="persistent"` in `[model]` to reuse the
process and calculator across evaluations. Both transports use the same
checkpoint identity. `timeout_ms` defaults to 30000 per evaluation.
Human run output names the installed provider/version; `--diagnostics-json`
includes its full core identity in metadata. Native runs need no Python/ASE.

Licensed under MIT. The complete notice is included in `LICENSE`.
