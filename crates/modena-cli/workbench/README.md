# MODENA Workbench

Workbench creates a local, interactive HTML report for a CPU simulation. Each
report includes the viewer, its data and the MODENA license. Opening a report
requires a browser with JavaScript enabled. The viewer has no external scripts,
network requests, build tools or server.

## Make the first report

From the repository root with Rust 1.90 or newer, run

```sh
cargo run --locked --release --bin modena -- workbench -i examples/argon_nve.toml -o run.html
```

Open `run.html` in a desktop browser. If you already installed the CLI from this
checkout, use `modena workbench -i examples/argon_nve.toml -o run.html`.
Rebuild after changing any viewer asset. The output must be a new HTML file.
Its parent directory must exist. Relative report paths start in the working
directory. Simulation inputs resolve relative to the TOML file.

The example runs 256 argon particles for 2,000 NVE steps. Expect 21 frames
and 201 thermodynamic samples, including step zero. For smoother playback,
copy the TOML and set `trajectory_every = 10` and `log_every = 5` under
`[run]`. That records 201 frames and 401 samples with the same integration step.

The command performs a new run. It reads any requested restart but disables
configured trajectory, log, pressure and checkpoint writers. Existing files
stay untouched. To inspect a finished XYZ trajectory, choose **Open** in any
report and add its matching thermodynamic CSV. Select the run name to restore
the embedded data. Only open HTML from trusted sources. Reports contain the
sampled positions, measurements, input stem, element labels and run details.
Review them before sharing.

## Follow motion and inspect the measurements

1. Press **Space** to play. Use the arrow keys to step, the slider to scrub,
   and the speed menu to change playback. At 1× the player advances 12 recorded
   frames per second. The footer shows the physical time for the current frame.
2. Drag to rotate, scroll to zoom, and press **R** to reset the camera.
   **F** hides the panels and overlays for a particles-only view. **Esc**
   returns to the workspace.
3. Select an atom in the scene, in **Particles** or by its one-based number.
   Choose **Isolate** to see its recent trail. **Measure** then a second
   particle plots their separation through time. A measurement does not imply
   a bond. Display size and isolation have no effect on calculations.
4. Under **Analysis**, choose a variable, **Series**, **Histogram** or **Data**.
   Click the series to move to the nearest recorded frame. The readout shows
   a measurement only for an exact step match. **Range** applies an inclusive
   window to the analysis and exports. Playback covers the whole trajectory.
5. **Export** saves the selected series, bins or radial shells as CSV, a
   summary with the method and selection as JSON, or the full visible time
   step as a plain XYZ file. The XYZ snapshot contains all particles even
   in isolation mode. It does not preserve velocities or checkpoint state.

## Follow a separate simulation

In another terminal, run `modena run -i examples/argon_nve.toml` using a
configuration with both output writers enabled. The stock example finishes
quickly. A longer run gives more time to attach.

In the open report choose **Live** in desktop Chrome or Edge where
`showOpenFilePicker` is available. For this example choose reduced units and
enter **6.7184** for the cube length. Select the growing XYZ and optional CSV
together once the first XYZ frame has been written. The viewer requests
read access only to the selected files. The static **Open** option works
without the live file API.

The reader checks for size changes once per second. It reparses a bounded
snapshot on growth, accepts complete records and checks that previous samples
are unchanged. File truncation or a changed segment stops the connection.
Open a new segment separately. CSV buffers can flush after XYZ frames.
**Pause view** lets incoming data accumulate. **Jump to latest** catches up.
**Disconnect** stops file monitoring. These controls never pause or stop the
engine. The HTML report itself is written at the end of a run.

## Data and limits

- The CLI uses `Simulation::from_config_without_outputs` and `run_streaming`.
  It takes the initial positions before integration and the initial timestamp
  from `Thermo`. Subsequent `Frame` and `Thermo` events keep their global steps,
  including for resumed runs. The last integration step may fall between
  stored frames or samples. No frame is interpolated.
- **Data source** shows the run seed, ensemble, strides, pressure convention
  and energy advisory. The JSON export includes the engine's full-rate
  conservation summary in reduced units. An NVE advisory requires user-selected
  thresholds. NVT and NPT exchange energy. Scalar pressure omits constraint
  impulses. See [energy diagnostics](../../../docs/B06_ENERGY_DIAGNOSTICS.md).
- Positions use single precision in the engine report. Real output uses Å,
  ps, kcal/mol, K and atm. Reduced output uses σ, τ, ε, kBT/ε and ε/σ³.
  Read original engine files for text output precision. For imported XYZ,
  supply units explicitly. Particle identity follows row order. Swapping two
  indistinguishable atoms cannot be detected from plain XYZ.
- Imported XYZ supports standard coordinates and the MODENA typed schema.
  A trajectory without step labels uses zero-based frame indices and cannot
  be paired with CSV. Include `step=` in every frame comment to pair logs.
  The expected header is
  `step,time,kinetic,potential,total,temperature,pressure,virial`.
- Statistics use finite samples with equal weights, the arithmetic mean, sample
  standard deviation (n − 1), minimum and maximum. Correlated samples can make
  the sample spread a poor estimate of uncertainty in a mean.
- Only a known fixed periodic cube enables minimum-image distances and the
  instantaneous radial distribution. For NPT and noncubic cells the report
  shows direct distances. Leave the length blank for imported trajectories
  with changing or unknown cells. Trails skip jumps of at least half a known
  box edge on any axis and cover up to 40 previous intervals.
- For 2 to 800 particles, each of 60 shells up to L/2 counts unordered pairs
  once. Divide each count by `N(N−1)/2 × shell_volume / L³` to obtain g(r).
  This is a single-frame, all-species distribution. No temporal averaging
  or equilibration cutoff is applied automatically.
- The viewer is for bounded runs of up to 5,000 atoms, 100,000 frames, one
  million particle positions across frames and 150,000 thermodynamic samples.
  Imported files together must fit in 40 MiB and XYZ in 1.3 million lines.
  Larger runs need shorter segments or wider output strides.
- The command uses the CPU runner. It does not expose resident GPU or MPI
  execution, solver controls, a direct event socket or ART-MTS diagnostics.

## Tests

Run these from the repository root. Node 20+ is used only for the parser and
math tests. The optional end-to-end test uses Python 3.10+ with Playwright and
Chromium. Set `CHROMIUM_PATH` for an existing browser executable.

```sh
cargo test --locked -p modena-cli --test workbench
node --test crates/modena-cli/workbench/tests/*.cjs
cargo build --locked --release --bin modena
python3 crates/modena-cli/workbench/tests/browser.py target/release/modena
```

The browser test runs both CLI commands on the same short argon input in a
temporary directory, checks the samples against the text files, independently
calculates statistics, distances and shell counts, then exercises exports
and file following. It simulates the browser file picker and growing file
handles. OS permission prompts require a manual check.

The 48 px logo in `src/icon.txt` is the base64 PNG entry from the repository's
[MODENA favicon](../../../assets/brand/modena-favicon.ico).
