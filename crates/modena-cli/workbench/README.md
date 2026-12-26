# MODENA Workbench

Workbench is MODENA's official graphical interface. A live session lets you
control a CPU simulation from a local browser. A standalone report gives you
the same trajectory and analysis tools after the engine exits. Both modes
use the Rust CLI and require no JavaScript build step.

## Create a simulation in the browser

Install from this checkout once with Rust 1.90 or newer, then launch from any directory.

```sh
cargo install --locked --path crates/modena-cli
modena workbench
```

The CLI opens **New simulation** in your default browser. Keep the terminal
running. If the browser does not open, use the private URL printed in the
terminal. Pass `--no-open` to skip the launcher. The interface is embedded
in the CLI and uses no external services.

1. Pick **Quick run · NVE** for a short first run, **Argon · NVE** for the
   [standard example](../../../examples/workbench/argon.toml) or
   **Argon · NVT** for a thermostatted run.
2. Choose the number of FCC unit cells per axis and the lattice constant.
   Drag the preview to rotate the initial structure. A cube with `n` cells
   per axis has `4n³` atoms. The preview fits the box to the canvas.
3. Set the Lennard–Jones parameters, initial temperature, time step, seed,
   total steps and sampling intervals. Check the predicted frame count and
   simulated time. **Download TOML** saves a reusable input at any time.
4. Choose **Run simulation**. Integration starts automatically. Use the
   controls below to pause, advance one step, resume or stop.
5. Choose **Download report** to keep the results. After the run ends,
   **New simulation** returns to the setup screen. The browser remembers
   the form in this tab when session storage is available. Change one
   parameter and run again. Starting another run replaces the previous
   in-memory results.

The builder uses cubic periodic FCC argon in reduced units. NVE uses velocity
Verlet. NVT uses Langevin BAOAB with the selected friction, target temperature
and the same seed for initialization and the thermostat. The form allows 2
to 10 cells per axis, 1 to 1,000,000 steps and a cutoff no larger than half
the box length. The recording limits below also apply. Valid settings can
still yield unstable dynamics. Check the time step and lattice spacing if
energies diverge. For other supported models, units, structures and restarts,
load an existing input.

## Load an existing input

From the repository root with Rust 1.90 or newer, run

```sh
cargo run --locked --release --bin modena -- workbench -i examples/workbench/argon.toml
```

With the CLI installed from this checkout, use
`modena workbench -i examples/workbench/argon.toml`. The optional `--live`
flag makes the default mode explicit. The terminal prints a private URL on
`127.0.0.1`. Open it in a modern browser with JavaScript enabled. Keep the
terminal open. Workbench loads the initial state and waits for you.

The [example](../../../examples/workbench/argon.toml) simulates 256 argon
particles for 1,800 NVE steps. At the default speed limit, allow about
18 seconds or longer on slower hardware. The example records a frame every
four steps and a thermodynamic sample every two steps. A completed run
includes 451 frames and 901 thermodynamic samples, counting the initial state.

| Control | Effect |
| --- | --- |
| **Start** | Begin time integration from the loaded state. |
| **Pause** | Hold the engine at the next safe boundary. An in-progress step finishes first. |
| **Step** | Advance exactly one integration step from Ready or Paused. |
| **Resume** | Continue the same simulation, preserving the random state and energy monitor. |
| **Rate** | Cap integration at 10, 100 or 500 steps per second, or choose Unlimited. The physical time step stays fixed. |
| **Stop** | End integration early and keep all recorded observations. This run cannot resume after Stop. |
| **Follow latest** | Return to the newest positions after reviewing earlier frames. |
| **Download report** | Save a standalone HTML file after completion or an early stop. |

**Try it with the loaded file.** Press **Step** once. The upper counter shows step 1 while the
timeline still shows the initial frame. The preview displays current positions
without inserting an extra frame or sample. Step again to see the next
temperature measurement. After step 4 the next recorded frame appears.
Press **Resume**, then scrub backward. The simulation continues while you
inspect history. Click **Follow latest** to catch up.

The simulation bar controls Rust. The playback controls beneath the scene
operate on recorded frames. Charts, frame exports and statistics use the
recorded data even when the scene shows a preview. Data source displays
energy diagnostics through the last thermodynamic event and updates through
the actual last step at completion or stop.

### Session lifetime and access

- The CLI runs one simulation at a time. It selects a free local
  port unless you specify a port such as `--port 8765`. Keep the entire
  printed URL private. Anyone who can reach that loopback session with its
  URL can see the data and operate the same simulation.
- The browser receives Server-Sent Events directly from Rust. It sends
  same-origin control requests. No growing XYZ or CSV file is needed.
  Reopen the printed URL and select **Return to run** to reconnect from
  the builder. A run URL replays the sampled history. After an interrupted
  connection, the browser resumes from its last received event.
- Closing the tab leaves the process and running simulation active.
  Download a report before closing the process with Ctrl+C. A process exit
  discards unsaved session data. When using `-i`, run the command again
  for a fresh simulation.
- Select a trusted input with `-i`. Live and offline file modes read the
  requested structure or restart and disable configured trajectory, log,
  pressure and checkpoint writers.
  Use `modena run` separately when you need those outputs.

## Generate a report without a live session

```sh
cargo run --locked --release --bin modena -- workbench -i examples/argon_nve.toml -o run.html
```

This runs the input to completion. Open the new HTML file in a browser.
The separate [batch example](../../../examples/argon_nve.toml) uses wider
output intervals and produces 21 frames and 201 samples over 2,000 steps.
A relative report path starts in the working directory. The parent directory
must exist. The CLI refuses to overwrite a report. Simulation input paths
resolve relative to the TOML file.

An offline report contains the viewer, sampled positions, measurements,
input stem, element labels, run details and license. It works without a server.
Review the data before sharing and only open reports from trusted sources.
To inspect existing files, choose **Open** in an offline report and select
an XYZ trajectory and its optional matching CSV. Select the run name to
return to the original data.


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
   summary with the method and selection as JSON, or the current recorded
   frame as a plain XYZ file. The XYZ snapshot contains all particles even
   in isolation mode. It does not preserve velocities or checkpoint state.

## Follow a separate simulation from an offline report

In another terminal, run `modena run -i examples/argon_nve.toml` using a
configuration with both output writers enabled. The stock example finishes
quickly. A longer run gives more time to attach.

In an offline report choose **Live** in desktop Chrome or Edge where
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
engine.

## Data and limits

- The CLI uses `Simulation::from_config_without_outputs` in both modes.
  Live sessions use `run_controlled` and offline runs use `run_streaming`.
  The initial coordinates and time come from `trajectory_snapshot`.
  Subsequent `Frame` and `Thermo` events keep their global steps,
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
- Live Workbench uses the CPU runner. Resident GPU and MPI execution are
  outside this interface.

## Tests

Run these from the repository root. Node 20+ is used only for the parser and
math tests. The optional end-to-end tests use Python 3.10+ with Playwright and
Chromium. Set `CHROMIUM_PATH` for an existing browser executable.

```sh
cargo test --locked -p modena-core --test controlled_run
cargo test --locked -p modena-cli
node --test crates/modena-cli/workbench/tests/*.cjs
cargo build --locked --release --bin modena
python3 crates/modena-cli/workbench/tests/browser.py target/release/modena
python3 crates/modena-cli/workbench/tests/live.py target/release/modena
```

The live test launches real loopback sessions. It creates a custom NVT run,
replays the downloaded TOML offline and compares every frame, thermodynamic
record and native metadata field. It then runs the quick preset at mobile
width. The file-based checks cover single-step previews,
pause and resume, replay across multiple event batches, early stop and
offline downloads. They also compare the completed run against the offline CLI.

The file-based browser test runs both CLI commands on the same short argon input in a
temporary directory, checks the samples against the text files, independently
calculates statistics, distances and shell counts, then exercises exports
and file following. It simulates the browser file picker and growing file
handles. OS permission prompts require a manual check.

The 48 px logo in `src/icon.txt` is the base64 PNG entry from the repository's
[MODENA favicon](../../../assets/brand/modena-favicon.ico).
