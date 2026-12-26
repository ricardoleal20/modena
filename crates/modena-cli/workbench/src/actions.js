function dialog(title, html) {
    $("dtitle").textContent = title;
    $("content").innerHTML = html;
    $("error").hidden = true;
    if (!modal.open) modal.showModal();
}
function problem(message) {
    $("error").textContent = message;
    $("error").hidden = false;
}
$("close").onclick = () => modal.close();
$("range").onclick = () => {
    const [first, last] = limits();
    dialog(
        "Analysis range",
        "<p>Choose " +
            (D.indexed ? "frame indices" : "steps") +
            " from " +
            first +
            " to " +
            last +
            ". The chart, statistics, and export include both endpoints. Playback covers the full trajectory.</p>" +
            '<label class="row">From<input type="number" id="from" value="' +
            (lower ?? first) +
            '"></label><label class="row">To<input type="number" id="until" value="' +
            (upper ?? last) +
            '"></label>' +
            '<small>The sample standard deviation uses n − 1. Consecutive samples may be correlated.</small><div class="pair"><button id="all" class="outline">All</button><button id="apply" class="solid">Apply</button></div>',
    );
    $("all").onclick = () => {
        lower = upper = null;
        modal.close();
        sync(true);
    };
    $("apply").onclick = () => {
        const a = $("from").valueAsNumber,
            b = $("until").valueAsNumber;
        if (!Number.isSafeInteger(a) || !Number.isSafeInteger(b) || a < first || b > last || b < a)
            return problem(
                "Enter two integers in the available range. The end must be at least as large as the start.",
            );
        lower = a;
        upper = b;
        modal.close();
        sync(true);
    };
};
function help() {
    dialog(
        "Controls and analysis",
        (runSession
            ? "<p><b>Simulation</b> controls the Rust engine. <b>Step</b> advances one integration step. The rate caps steps per second without changing Δt. <b>Stop</b> ends the run and keeps the recorded samples.</p>" +
              "<p>The timeline plays recorded frames independently. Scrub to review earlier data and use <b>Follow latest</b> to catch up. A preview shows positions between recorded frames. Charts and exports use only recorded samples.</p>"
            : "") +
            "<p>Drag to rotate the cell. Use the scroll wheel or the + and − buttons to zoom. Select a particle by tapping it or entering its number under Selection.</p>" +
            "<p>Choose <b>Measure</b> and select a second particle. A periodic cube uses the minimum image across boundaries. A dashed line marks a direct distance measurement. It has no chemical meaning.</p>" +
            "<p>Pick a variable above the chart. Click the series to find the nearest frame. Use <b>Range</b> to exclude early steps or restore the full series.</p>" +
            "<p><b>Space</b> plays or pauses. <b>← →</b> step through frames. <b>R</b> resets the camera. <b>F</b> shows particles only. <b>Esc</b> returns to the workspace. Playback at 1× runs at 12 frames per second.</p>" +
            '<button class="solid" id="learn">View data source</button>',
    );
    $("learn").onclick = provenance;
}
function runDetails(run) {
    const energy = run.conservation;
    const info = energy?.diagnostics;
    const verdict = info ? escapeHTML(energy.verdict.replaceAll("_", " ")) : "";
    const diagnostic = info
        ? "<p><b>Full-rate energy diagnostics</b> · " +
          info.samples +
          (info.samples === 1 ? " state" : " states") +
          " including the initial state, in reduced units. Maximum |ΔE| = " +
          format(info.max_abs_deviation, 6) +
          " ε. NVE advisory · " +
          verdict +
          ". " +
          (runSession
              ? "During a live run, the summary covers every step through the latest thermodynamic sample. It updates through the final step when the run completes or stops. "
              : "") +
          "See the JSON export for the full diagnostics.</p>"
        : "";
    return (
        "<p>" +
        escapeHTML(run.ensemble.replaceAll("_", " ").toUpperCase()) +
        " · steps " +
        run.start_step +
        "–" +
        run.end_step +
        " · Δt = " +
        format(run.dt, 8) +
        " " +
        unit("time") +
        " · run seed " +
        escapeHTML(run.seed) +
        ". Frame stride " +
        run.trajectory_every +
        ", thermodynamic stride " +
        run.log_every +
        ". Charts use the recorded samples. " +
        "Positions use single precision. Particle numbers start at 1.</p>" +
        "<p>Kinetic degrees of freedom · " +
        run.kinetic_dof +
        ". Constraints · " +
        run.constraint_count +
        ". Pressure · " +
        escapeHTML(run.pressure_status.replaceAll("_", " ")) +
        ".</p>" +
        diagnostic
    );
}
function provenance() {
    const names = escapeHTML(D.files);
    dialog(
        "Data source",
        "<p><b>" +
            names +
            "</b></p>" +
            (D.native
                ? runDetails(D.native)
                : "<p>Particle numbers follow row order, starting at 1. XYZ files lack persistent IDs. " +
                  (D.indexed
                      ? "The zero-based frame index records frame order only."
                      : "The viewer pairs a sample with a frame only when their step numbers match.") +
                  " " +
                  (D.csv
                      ? "The CSV provides thermodynamic measurements."
                      : "The viewer reads E and T from the XYZ comment when available.") +
                  "</p>") +
            "<p>" +
            D.frames.length +
            (D.frames.length === 1 ? " frame · " : " frames · ") +
            D.rows.length +
            (D.rows.length === 1 ? " thermodynamic sample · " : " thermodynamic samples · ") +
            $("units").textContent.toLowerCase() +
            ". " +
            (D.L
                ? "Fixed periodic cube, L = " +
                  D.L +
                  " " +
                  unit("x") +
                  ". The trail skips jumps of half a cell or more along any axis."
                : "No fixed cubic cell available. Distances and trails use recorded coordinates directly.") +
            "</p>" +
            "<p>The trail spans up to 40 previous intervals. Selected particles appear in front of the others. Energies are system totals. In reduced units, T* = k<sub>B</sub>T/ε. Scalar pressure excludes constraint impulses.</p>" +
            (D.L && D.symbols.length > 1 && D.symbols.length <= 800
                ? "<p><b>g(r)</b> counts unique pairs in the current frame over 60 shells up to L/2. Each count is divided by the expected number of pairs in a finite ideal gas. Isolating particles changes the view only.</p>"
                : "") +
            '<button class="outline" id="hotkeys">User guide</button>',
    );
    $("hotkeys").onclick = help;
}
$("help").onclick = help;
$("provenance").onclick = provenance;
$("choose").onclick = () => {
    dialog(
        "Switch systems",
        "<p>The original run is stored inside this report. Switch back at any time.</p>" +
            '<button id="restore" class="outline">Restore · ' +
            escapeHTML(embedded.name) +
            "</button>" +
            '<button id="files" class="solid">Open a local run</button>',
    );
    $("restore").onclick = () => {
        setData(embedded);
        modal.close();
    };
    $("files").onclick = () => $("open").click();
};
$("now").onclick = () => {
    $("open").click();
    $("dtitle").textContent = "Follow a live run";
    if ($("live")) $("live").className = "solid";
    $("content")
        .querySelectorAll("label:has(input[type=file]),#readFile,#runBack")
        .forEach((n) => (n.hidden = true));
    $("content").querySelector("p").textContent =
        "Choose the units and enter the fixed cell length if known. Then select the local files MODENA is writing. Pausing the view lets the engine and file reader keep running.";
};
$("open").onclick = () => {
    const supported = typeof window.showOpenFilePicker === "function";
    dialog(
        "Open trajectory",
        "<p>Choose an XYZ structure or trajectory and, optionally, the thermodynamic CSV from the same run. All processing stays on this device.</p>" +
            '<label>XYZ coordinates<input id="xyz" type="file" accept=".xyz"></label><label>CSV log (optional)<input id="csv" type="file" accept=".csv"></label>' +
            '<label class="row">Units<select id="ioUnits"><option value="unknown">Unknown</option><option value="reduced">Reduced</option><option value="real">Real</option></select></label>' +
            '<label class="row">Cell length L<input type="number" step="any" min="0" id="ioBox" placeholder="Optional"></label>' +
            "<small>Enter L in XYZ length units only for a fixed periodic cube. Leave it blank for NPT or unknown geometry.</small>" +
            '<button class="solid" id="readFile">Open files</button>' +
            (supported
                ? '<button class="outline" id="live">Choose live files…</button><small>Choose the XYZ and optional CSV together in the live file picker. The viewer checks for updates every second. Wait for the first complete frame before opening.</small>'
                : "<small>To follow live files, open this page in desktop Chrome or Edge with local file access.</small>") +
            '<button id="runBack" class="muted">Return to the embedded run</button>',
    );
    $("runBack").onclick = () => {
        setData(embedded);
        modal.close();
    };
    $("readFile").onclick = () => openFiles(false);
    if (supported) $("live").onclick = () => openFiles(true);
};
async function snapshot(files, partial) {
    const [xyz, csv] = files;
    if (!xyz) throw Error("Choose an XYZ file.");
    if (xyz.size + (csv?.size || 0) > 40 * 1024 * 1024)
        throw Error("Choose a shorter segment. The combined file size limit is 40 MiB.");
    if (csv && !partial && !csv.size) throw Error("The selected CSV file is empty.");
    const [x, t] = await Promise.all([xyz.text(), csv ? csv.text() : ""]);
    if ((x.match(/\n/g)?.length || 0) > 1300000)
        throw Error("Choose a smaller XYZ file with at most 1.3 million lines.");
    return IO.parse(x, csv ? t || "\n" : "", partial);
}
async function openFiles(live) {
    const owner = $("readFile");
    try {
        const L = $("ioBox").value === "" ? null : $("ioBox").valueAsNumber,
            units = $("ioUnits").value;
        if ($("ioBox").validity.badInput || (L !== null && (!Number.isFinite(L) || L <= 0)))
            throw Error("Enter a positive cell length L or leave it blank.");
        let handles, files;
        if (live) {
            const chosen = await window.showOpenFilePicker({
                multiple: true,
                types: [
                    { description: "MODENA output", accept: { "text/plain": [".xyz", ".csv"] } },
                ],
            });
            handles = [
                chosen.find((h) => /\.xyz$/i.test(h.name)),
                chosen.find((h) => /\.csv$/i.test(h.name)),
            ].filter(Boolean);
            if (handles.length !== chosen.length || !handles[0]?.name.match(/\.xyz$/i))
                throw Error("Choose one XYZ and, optionally, its CSV log.");
            files = await Promise.all(handles.map((h) => h.getFile()));
        } else files = [$("xyz").files[0], $("csv").files[0]].filter((v, i) => i === 0 || !!v);
        const data = await snapshot(files, live);
        if (!modal.open || owner !== $("readFile")) return;
        if (!data.frames.length)
            throw Error("Wait until the first frame is complete, then reopen the file.");
        const name = files[0].name;
        setData({
            ...data,
            units,
            L,
            name,
            files: files.map((f) => f.name).join(" · "),
            csv: !!files[1],
        });
        modal.close();
        if (live) {
            watch = { handles, sizes: files.map((f) => f.size), following: true, failures: 0 };
            $("watchbar").hidden = false;
            fi = D.frames.length - 1;
            playState();
            sync(true);
            scheduler(watch);
        }
    } catch (e) {
        if (e.name !== "AbortError") problem(e.message);
    }
}
function scheduler(w) {
    setTimeout(async () => {
        if (w !== watch) return;
        try {
            const files = await Promise.all(w.handles.map((h) => h.getFile()));
            if (w !== watch) return;
            if (files.some((f, i) => f.size < w.sizes[i]))
                throw Error("The file was truncated. Open it as a new run.");
            if (files.some((f, i) => f.size > w.sizes[i])) {
                const d = await snapshot(files, true);
                if (w !== watch) return;
                if (!IO.isAppend(D, d))
                    throw Error("Earlier data changed. Open this segment separately.");
                w.sizes = files.map((f) => f.size);
                if (d.frames.length !== D.frames.length || d.rows.length !== D.rows.length) {
                    Object.assign(D, d);
                    if (w.following) fi = D.frames.length - 1;
                    extent();
                    populate();
                    sync(true);
                }
            }
            w.failures = 0;
        } catch (e) {
            if (w !== watch) return;
            if (e.name !== "NotReadableError" || ++w.failures > 4) {
                disconnect();
                notice("Live updates stopped. " + e.message, 8000);
                return;
            }
        }
        if (w === watch) scheduler(w);
    }, 1000);
}
function disconnect() {
    halt();
    watch = null;
    $("source").textContent = "File";
    $("watchbar").hidden = true;
    sync();
}
$("disconnect").onclick = disconnect;
$("follow").onclick = () => {
    const resume = !watch.following;
    halt();
    watch.following = resume;
    if (resume) fi = D.frames.length - 1;
    playState();
    sync();
};
function download(name, text, type) {
    const url = URL.createObjectURL(new Blob([text], { type }));
    const a = document.createElement("a");
    a.href = url;
    a.download = name;
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 30000);
}
$("export").onclick = () => {
    if (playing || watch?.following) {
        halt();
        sync();
    }
    const f = D.frames[fi],
        title = D.native ? "engine" : "file";
    dialog(
        "Export results",
        "<p>" +
            escapeHTML(D.name) +
            " · " +
            stepName() +
            " " +
            f.step +
            " · " +
            labels[metric] +
            "</p>" +
            (displayedFrame() !== f
                ? "<p>Exports use the last recorded frame. The preview is temporary.</p>"
                : "") +
            '<button id="seriesFile" class="solid">Chart data · CSV</button>' +
            '<button id="metaFile" class="outline">Summary and method · JSON</button>' +
            '<button id="xyzFile" class="outline">Full frame · XYZ</button>' +
            "<small>The export uses the current variable and range. The XYZ contains every particle at its original coordinates.</small>",
    );
    $("seriesFile").disabled = !stats.n;
    const pair = other >= 0 ? [active + 1, other + 1] : [active + 1];
    const tag = metric + (["x", "y", "z", "distance"].includes(metric) ? "_" + pair.join("_") : "");
    const prefix = "MODENA_" + title + "_";
    const summary = {
        source: D.files,
        kind: title,
        units: D.units,
        periodic_cube_L: D.L,
        frame_index: fi,
        step: D.indexed ? null : f.step,
        time: f.time,
        selected: pair,
        metric,
        unit: unit(metric),
        mode,
        position_index_base: 1,
        symbols: pair.map((id) => D.symbols[id - 1]),
        interval: isRDF() ? null : [lower ?? limits()[0], upper ?? limits()[1]],
        statistics: isRDF() ? null : stats,
        normalization: isRDF()
            ? "all unique pairs, 60 spherical shells up to L/2, instantaneous, ideal finite gas"
            : metric === "distance"
              ? D.L
                  ? "minimum image"
                  : "direct"
              : "unweighted, sample sd with n-1",
        engine: D.native,
    };
    const csv = isRDF()
        ? [
              ["step_or_index", "r_min", "r_max", "length_unit", "pair_count", "g_r"],
              ...series.map((q) => [f.step, q.a, q.b, unit("x"), q.count, q.v]),
          ]
        : mode === "hist"
          ? [
                ["min", "max", tag + "_unit", "count"],
                ...bins.map((q) => [q.a, q.b, unit(metric), q.v]),
            ]
          : [
                [D.indexed ? "frame_index" : "step", "time", "time_unit", tag, "unit"],
                ...series.map((q) => [q.x, q.time, unit("time"), q.v, unit(metric)]),
            ];
    $("seriesFile").onclick = () =>
        download(
            prefix + tag + "_" + mode + ".csv",
            csv.map((row) => row.join(",")).join("\n") + "\n",
            "text/csv;charset=utf-8",
        );
    $("metaFile").onclick = () =>
        download(prefix + tag + ".json", JSON.stringify(summary, null, 2), "application/json");
    $("xyzFile").onclick = () =>
        download(
            prefix + "frame_" + f.step + ".xyz",
            [
                D.symbols.length,
                (D.indexed ? "index=" : "step=") +
                    f.step +
                    (f.time == null ? "" : " time=" + f.time) +
                    " units=" +
                    D.units +
                    " source=" +
                    title +
                    (D.L ? " L=" + D.L : ""),
                ...D.symbols.map((s, i) => s + " " + f.p.slice(3 * i, 3 * i + 3).join(" ")),
            ].join("\n") + "\n",
            "text/plain",
        );
};
