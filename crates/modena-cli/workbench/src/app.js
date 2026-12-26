const $ = (id) => document.getElementById(id);
const mono = 'ui-monospace, Consolas, "Liberation Mono", monospace';
const clamp = (v, a, b) => Math.min(b, Math.max(a, v));
const escapeHTML = (s) =>
    String(s)
        .replaceAll("&", "&amp;")
        .replaceAll("<", "&lt;")
        .replaceAll(">", "&gt;")
        .replaceAll('"', "&quot;");
const labels = {
    temperature: "Temperature",
    total: "Total energy",
    kinetic: "Kinetic energy",
    potential: "Potential energy",
    pressure: "Pressure",
    virial: "Virial",
    x: "X position",
    y: "Y position",
    z: "Z position",
    distance: "Distance",
    rdf: "Radial distribution",
};
let D,
    center,
    side,
    species,
    fi = 0,
    active = 0,
    other = -1,
    measuring = false,
    isolated = false,
    watch = null,
    runSession = null;
let metric = "temperature",
    mode = "line",
    lower = null,
    upper = null,
    playing = false,
    tick,
    section = "scene",
    noticeId;
const modal = $("modal");
function format(n, d = 4) {
    if (!Number.isFinite(n)) return "—";
    if (Math.abs(n) >= 1e5 || (Math.abs(n) > 0 && Math.abs(n) < 10 ** -d))
        return n.toExponential(2);
    return String(+n.toFixed(d));
}
function unit(k) {
    if (k === "rdf") return "g(r)";
    if (D.units === "unknown") return "units unknown";
    const j = ["x", "y", "z", "distance"].includes(k)
        ? 0
        : k === "time"
          ? 1
          : k === "temperature"
            ? 2
            : k === "pressure"
              ? 3
              : 4;
    return (
        D.units === "real" ? ["Å", "ps", "K", "atm", "kcal/mol"] : ["σ", "τ", "kBT/ε", "ε/σ³", "ε"]
    )[j];
}
function notice(s, d = 3700) {
    $("toast").textContent = s;
    $("toast").hidden = false;
    clearTimeout(noticeId);
    noticeId = setTimeout(() => ($("toast").hidden = true), d);
}
function fillTrack(el) {
    el.style.setProperty(
        "--fill",
        ((el.value - el.min) / Math.max(1, el.max - el.min)) * 100 + "%",
    );
}
function has(k) {
    // The CSV writer can still be buffering its header when the first XYZ
    // frame arrives. Keep the temperature chart selected until samples arrive.
    if (D.csv && k === "temperature") return true;
    return D.rows.some((r) => Number.isFinite(r[k]));
}
function populate() {
    const keys = Object.keys(labels).filter(
        (k) =>
            ["x", "y", "z"].includes(k) ||
            (k === "distance" && other >= 0) ||
            (k === "rdf" && D.L && D.symbols.length > 1 && D.symbols.length <= 800) ||
            has(k),
    );
    if (!keys.includes(metric)) metric = keys[0];
    $("metric").innerHTML = keys
        .map(
            (k) =>
                '<option value="' +
                k +
                '">' +
                labels[k] +
                (["x", "y", "z"].includes(k) ? " · #" + (active + 1) : "") +
                "</option>",
        )
        .join("");
    $("metric").value = metric;
}
function setData(data) {
    halt();
    watch = null;
    D = data;
    fi = active = 0;
    other = -1;
    measuring = isolated = false;
    species = Array.from(new Set(D.symbols));
    lower = null;
    upper = null;
    metric = "temperature";
    mode = "line";
    $("name").textContent = D.name;
    $("source").textContent = D.native ? "Engine" : "File";
    $("subtitle").textContent =
        D.symbols.length +
        " particle" +
        (D.symbols.length === 1 ? "" : "s") +
        (D.native
            ? "   ·   " + D.native.ensemble.replaceAll("_", " ").toUpperCase()
            : "   ·   XYZ" + (D.csv ? " + CSV" : ""));
    $("pid").max = D.symbols.length;
    $("pid").value = active + 1;
    $("cell").disabled = !D.L;
    $("cell").checked = !!D.L;
    $("paint").value = species.length > 1 ? "element" : "z";
    $("measure").disabled = D.symbols.length === 1;
    $("unit").textContent = "Length · " + unit("x");
    $("filter").value = "";
    $("length").textContent = D.L ? "L = " + format(D.L, 6) + " " + unit("x") : "No cell";
    $("units").textContent = {
        reduced: "Reduced units",
        real: "Real units",
        unknown: "Units unknown",
    }[D.units];
    $("watchbar").hidden = true;
    extent();
    resetCamera();
    populate();
    colorLegend();
    switchTab("scene");
    sync(true);
}
function selectAtom(i) {
    if (i < 0 || i >= D.symbols.length || !Number.isInteger(i)) return;
    if (measuring) {
        if (i === active) {
            notice("Choose a different particle to measure the distance.");
            $("pid").value = active + 1;
            return;
        }
        other = i;
        measuring = false;
        metric = "distance";
        mode = "line";
        lower = upper = null;
        if (section === "list") switchTab("scene");
    } else {
        active = i;
        other = -1;
    }
    populate();
    sync(true);
}
function switchTab(key) {
    section = key;
    document.body.dataset.section = key;
    for (const el of document.querySelectorAll("[data-tab]"))
        el.setAttribute("aria-pressed", el.dataset.tab === key);
    $("particles").hidden = key !== "list";
    $("plot").hidden = $("stats").hidden = key === "list";
    if (key === "list") atomTable();
    else plot();
    render();
}
function focusView() {
    if (measuring) {
        measuring = false;
        sync();
    }
    const full = document.body.classList.toggle("full");
    $("expand").innerHTML = icon(full ? "shrink" : "expand");
    $("expand").title = full ? "Back to workspace (Esc)" : "Particles only (F)";
    $("expand").ariaLabel = $("expand").title;
    render();
    if (!full && section === "list") atomTable();
    else plot();
}
// A step between output frames can be inspected without turning it into a
// recorded sample. The plot, export and timeline always use D.frames[fi].
function displayedFrame() {
    return runSession?.following && runSession.preview ? runSession.preview : D.frames[fi];
}
function sync(rebuild = false, keepPage = false) {
    const f = D.frames[fi],
        n = D.frames.length,
        p = displayedFrame().p;
    $("scrub").max = n - 1;
    $("scrub").value = fi;
    fillTrack($("scrub"));
    $("counter").innerHTML = "<b>" + (fi + 1) + "</b> / " + n;
    $("step").textContent = D.indexed ? "Index " + f.step : "Step " + f.step;
    $("time").textContent =
        f.time == null ? "Time unavailable" : "t = " + format(f.time, 6) + " " + unit("time");
    $("play").disabled = $("scrub").disabled = n < 2 && !watch?.following;
    $("prev").disabled = fi === 0;
    $("next").disabled = fi === n - 1;
    $("symbol").textContent = D.symbols[active];
    if (document.activeElement !== $("pid")) $("pid").value = active + 1;
    $("before").disabled = active === 0;
    $("after").disabled = active === D.symbols.length - 1;
    $("coords").innerHTML = ["X", "Y", "Z"]
        .map((s, k) => "<span><b>" + s + "</b>" + format(p[active * 3 + k]) + "</span>")
        .join("");
    $("distance").hidden = other < 0;
    if (other >= 0)
        $("distance").textContent =
            "#" +
            (active + 1) +
            " ↔ #" +
            (other + 1) +
            "   " +
            format(separation(p, active, other, D.L)) +
            " " +
            unit("x") +
            (D.L ? " · Minimum image" : " · Direct");
    $("call").hidden = !measuring;
    $("call").textContent = "Choose a second particle";
    $("measure").setAttribute("aria-pressed", measuring || other >= 0);
    $("isolate").setAttribute("aria-pressed", isolated);
    $("isolate").innerHTML = icon("eye") + (isolated ? "Show all" : "Isolate");
    $("measure").innerHTML =
        icon("ruler") + (measuring ? "Cancel" : other >= 0 ? "Clear" : "Measure");
    if (watch) {
        $("source").textContent = watch.following ? "Following" : "Reviewing";
        $("follow").textContent = watch.following ? "Pause view" : "Jump to latest";
    }
    if (runSession) runSession.updateView();
    if (rebuild || metric === "rdf") compute(keepPage);
    if (section === "list" && !document.body.classList.contains("full")) atomTable();
    else plot();
    render();
}
function jump(i, manual = true) {
    if (manual) {
        halt();
        if (runSession) runSession.following = false;
    }
    fi = clamp(i, 0, D.frames.length - 1);
    sync();
}
function playState() {
    const run = playing || watch?.following;
    const action = run ? "Pause" : "Play";
    const label = runSession ? action + " recorded frames" : run ? "Pause view" : "Play";
    $("play").innerHTML = icon(run ? "pause" : "play");
    $("play").title = label + " (Space)";
    $("play").ariaLabel = label;
}
function halt() {
    playing = false;
    clearInterval(tick);
    if (watch) watch.following = false;
    playState();
}
function toggle() {
    if (playing || watch?.following) {
        halt();
        sync();
        return;
    }
    if (D.frames.length === 1) return;
    if (runSession) runSession.following = false;
    if (fi === D.frames.length - 1) jump(0);
    playing = true;
    playState();
    tick = setInterval(
        () => {
            if (fi + 1 >= D.frames.length && $("loop").getAttribute("aria-pressed") !== "true") {
                halt();
                return;
            }
            jump((fi + 1) % D.frames.length, false);
        },
        1000 / (12 * Number($("speed").value)),
    );
}
function atomTable() {
    const kw = $("filter").value.trim().toLowerCase().replace("#", ""),
        p = displayedFrame().p;
    let html =
        "<table><thead><tr><th>Particle</th><th>Element</th>" +
        ["X", "Y", "Z"].map((k) => "<th>" + k + " (" + unit("x") + ")</th>").join("") +
        "</tr></thead><tbody>";
    D.symbols.forEach((s, i) => {
        if (kw && !s.toLowerCase().includes(kw) && String(i + 1) !== kw) return;
        html +=
            '<tr data-j="' +
            i +
            '" class="' +
            (i === active || i === other ? "chosen" : "") +
            '"><td><button>#' +
            (i + 1) +
            "</button></td><td>" +
            escapeHTML(s) +
            "</td>" +
            [0, 1, 2].map((k) => "<td>" + format(p[i * 3 + k], 6) + "</td>").join("") +
            "</tr>";
    });
    $("atomRows").innerHTML = html + "</tbody></table>";
}
function start() {
    $("play").onclick = toggle;
    $("prev").onclick = () => jump(fi - 1);
    $("next").onclick = () => jump(fi + 1);
    $("loop").onclick = (e) =>
        e.currentTarget.setAttribute(
            "aria-pressed",
            e.currentTarget.getAttribute("aria-pressed") !== "true",
        );
    $("speed").onchange = () => {
        if (playing) {
            halt();
            toggle();
        }
    };
    $("scrub").oninput = () => jump(+$("scrub").value);
    $("before").onclick = () => selectAtom(active - 1);
    $("after").onclick = () => selectAtom(active + 1);
    $("pid").onchange = () => {
        selectAtom(Number($("pid").value) - 1);
        $("pid").value = active + 1;
    };
    $("isolate").onclick = () => {
        if (measuring) measuring = false;
        isolated = !isolated;
        sync();
    };
    $("measure").onclick = () => {
        if (other !== -1) {
            other = -1;
            measuring = false;
            populate();
        } else measuring = !measuring;
        if (measuring) isolated = false;
        sync(true);
    };
    $("atomRows").onclick = (e) => {
        const tr = e.target.closest("[data-j]");
        if (tr) selectAtom(+tr.dataset.j);
    };
    $("filter").oninput = atomTable;
    $("expand").onclick = focusView;
    document
        .querySelectorAll("[data-tab]")
        .forEach((el) => (el.onclick = () => switchTab(el.dataset.tab)));
    document.querySelectorAll("[data-mode]").forEach(
        (el) =>
            (el.onclick = () => {
                mode = el.dataset.mode;
                sync(true);
            }),
    );
    $("metric").onchange = () => {
        metric = $("metric").value;
        mode = "line";
        sync(true);
    };
    document.onkeydown = (e) => {
        if (modal.open || e.altKey || e.ctrlKey || e.metaKey || e.target.matches("input,select"))
            return;
        if (e.key === "Escape") {
            if (document.body.classList.contains("full")) focusView();
            else if (measuring) {
                measuring = false;
                sync();
            }
        } else if (e.key === "ArrowRight") jump(fi + 1);
        else if (e.key === "ArrowLeft") jump(fi - 1);
        else if (e.key.toLowerCase() === "f") focusView();
        else if (e.key.toLowerCase() === "r") resetCamera();
        else if (e.key === " " && !e.target.matches("button")) toggle();
        else return;
        e.preventDefault();
    };
    fillTrack($("radius"));
    setData(embedded);
    new ResizeObserver(() => {
        render();
        plot();
    }).observe($("view"));
    new ResizeObserver(plot).observe($("paper"));
}
