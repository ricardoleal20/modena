"use strict";

const $ = (id) => document.getElementById(id);
const form = $("setup");
const fields = form.elements;
const storageKey = "modena.setup." + location.pathname;
const argon = {
    ensemble: "nve", cells: 4, lattice_constant: 1.6796,
    sigma: 1, epsilon: 1, cutoff: 2.5, dt: 0.005,
    initial_temperature: 0.8, target_temperature: 1, gamma: 1,
    steps: 1800, seed: 42, trajectory_every: 4, log_every: 2,
};
const presets = {
    argon,
    thermostat: { ...argon, ensemble: "nvt", initial_temperature: 1, steps: 2000 },
    quick: { ...argon, cells: 3, steps: 200, trajectory_every: 1, log_every: 1 },
};

function fill(settings) {
    for (const key of Object.keys(argon)) fields[key].value = settings[key] ?? argon[key];
    refresh();
}

function display(id, value) {
    $(id).textContent = Number.isFinite(value)
        ? value.toLocaleString("en-US", { maximumSignificantDigits: 6 })
        : "—";
}

function refresh() {
    const nvt = fields.ensemble.value === "nvt";
    $("integrator").textContent = nvt ? "Langevin BAOAB" : "Velocity Verlet";
    $("thermostat").hidden = !nvt;
    fields.target_temperature.disabled = fields.gamma.disabled = !nvt;
    $("issue").hidden = true;
    for (const field of form) field.removeAttribute("aria-invalid");

    const settings = Object.fromEntries(Object.keys(argon).map((k) => [k, fields[k].value]));
    $("preset").value = Object.keys(presets).find((key) =>
        Object.keys(argon).every((k) => settings[k] === String(presets[key][k])),
    ) ?? "custom";
    try {
        sessionStorage.setItem(storageKey, JSON.stringify(settings));
    } catch {
        // Private browsing can disable storage. The form still works in memory.
    }

    const valid = (el) => el.validity.valid ? el.valueAsNumber : NaN;
    const n = valid(fields.cells);
    const a = valid(fields.lattice_constant);
    const steps = valid(fields.steps);
    $("replicas").textContent = n ? n + " × " + n + " × " + n + " FCC" : "";
    $("warning").hidden = !(valid(fields.cutoff) <= a / Math.SQRT2);
    display("atoms", 4 * n ** 3);
    display("side", n * a);
    display("time", steps * valid(fields.dt));
    display("frames", 1 + Math.floor(steps / valid(fields.trajectory_every)));
    display("samples", 1 + Math.floor(steps / valid(fields.log_every)));
    if (!Object.is(n, cells)) {
        cells = n;
        draw();
    }
}

// The server also validates the input and applies the shared Workbench memory budget.
function check(values) {
    const fail = (field, message) => {
        field.setAttribute("aria-invalid", "true");
        field.closest("section").append($("issue"));
        field.focus();
        throw new Error(message);
    };
    for (const el of form) {
        if (el.disabled || el.validity.valid) continue;
        const label = el.labels[0].firstChild.textContent;
        const type = el.step === "1" ? "an integer" : "a number";
        fail(el, label + " must be " + type + " from " + el.min + " to " + el.max + ".");
    }
    const half = values.cells * values.lattice_constant / 2;
    if (values.cutoff > half)
        fail(fields.cutoff, "Cutoff cannot exceed half the box length (" + Number(half.toPrecision(8)) + ").");
    const frames = Math.min(100000, Math.floor(1000000 / (4 * values.cells ** 3)));
    if (Math.floor(values.steps / values.trajectory_every) >= frames)
        fail(fields.trajectory_every, "Set Frame every to at least " + Math.ceil((values.steps + 1) / frames) +
            " steps to fit the trajectory in memory.");
    if (Math.floor(values.steps / values.log_every) >= 150000)
        fail(fields.log_every, "Set Log every to at least " + Math.ceil((values.steps + 1) / 150000) +
            " steps to stay within 150,000 samples.");
}

function current({ url, finished }) {
    $("current").hidden = !url;
    if (!url) return;
    $("return").href = url;
    $("notice").textContent = finished
        ? "A new run replaces the previous results. Download the previous report first to keep it."
        : "One simulation can run at a time. Stop the active run or let it finish before starting another.";
}

function busy(wait) {
    $("run").disabled = $("download").disabled = wait;
    $("run").querySelector("span").textContent = wait ? "Preparing…" : "Run simulation";
}

async function submit(route) {
    if ($("run").disabled) return;
    $("issue").hidden = true;
    document.querySelector(".actions").prepend($("issue"));
    try {
        const values = {};
        for (const [key, value] of new FormData(form))
            values[key] = key === "ensemble" ? value : Number(value);
        check(values);
        busy(true);
        const response = await fetch(route, {
            method: "POST",
            headers: { "Content-Type": "application/json", "X-Modena-Workbench": "1" },
            body: JSON.stringify(values),
        });
        if (!response.ok) {
            const problem = await response.json();
            if (problem.url) current(problem);
            throw new Error(problem.error || "Could not prepare the simulation.");
        }
        if (route === "runs") {
            location.assign((await response.json()).url);
            return;
        }
        const link = document.createElement("a");
        link.href = URL.createObjectURL(await response.blob());
        link.download = "argon.toml";
        link.click();
        setTimeout(() => URL.revokeObjectURL(link.href), 1000);
    } catch (error) {
        $("issue").textContent = error instanceof TypeError || error instanceof SyntaxError
            ? "Cannot reach Workbench. Check that the CLI is still running."
            : error.message;
        $("issue").hidden = false;
        $("issue").scrollIntoView({ block: "nearest" });
    }
    busy(false);
}

// FCC sites occupy every other point of a half-cell grid. Normalizing the
// periodic cube to unit length keeps all system sizes visible at the same zoom.
const canvas = $("lattice");
let cells, yaw = -0.65, tilt = 0.32;
function draw() {
    const width = canvas.clientWidth, height = canvas.clientHeight;
    const ratio = Math.min(2, devicePixelRatio || 1);
    canvas.width = Math.round(width * ratio);
    canvas.height = Math.round(height * ratio);
    if (!cells || width <= 36 || height <= 80) return;
    const ctx = canvas.getContext("2d");
    const scale = Math.min(width - 36, height - 80) / 1.72;
    ctx.setTransform(ratio, 0, 0, ratio, width * ratio / 2, height * ratio / 2);
    function project(x, y, z) {
        const depth = z * Math.cos(yaw) - x * Math.sin(yaw);
        return [
            scale * (x * Math.cos(yaw) + z * Math.sin(yaw)),
            scale * (depth * Math.sin(tilt) - y * Math.cos(tilt)),
            depth * Math.cos(tilt) + y * Math.sin(tilt),
        ];
    }
    const corners = Array.from({ length: 8 }, (_, i) =>
        project((i & 1) - 0.5, ((i >> 1) & 1) - 0.5, ((i >> 2) & 1) - 0.5));
    ctx.strokeStyle = "#a3ccd2aa";
    ctx.beginPath();
    corners.forEach(([x, y], i) => {
        for (const k of [1, 2, 4]) {
            if (i & k) continue;
            ctx.moveTo(x, y);
            ctx.lineTo(corners[i | k][0], corners[i | k][1]);
        }
    });
    ctx.stroke();
    const points = [], edge = 2 * cells;
    for (let x = 0; x < edge; x++)
        for (let y = 0; y < edge; y++)
            for (let z = (x + y) % 2; z < edge; z += 2)
                points.push(project(x / edge - 0.5, y / edge - 0.5, z / edge - 0.5));
    const r = scale * 0.155 / cells;
    points.sort((a, b) => a[2] - b[2]);
    for (const [x, y, depth] of points) {
        const light = ctx.createRadialGradient(x - r * 0.34, y - r * 0.39, 0, x, y, r);
        const t = 0.5 + depth * 0.58;
        light.addColorStop(0, "hsl(" + (202 - 36 * t) + " 70% " + (52 + 35 * t) + "%)");
        light.addColorStop(0.42, "hsl(" + (202 - 36 * t) + " 62% " + (28 + 38 * t) + "%)");
        light.addColorStop(1, "#143745");
        ctx.fillStyle = light;
        ctx.beginPath();
        ctx.arc(x, y, r, 0, Math.PI * 2);
        ctx.fill();
    }
}
new ResizeObserver(draw).observe(canvas);
canvas.onpointerdown = (event) => canvas.setPointerCapture(event.pointerId);
canvas.onpointermove = (event) => {
    if (!canvas.hasPointerCapture(event.pointerId)) return;
    yaw += event.movementX / 125;
    tilt += event.movementY / 125;
    draw();
};
canvas.onkeydown = (event) => {
    if (!event.key.startsWith("Arrow")) return;
    event.preventDefault();
    yaw += (Number(event.key === "ArrowRight") - Number(event.key === "ArrowLeft")) * 0.1;
    tilt += (Number(event.key === "ArrowDown") - Number(event.key === "ArrowUp")) * 0.1;
    draw();
};
$("reset").onclick = () => {
    yaw = -0.65;
    tilt = 0.32;
    draw();
};

$("preset").onchange = () => fill(presets[$("preset").value]);
form.oninput = refresh;
form.onsubmit = (event) => {
    event.preventDefault();
    submit("runs");
};
$("download").onclick = () => submit("config");

let saved;
try {
    saved = JSON.parse(sessionStorage.getItem(storageKey));
} catch {
    // Use the default preset if the saved form is unavailable.
}
fill(saved ?? argon);
window.onpageshow = async () => {
    busy(false);
    refresh();
    try {
        current(await (await fetch("current", { cache: "no-store" })).json());
    } catch {
        $("issue").textContent = "Cannot reach Workbench. Check that the CLI is still running.";
        $("issue").hidden = false;
    }
};
