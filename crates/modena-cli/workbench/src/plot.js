let series = [],
    bins = [],
    stats,
    infoAt,
    tableStart = 0;
const isRDF = () => metric === "rdf";
const stepName = () => (D.indexed ? "Index" : "Step");
function limits() {
    return [
        Math.min(D.frames[0].step, D.rows[0]?.step ?? Infinity),
        Math.max(D.frames.at(-1).step, D.rows.at(-1)?.step ?? -Infinity),
    ];
}
function compute(keepPage = false) {
    if (!keepPage) tableStart = 0;
    const f = D.frames[fi],
        rdf = isRDF(),
        coord = ["x", "y", "z"].indexOf(metric);
    if (rdf) {
        series = radial(f.p, D.L);
        if (mode === "hist") mode = "line";
    } else {
        const xyz = coord >= 0 || metric === "distance";
        series = (xyz ? D.frames : D.rows)
            .filter((r) => (lower == null || r.step >= lower) && (upper == null || r.step <= upper))
            .map((r) => ({
                x: r.step,
                time: r.time,
                v:
                    coord >= 0
                        ? r.p[active * 3 + coord]
                        : metric === "distance"
                          ? separation(r.p, active, other, D.L)
                          : r[metric],
            }));
    }
    stats = describe(series);
    bins = mode === "hist" ? histogram(series, stats) : [];
    document.querySelectorAll("[data-mode]").forEach((el) => {
        el.setAttribute("aria-pressed", el.dataset.mode === mode);
        el.hidden = rdf && el.dataset.mode === "hist";
    });
    $("grid").hidden = mode !== "table";
    $("paper").hidden = mode === "table";
    $("range").hidden = rdf;
    $("tooltip").hidden = true;
    $("sample").textContent = rdf
        ? "Unique pairs · " + stepName() + " " + f.step + " · 60 shells"
        : stats.n +
          (stats.n === 1 ? " sample · " : " samples · ") +
          (D.indexed ? "Indices " : "Steps ") +
          (lower ?? limits()[0]) +
          " – " +
          (upper ?? limits()[1]);
    const max = series.reduce((a, b) => (b.v > a.v ? b : a), { v: -Infinity });
    const numbers = rdf
        ? {
              "Peak radius": max.v > 0 ? format(max.x) + " " + unit("x") : "—",
              "Peak g(r)": format(max.v),
              "Pairs in peak shell": max.count,
              "Limit L/2": format(D.L / 2) + " " + unit("x"),
          }
        : {
              Mean: format(stats.mean, 5),
              "Sample SD": format(stats.sd, 5),
              Minimum: format(stats.lo, 5),
              Maximum: format(stats.hi, 5),
          };
    $("numbers").innerHTML = Object.entries(numbers)
        .map(([k, v]) => "<dt>" + k + "</dt><dd>" + v + "</dd>")
        .join("");
    $("method").innerHTML =
        "<b>" +
        (rdf ? "Reading g(r)" : mode === "hist" ? "Count" : "Reading the series") +
        "</b><p>" +
        (rdf
            ? "Each shell compares the observed pair count with the count expected for an ideal gas at the same density. The calculation includes all particles in the current frame."
            : mode === "hist"
              ? "Each bar counts the samples in one bin. The dark bar contains the current value."
              : "The vertical line marks the current frame. A dot appears only when the measurement matches that step. Click the curve to find the nearest recorded structure.") +
        "</p><p>" +
        (rdf
            ? "Distances use the minimum image in a fixed cubic cell. The last shell ends at L/2."
            : metric === "pressure"
              ? "MODENA scalar pressure excludes constraint impulses."
              : metric === "distance"
                ? "The series shows the distance between the selected particles at each frame."
                : "Each sample contributes equally to the mean. The standard deviation describes the spread. Samples may be correlated.") +
        "</p>";
    if (mode === "table") valueTable();
}
function valueTable() {
    let head = isRDF()
        ? ["Lower r (" + unit("x") + ")", "Upper r", "Pairs", "g(r)"]
        : [stepName(), "Time (" + unit("time") + ")", labels[metric] + " (" + unit(metric) + ")"];
    const len = series.length;
    const rows = series
        .slice(tableStart, tableStart + 200)
        .map(
            (p) =>
                "<tr " +
                (isRDF() ? "" : 'data-j="' + p.x + '"') +
                ">" +
                (isRDF() ? [p.a, p.b, p.count, p.v] : [p.x, p.time, p.v])
                    .map(
                        (v, i) =>
                            "<td>" +
                            (i === 0 && !isRDF() ? "<button>" + v + "</button>" : format(v, 8)) +
                            "</td>",
                    )
                    .join("") +
                "</tr>",
        )
        .join("");
    $("grid").innerHTML =
        "<table><thead><tr>" +
        head.map((h) => "<th>" + h + "</th>").join("") +
        "</tr></thead><tbody>" +
        rows +
        "</tbody></table>" +
        (len > 200
            ? '<div class="pair"><button id="earlier">Previous</button><span>' +
              (tableStart + 1) +
              " – " +
              Math.min(len, tableStart + 200) +
              " / " +
              len +
              '</span><button id="later">Next</button></div>'
            : "");
    if (len > 200) {
        $("earlier").disabled = tableStart === 0;
        $("later").disabled = tableStart + 200 >= len;
        for (const [id, d] of [
            ["earlier", -1],
            ["later", 1],
        ])
            $(id).onclick = () => {
                tableStart += d * 200;
                valueTable();
                $("grid").scrollTop = 0;
                plot();
            };
    }
}
function seekStep(step) {
    const j = nearest(D.frames, step);
    jump(j);
    if (D.frames[j].step !== step)
        notice(
            "Sample at step " +
                step +
                " has no exact frame. Showing the nearest step, " +
                D.frames[j].step +
                ".",
        );
}
$("grid").onclick = (e) => {
    const tr = e.target.closest("tr[data-j]");
    if (tr) seekStep(+tr.dataset.j);
};
function plot() {
    if (!D || !stats || section === "list" || document.body.classList.contains("full")) return;
    const step = D.frames[fi].step,
        rdf = isRDF(),
        hist = mode === "hist";
    const current = series.length ? series[nearest(series, step, "x")] : null;
    const exact = current?.x === step && Number.isFinite(current.v);
    const outside = !rdf && ((lower != null && step < lower) || (upper != null && step > upper));
    $("current").textContent = rdf
        ? "g(r) · r in " + unit("x")
        : outside
          ? "Outside range"
          : !exact
            ? "No sample"
            : metric === "temperature" && D.units === "reduced"
              ? "T* = " + format(current.v, 5)
              : format(current.v, 5) + " " + unit(metric);
    if (mode === "table") {
        $("grid")
            .querySelectorAll("tr[data-j]")
            .forEach((tr) => tr.classList.toggle("chosen", +tr.dataset.j === step));
        return;
    }
    const sc = setupCanvas($("curve"));
    if (!sc) return;
    const { c, w, h } = sc,
        pts = hist ? bins : series;
    c.font = "12px " + mono;
    c.textBaseline = "middle";
    c.fillStyle = "#4d666b";
    c.textAlign = "center";
    infoAt = null;
    if (!stats.n) {
        c.fillText("No samples in this range", w / 2, h / 2);
        return;
    }
    const xl = hist ? stats.lo : rdf ? 0 : series[0].x,
        xh = hist ? stats.hi : rdf ? D.L / 2 : series.at(-1).x;
    let low = hist || rdf ? 0 : stats.lo,
        high = hist ? bins.reduce((a, b) => Math.max(a, b.v), 0) : stats.hi;
    const pad = (high - low) * 0.065 || Math.max(Math.abs(low) * 0.01, 0.1);
    if (!hist && !rdf) low -= pad;
    high += pad;
    const ticks = h > 240 ? 5 : 3,
        nx = w < 470 ? 3 : w > 960 ? 8 : 6;
    const tickVal = (i) => low + ((high - low) * i) / ticks;
    const tickFmt = (z) => format(z, clamp(1 - Math.floor(Math.log10((high - low) / ticks)), 1, 8));
    let l = 0;
    for (let i = 0; i <= ticks; i++) l = Math.max(l, c.measureText(tickFmt(tickVal(i))).width);
    l += w < 550 ? 16 : 30;
    const r = w - Math.max(w < 500 ? 25 : 39, c.measureText(format(xh, 4)).width / 2 + 7),
        t = 15,
        b = h - 42;
    const X = (x) => (xh === xl ? (l + r) / 2 : l + ((x - xl) / (xh - xl)) * (r - l)),
        Y = (y) => b - ((y - low) / (high - low)) * (b - t);
    c.lineWidth = 1;
    c.textAlign = "right";
    for (let i = 0; i <= ticks; i++) {
        const y = Y(tickVal(i));
        c.fillText(tickFmt(tickVal(i)), l - 10, y);
        c.strokeStyle = "#e0eae7";
        c.beginPath();
        c.moveTo(l, y);
        c.lineTo(r, y);
        c.stroke();
    }
    c.textAlign = "center";
    const n = xl === xh ? 0 : !hist && !rdf ? Math.min(nx, xh - xl) : nx;
    for (let i = 0; i <= n; i++) {
        const x = xl + (xh - xl) * (i / (n || 1)),
            v = !hist && !rdf ? Math.round(x) : x;
        c.fillText(format(v, 4), X(v), b + 15);
    }
    c.font = "12px system-ui";
    c.fillText(
        rdf
            ? "Distance r (" + unit("x") + ")"
            : hist
              ? labels[metric] + " (" + unit(metric) + ") · Count"
              : D.indexed
                ? "Frame index"
                : "Simulation step",
        (r + l) / 2,
        h - 9,
    );
    if (hist) {
        const width = (r - l) / pts.length;
        pts.forEach((q, j) => {
            c.fillStyle =
                exact && current.v >= q.a && (current.v < q.b || j === pts.length - 1)
                    ? "#10262b"
                    : "#168e85";
            c.fillRect(l + width * j + 1, Y(q.v), Math.max(1, width - 2), b - Y(q.v));
        });
    } else {
        let stride = Infinity;
        if (!rdf)
            for (let i = 1; i < pts.length; i++) stride = Math.min(stride, pts[i].x - pts[i - 1].x);
        let last = null,
            first = null;
        function finish() {
            if (!last) return;
            c.strokeStyle = "#087f78";
            c.lineWidth = 1.9;
            c.lineJoin = "round";
            c.stroke();
            if (first === last) {
                c.fillStyle = "#087f78";
                c.beginPath();
                c.arc(X(last.x), Y(last.v), 3, 0, 2 * Math.PI);
                c.fill();
            } else {
                c.lineTo(X(last.x), b);
                c.lineTo(X(first.x), b);
                c.closePath();
                c.fillStyle = "#0c938911";
                c.fill();
            }
            last = null;
        }
        for (const q of pts) {
            if (!Number.isFinite(q.v)) {
                finish();
                continue;
            }
            if (last && q.x - last.x > stride * 1.5) finish();
            if (!last) {
                c.beginPath();
                first = q;
                c.moveTo(X(q.x), Y(q.v));
            } else c.lineTo(X(q.x), Y(q.v));
            last = q;
        }
        finish();
        if (!rdf && step >= xl && step <= xh) {
            const x = X(step);
            c.strokeStyle = "#315f9b";
            c.lineWidth = 1.4;
            c.setLineDash([4, 3]);
            c.beginPath();
            c.moveTo(x, t - 5);
            c.lineTo(x, b);
            c.stroke();
            c.setLineDash([]);
            if (exact) {
                c.beginPath();
                c.arc(x, Y(current.v), 4.9, 0, Math.PI * 2);
                c.fillStyle = "#315f9b";
                c.fill();
                c.strokeStyle = "white";
                c.lineWidth = 1.7;
                c.stroke();
            }
        }
    }
    infoAt = (px) => {
        if (px < l - 6 || px > r + 6) return null;
        const f = clamp((px - l) / (r - l), 0, 1);
        return hist
            ? pts[Math.min(pts.length - 1, Math.floor(f * pts.length))]
            : pts[nearest(pts, xl + f * (xh - xl), "x")];
    };
}
const curve = $("curve"),
    tip = $("tooltip");
curve.onpointermove = (e) => {
    const q = infoAt?.(e.offsetX);
    if (!q) {
        tip.hidden = true;
        return;
    }
    tip.hidden = false;
    tip.textContent =
        mode === "hist"
            ? format(q.a) + " – " + format(q.b) + " · n = " + q.v
            : isRDF()
              ? "r = " + format(q.x) + " · g = " + format(q.v)
              : stepName() + " " + q.x + " · " + format(q.v, 6) + " " + unit(metric);
    tip.style.left = clamp(e.offsetX - 15, 4, curve.clientWidth - tip.offsetWidth - 6) + "px";
    tip.style.top = Math.max(0, e.offsetY - 40) + "px";
};
curve.onpointerleave = () => (tip.hidden = true);
curve.onclick = (e) => {
    const q = infoAt?.(e.offsetX);
    if (q && !isRDF() && mode === "line") seekStep(q.x);
};
