let yaw = -0.68,
    tilt = 0.32,
    zoom = 1,
    spots = [],
    drag = null,
    hover = -1;
const world = $("world");
const palette = [
    "#56d6c1",
    "#92afff",
    "#ff9692",
    "#c6aafa",
    "#e6e9e8",
    "#e5c475",
    "#7bccf4",
    "#d97fae",
];
function setupCanvas(canvas) {
    const w = canvas.clientWidth,
        h = canvas.clientHeight,
        dpr = Math.min(2, window.devicePixelRatio || 1);
    if (!w || !h) return;
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
        canvas.width = Math.round(w * dpr);
        canvas.height = Math.round(h * dpr);
    }
    const c = canvas.getContext("2d");
    c.setTransform(dpr, 0, 0, dpr, 0, 0);
    c.clearRect(0, 0, w, h);
    return { w, h, c };
}
function extent() {
    if (D.L) {
        center = [D.L / 2, D.L / 2, D.L / 2];
        side = D.L;
        return;
    }
    let a = [Infinity, Infinity, Infinity],
        b = a.map((v) => -v);
    for (const f of D.frames)
        for (let j = 0; j < f.p.length; j++) {
            let i = j % 3;
            a[i] = Math.min(a[i], f.p[j]);
            b[i] = Math.max(b[i], f.p[j]);
        }
    center = a.map((v, i) => (v + b[i]) / 2);
    side = Math.max(...b.map((v, i) => v - a[i])) * 1.08 || 1;
}
function colorLegend() {
    const key = $("paint").value;
    const dots = (col, label) => '<b style="background:' + col + '"></b>' + label;
    $("legend").innerHTML =
        key === "element"
            ? species
                  .slice(0, 6)
                  .map((el, j) => dots(palette[j], escapeHTML(el)))
                  .join(" ") + (species.length > 6 ? " +" + (species.length - 6) : "")
            : dots("#397a94", key === "z" ? "Far" : "#1") +
              " · " +
              dots("#66e4c3", key === "z" ? "Near" : "#" + D.symbols.length);
    if (active >= 0) $("legend").innerHTML += " &nbsp; " + dots("#ffbd67", "Selection");
}
function render() {
    const screen = setupCanvas(world);
    if (!screen || !D) return;
    const { c, w, h } = screen,
        frame = displayedFrame(),
        p = frame.p,
        L = D.L,
        N = p.length / 3;
    const sy = Math.sin(yaw),
        cy = Math.cos(yaw),
        st = Math.sin(tilt),
        ct = Math.cos(tilt);
    const thin = w < 600,
        short = h < 290,
        clean = document.body.classList.contains("full");
    const cx = w / 2 - (thin ? 6 : 0),
        cy0 = h / 2 + (thin ? 12 : 0);
    const size =
        zoom * Math.min((w - (thin ? 54 : 66)) / 1.48, (h - (thin ? 83 : short ? 26 : 32)) / 1.41);
    const scale = Math.max(1, size) / side;
    function rotate(x, y, z) {
        const d = z * cy - x * sy;
        return [x * cy + z * sy, d * st - y * ct, d * ct + y * st];
    }
    function project(x, y, z) {
        let [a, b, d] = rotate(x - center[0], y - center[1], z - center[2]);
        return { x: cx + scale * a, y: cy0 + scale * b, d: d / side };
    }
    function point(arr, i) {
        return project(arr[3 * i], arr[3 * i + 1], arr[3 * i + 2]);
    }
    function path(a, b, color, width = 1, dash = []) {
        c.beginPath();
        c.moveTo(a.x, a.y);
        c.lineTo(b.x, b.y);
        c.strokeStyle = color;
        c.lineWidth = width;
        c.setLineDash(dash);
        c.stroke();
        c.setLineDash([]);
    }
    function circle(x, y, r, fill, stroke, lw = 1) {
        c.beginPath();
        c.arc(x, y, r, 0, 2 * Math.PI);
        if (fill) {
            c.fillStyle = fill;
            c.fill();
        }
        if (stroke) {
            c.lineWidth = lw;
            c.strokeStyle = stroke;
            c.stroke();
        }
    }
    c.fillStyle = "#0e242d";
    c.fillRect(0, 0, w, h);
    c.fillStyle = "#719aa724";
    for (let x = (w % 24) / 2; x < w; x += 24)
        for (let y = (h % 24) / 2; y < h; y += 24) c.fillRect(x, y, 1.2, 1.2);
    const verts = Array.from({ length: 8 }, (_, i) =>
        project((i & 1) * L, ((i >> 1) & 1) * L, ((i >> 2) & 1) * L),
    );
    const furthest = verts.reduce((a, b) => (a.d < b.d ? a : b));
    function box(back) {
        if (clean || !L || !$("cell").checked) return;
        for (let i = 0; i < 8; i++)
            for (const k of [1, 2, 4])
                if (!(i & k)) {
                    const a = verts[i],
                        b = verts[i | k];
                    if ((a === furthest || b === furthest) !== back) continue;
                    path(
                        a,
                        b,
                        back ? "#7796a588" : "#9dbec8ab",
                        back ? 1 : 1.1,
                        back ? [5, 5] : [],
                    );
                }
    }
    box(true);
    const rad =
        (Math.max(1.5, Math.min(47, (size * 0.223) / Math.cbrt(N))) * Number($("radius").value)) /
        100;
    const key = $("paint").value;
    spots = [];
    for (let i = 0; i < N; i++) {
        if (isolated && i !== active && i !== other) continue;
        const q = point(p, i);
        q.i = i;
        q.r =
            rad *
            clamp(1 + q.d * 0.085, 0.7, 1.3) *
            (!clean && (i === active || i === other) ? 1.15 : 1);
        spots.push(q);
    }
    spots.sort((a, b) => a.d - b.d);
    function sphere(q) {
        const { i, x, y, r, d } = q;
        if (x < -r || x > w + r || y < -r || y > h + r) return;
        const t = Math.min(
            1,
            Math.max(0, key === "index" ? i / Math.max(1, N - 1) : 0.5 + d * 0.72),
        );
        const selected = !clean && (i === active || i === other);
        const color = selected
            ? "#ffb553"
            : key === "element"
              ? palette[species.indexOf(D.symbols[i]) % palette.length]
              : null;
        const rgb = color
            ? [1, 3, 5].map((k) => parseInt(color.slice(k, k + 2), 16))
            : [46 + 57 * t, 100 + 131 * t, 136 + 62 * t];
        // Lambert-like matte shading, light from upper left.
        function shade(k, b = 0) {
            return "rgb(" + rgb.map((v) => Math.round(v * k + b)).join(",") + ")";
        }
        const light = c.createRadialGradient(
            x - r * 0.36,
            y - r * 0.42,
            0,
            x - r * 0.15,
            y - r * 0.13,
            r * 1.18,
        );
        light.addColorStop(0, shade(1.01, 28));
        light.addColorStop(0.37, shade(1));
        light.addColorStop(0.76, shade(0.71));
        light.addColorStop(1, shade(0.45));
        circle(x, y, r, light, shade(0.72), 0.45);
        if (!clean && i === hover && !selected) circle(x, y, r + 2, null, "white", 1.6);
    }
    for (const q of spots) sphere(q);
    box(false);
    if (clean) return;
    const a = spots.find((q) => q.i === active),
        b = spots.find((q) => q.i === other);
    if (a && $("trail").checked) {
        const first = Math.max(0, fi - 40);
        for (let j = first + 1; j <= fi; j++) {
            const p0 = D.frames[j - 1].p,
                p1 = D.frames[j].p;
            if (
                L &&
                [0, 1, 2].some((k) => Math.abs(p0[active * 3 + k] - p1[active * 3 + k]) >= L / 2)
            )
                continue;
            const u = point(p0, active),
                v = point(p1, active);
            c.globalAlpha = 0.32 + (0.68 * (j - first)) / (fi - first);
            path(u, v, "#ffcd7c", 2);
            if (j % 5 === 0) circle(u.x, u.y, 2, "#ffe4a2");
        }
        c.globalAlpha = 1;
    }
    if (a && b) {
        const wrap =
            L && [0, 1, 2].some((k) => Math.abs(p[active * 3 + k] - p[other * 3 + k]) > L / 2);
        if (!wrap) path(a, b, "#ffdda2", 1.75, [4, 3]);
    }
    function mark(q, sign) {
        const { x, y, r, i } = q;
        // Selection is an overlay, including for particles behind the front plane.
        sphere(q);
        circle(x, y, r + 3, null, "#ffd18b", 1.5);
        const text = D.symbols[i] + " #" + (i + 1);
        c.font = "600 12px system-ui";
        const width = c.measureText(text).width + 16;
        const dx = x + width + 50 > w || (sign === -1 && x > width + 40) ? -1 : 1;
        const dy = y < 72 ? 1 : -1;
        const elbow = { x: x + dx * (r + 24), y: y + dy * (r + 23) };
        const end = { x: elbow.x + dx * 17, y: elbow.y };
        path({ x: x + dx * (r + 3) * 0.707, y: y + dy * (r + 3) * 0.707 }, elbow, "#ffce89", 1.3);
        path(elbow, end, "#ffce89", 1.3);
        c.beginPath();
        const l = end.x - (dx === -1 ? width : 0);
        c.roundRect(l, end.y - 12, width, 24, 5);
        c.fillStyle = "#ffce89";
        c.fill();
        c.fillStyle = "#432908";
        c.textBaseline = "middle";
        c.fillText(text, l + 8, end.y + 0.5);
    }
    if (a) mark(a, b && a.x < b.x ? -1 : 1);
    if (b) mark(b, a && a.x < b.x ? 1 : -1);
    const origin = { x: thin ? 35 : 52, y: h - (thin ? 36 : 48) };
    c.textAlign = "center";
    c.textBaseline = "middle";
    c.font = "600 11px system-ui";
    for (const [j, color] of ["#ff9c91", "#79dfbe", "#89bbff"].entries()) {
        const [x, y] = rotate(+(j === 0), +(j === 1), +(j === 2));
        const m = thin ? 20 : 26,
            end = { x: origin.x + x * m, y: origin.y + y * m };
        path(origin, end, color, 1.7);
        circle(end.x, end.y, 2.5, color);
        c.fillStyle = color;
        c.fillText("XYZ"[j], end.x + x * 10, end.y + y * 11 + 1);
    }
    circle(origin.x, origin.y, 3, "#d7eeee");
    if (w > 590) {
        const target = 83 / scale,
            base = 10 ** Math.floor(Math.log10(target)),
            dist = base * (target / base >= 5 ? 5 : target / base >= 2 ? 2 : 1);
        const X = 108,
            Y = h - 32;
        c.fillStyle = "#c6d7db";
        c.font = "12px " + mono;
        c.textAlign = "left";
        c.fillText(format(dist, 3) + " " + unit("x"), X, Y - 14);
        c.fillRect(X, Y, dist * scale, 1.3);
        c.fillRect(X, Y - 3, 1.3, 7);
        c.fillRect(X + dist * scale, Y - 3, 1.3, 7);
    }
}
function hit(e) {
    const b = world.getBoundingClientRect();
    return (
        spots.findLast(
            (q) => Math.hypot(q.x - e.clientX + b.left, q.y - e.clientY + b.top) < q.r + 4,
        )?.i ?? -1
    );
}
function setZoom(v) {
    zoom = clamp(v, 0.36, 4);
    render();
}
function resetCamera() {
    yaw = -0.68;
    tilt = 0.32;
    zoom = 1;
    render();
}
world.onpointerdown = (e) => {
    world.setPointerCapture(e.pointerId);
    drag = { x: e.clientX, y: e.clientY, yaw, tilt, moved: false };
};
world.onpointermove = (e) => {
    if (!drag) {
        const v = hit(e);
        if (v !== hover) {
            hover = v;
            world.style.cursor = v === -1 ? "grab" : "pointer";
            render();
        }
        return;
    }
    const dx = e.clientX - drag.x,
        dy = e.clientY - drag.y;
    if (!drag.moved && Math.hypot(dx, dy) < 4) return;
    drag.moved = true;
    yaw = drag.yaw + dx * 0.009;
    tilt = drag.tilt + dy * 0.009;
    render();
};
world.onpointerup = (e) => {
    if (drag && !drag.moved) {
        const i = hit(e);
        if (i >= 0 && !document.body.classList.contains("full")) selectAtom(i);
    }
    drag = null;
};
world.onpointercancel = () => (drag = null);
world.onpointerleave = () => {
    hover = -1;
    render();
};
world.onwheel = (e) => {
    e.preventDefault();
    setZoom(zoom * Math.exp(-e.deltaY * 0.001));
};
$("plus").onclick = () => setZoom(zoom * 1.18);
$("minus").onclick = () => setZoom(zoom / 1.18);
$("home").onclick = resetCamera;
$("radius").oninput = () => {
    fillTrack($("radius"));
    $("radiusOut").textContent = (+$("radius").value / 100).toFixed(2) + "×";
    render();
};
$("paint").onchange = () => {
    colorLegend();
    render();
};
$("cell").onchange = $("trail").onchange = render;
