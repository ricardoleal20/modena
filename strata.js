/* Radial distribution waterfall. Each ridge is a saved argon profile.
   The projection uses log radius and an arctangent height scale so the
   crystal at step zero and the subsequent liquid share one set of axes. */
(() => {
  "use strict";
  const scenes = new WeakMap();
  const paper = "#110e1a";

  function landscape(width, height) {
    const { radii } = window.modenaArgonRun;
    const { traces, steps } = window.modenaRadialProfiles;
    const small = width < 620;
    const start = radii[0], range = Math.log(radii.at(-1) / start);
    const distance = r => Math.log(r / start) / range;
    const xs = radii.map(distance);
    // Track one fixed distance on the first peak to avoid jumping between local maxima.
    const marker = radii.findIndex(r => r >= 1.12);
    const reference = Math.atan(3.5 * .53);
    const level = g => Math.atan(g * .53) / reference;
    const peak = height * (small ? .312 : .316);
    const skew = height * (small ? .075 : .12);

    function project(t, u) {
      const depth = t / (1.15 - .15 * t);
      const span = width * (.767 + depth * .123);
      return {
        x: width * (.22 - .207 * depth) + u * span,
        y: height * (.495 + (small ? .398 : .42) * depth) - (u - .25) * skew * (span / width),
        scale: peak * (.84 + .16 * depth)
      };
    }

    function ridge(index, solid = false) {
      const t = index / (steps.length - 1);
      const a = Math.floor(index), b = Math.min(a + 1, traces.length - 1);
      const blend = index - a;
      const first = project(t, 0), last = project(t, 1);
      const line = new Path2D();
      let anchor;
      for (let k = 0; k < xs.length; k++) {
        const value = traces[a][k] + blend * (traces[b][k] - traces[a][k]);
        const x = first.x + (last.x - first.x) * xs[k];
        const y = first.y + (last.y - first.y) * xs[k] - level(value) * first.scale;
        if (k === 0) line.moveTo(x, y);
        else line.lineTo(x, y);
        if (k === marker) anchor = { x, y };
      }
      if (!solid) return { line, anchor, first, last, t };
      const face = new Path2D(line);
      face.lineTo(last.x, last.y);
      face.lineTo(first.x, first.y);
      face.closePath();
      return { line, face, anchor, first, last, t };
    }

    return { ridge, project, distance, small, steps };
  }

  function palette(ctx, row) {
    const { first, last } = row;
    const tilt = (last.y - first.y) / (last.x - first.x);
    const scale = first.scale / (1 + tilt * tilt);
    const ink = ctx.createLinearGradient(first.x, first.y, first.x + tilt * scale, first.y - scale);
    ink.addColorStop(0, "#814ca7");
    ink.addColorStop(.24, "#b563df");
    ink.addColorStop(.41, "#e768b3");
    ink.addColorStop(.57, "#fc7182");
    ink.addColorStop(.73, "#ff825e");
    ink.addColorStop(.93, "#ffb174");
    ink.addColorStop(1, "#ffe0ab");
    return ink;
  }

  function axes(ctx, scene, current, step, alpha) {
    const { distance, project, small } = scene;
    ctx.lineWidth = 1;
    ctx.fillStyle = "#c1b2c6";
    ctx.strokeStyle = "#856b84";
    ctx.font = (small ? 10 : 12) + "px Plex, ui-monospace, monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.beginPath();
    for (let i = 8; i <= 31; i++) {
      const p = project(1, distance(i / 10));
      const major = i % 5 === 0;
      ctx.moveTo(p.x, p.y + 4);
      ctx.lineTo(p.x, p.y + (major ? 11 : 7));
      if (major && (!small || i % 10 === 0)) ctx.fillText((i / 10).toFixed(1), p.x, p.y + (small ? 19 : 22));
    }
    const endpoint = project(1, 1);
    ctx.textAlign = "right";
    ctx.fillText("r / σ", Math.min(scene.width - 7, endpoint.x + (small ? 28 : 51)), endpoint.y + (small ? 7 : 12));
    ctx.stroke();
    ctx.globalAlpha = alpha;
    // Keep the callout clear of both tall initial peaks and the phone bezel.
    const { x: ax, y: ay } = current.anchor;
    const label = "STEP " + String(step).padStart(4, "0");
    const elbow = small ? 10 : 16;
    const x = Math.max(ctx.measureText(label).width + 13, ax - elbow);
    const top = current.first.y - current.first.scale - (small ? 27 : 42);
    const y = Math.max(12, Math.min(ay - 19, top));
    ctx.strokeStyle = "#ffce9fce";
    ctx.beginPath();
    ctx.moveTo(ax, ay);
    ctx.lineTo(ax, y + 9);
    ctx.lineTo(x, y);
    ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillStyle = "#ffddb1";
    ctx.fillText(label, x - 5, y);
    const glow = ctx.createRadialGradient(ax, ay, 2, ax, ay, 15);
    glow.addColorStop(0, "rgba(255,179,100,.62)");
    glow.addColorStop(1, "rgba(255,140,72,0)");
    ctx.fillStyle = glow;
    ctx.fillRect(ax - 15, ay - 15, 30, 30);
    ctx.strokeStyle = "#ffdfacaa";
    ctx.fillStyle = "#fff8da";
    ctx.beginPath();
    ctx.arc(ax, ay, small ? 5 : 6.5, 0, Math.PI * 2);
    ctx.stroke();
    ctx.beginPath();
    ctx.arc(ax, ay, small ? 2.4 : 3.1, 0, Math.PI * 2);
    ctx.fill();
  }

  // All 101 silhouettes are fixed. Keep their occlusion, colors and fine lines
  // at the display resolution, then draw only the moving section each frame.
  function prepare(canvas, width, height) {
    const scene = landscape(width, height);
    const field = document.createElement("canvas");
    field.width = canvas.width;
    field.height = canvas.height;
    const c = field.getContext("2d");
    c.setTransform(field.width / width, 0, 0, field.height / height, 0, 0);
    c.lineJoin = "round";
    c.lineCap = "round";
    c.fillStyle = paper;
    for (let i = 0; i < scene.steps.length; i += 2) {
      const row = scene.ridge(i, true);
      c.fill(row.face);
      c.strokeStyle = palette(c, row);
      c.lineWidth = scene.small ? .9 : 1.16;
      c.globalAlpha = i === 0 ? .115 : .64 + .23 * row.t;
      c.stroke(row.line);
      c.globalAlpha = 1;
    }
    // Diffuse a little of the field's own color into the surrounding darkness.
    // Avoid a full-canvas blur in the animation loop.
    if ("filter" in c) {
      const fog = document.createElement("canvas");
      fog.width = Math.ceil(width / 3);
      fog.height = Math.ceil(height / 3);
      const f = fog.getContext("2d");
      f.filter = "blur(3px)";
      f.drawImage(field, 0, 0, fog.width, fog.height);
      c.globalCompositeOperation = "lighter";
      c.globalAlpha = .29;
      c.drawImage(fog, 0, 0, width, height);
    }
    return { ...scene, field, width, height };
  }

  window.drawStrata = function drawStrata(ctx, width, height, progress, alpha = 1) {
    let scene = scenes.get(ctx);
    const { canvas } = ctx;
    if (!scene || scene.width !== width || scene.height !== height ||
        scene.field.width !== canvas.width || scene.field.height !== canvas.height) {
      scene = prepare(canvas, width, height);
      scenes.set(ctx, scene);
    }
    const t = Math.min(1, Math.max(0, progress / 20));
    const selected = scene.ridge(t * (scene.steps.length - 1));
    ctx.save();
    ctx.drawImage(scene.field, 0, 0, width, height);
    ctx.lineJoin = "round";
    ctx.lineCap = "round";
    // A soft warm edge pulls the current profile forward without altering its height.
    ctx.save();
    ctx.globalAlpha = alpha;
    ctx.strokeStyle = "rgba(255,134,71,.22)";
    ctx.lineWidth = scene.small ? 3.7 : 5;
    ctx.shadowColor = "#ff7845";
    ctx.shadowBlur = (scene.small ? 6 : 10) * canvas.width / width;
    ctx.stroke(selected.line);
    ctx.shadowBlur *= .5;
    ctx.strokeStyle = "#ffedbf";
    ctx.lineWidth = scene.small ? 1.35 : 1.7;
    ctx.stroke(selected.line);
    ctx.restore();
    axes(ctx, scene, selected, Math.round(t * scene.steps.at(-1)), alpha);
    ctx.restore();
  };
})();
