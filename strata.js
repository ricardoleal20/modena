/* Radial distribution waterfall. Each ridge is a saved argon profile.
   The projection uses log radius and an arctangent height scale so the
   crystal at step zero and the subsequent liquid share one set of axes. */
(() => {
  "use strict";
  const scenes = new WeakMap();
  const paper = "#100e19";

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

    function ridge(index) {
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
      const face = new Path2D(line);
      face.lineTo(last.x, last.y);
      face.lineTo(first.x, first.y);
      face.closePath();
      return { line, face, anchor, first, last, t };
    }

    const rows = [];
    for (let i = 0; i < traces.length; i += 2) rows.push(ridge(i));
    return { rows, ridge, project, distance, small, steps };
  }

  function palette(ctx, row) {
    const { first, last } = row;
    const tilt = (last.y - first.y) / (last.x - first.x);
    const scale = first.scale / (1 + tilt * tilt);
    const ink = ctx.createLinearGradient(first.x, first.y, first.x + tilt * scale, first.y - scale);
    ink.addColorStop(0, "#764391");
    ink.addColorStop(.24, "#a54dce");
    ink.addColorStop(.41, "#cc58a6");
    ink.addColorStop(.57, "#fc666e");
    ink.addColorStop(.73, "#ff7955");
    ink.addColorStop(.93, "#ffa769");
    ink.addColorStop(1, "#ffdfad");
    return ink;
  }

  function axes(ctx, scene, current, step) {
    const { distance, project, small } = scene;
    ctx.lineWidth = 1;
    ctx.fillStyle = "#bdaaba";
    ctx.strokeStyle = "#675265";
    ctx.font = (small ? 9 : 11) + "px ui-monospace, Menlo, monospace";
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
    ctx.fillText("r / σ", endpoint.x + (small ? 13 : 32), endpoint.y + (small ? 5 : 12));
    ctx.stroke();
    ctx.fillStyle = "#ffdeb0";
    ctx.textAlign = "left";
    const x = current.anchor.x - (small ? 10 : 18);
    const y = current.first.y - current.first.scale - (small ? 26 : 46);
    ctx.strokeStyle = "#f6c6a4";
    ctx.beginPath();
    ctx.moveTo(current.anchor.x, current.anchor.y);
    ctx.lineTo(current.anchor.x, y + 8);
    ctx.lineTo(x, y);
    ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillText("STEP " + String(step).padStart(4, "0"), x - 5, y);
    ctx.beginPath();
    ctx.arc(current.anchor.x, current.anchor.y, 3, 0, Math.PI * 2);
    ctx.fill();
  }

  window.drawStrata = function drawStrata(ctx, width, height, progress) {
    let scene = scenes.get(ctx);
    if (!scene || scene.width !== width || scene.height !== height) {
      scene = { ...landscape(width, height), width, height };
      for (const row of scene.rows) row.ink = palette(ctx, row);
      scenes.set(ctx, scene);
    }
    const t = Math.min(1, Math.max(0, progress / 20));
    const selected = scene.ridge(t * (scene.steps.length - 1));
    ctx.save();
    ctx.lineJoin = "round";
    ctx.lineCap = "round";
    for (const row of scene.rows) {
      const light = Math.exp(-(((row.t - t) / .085) ** 2));
      ctx.globalAlpha = 1;
      ctx.fillStyle = paper;
      ctx.fill(row.face);
      ctx.strokeStyle = row.ink;
      ctx.lineWidth = (scene.small ? .82 : 1.08) + light * .75;
      ctx.globalAlpha = row.t === 0 ? .12 : .65 + .1 * row.t + .25 * light;
      ctx.stroke(row.line);
    }
    ctx.globalAlpha = 1;
    ctx.save();
    ctx.shadowColor = "#ff8352";
    ctx.shadowBlur = scene.small ? 4 : 9;
    ctx.strokeStyle = "#ffe2b8";
    ctx.lineWidth = scene.small ? 1.3 : 1.7;
    ctx.stroke(selected.line);
    ctx.restore();
    axes(ctx, scene, selected, Math.round(t * scene.steps.at(-1)));
    ctx.restore();
  };
})();
