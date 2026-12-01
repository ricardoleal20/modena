/* A traveling surface swell. The background contours and page rules sample one height field. */
window.createSurfaceWave = function createSurfaceWave(canvas) {
  "use strict";
  const ctx = canvas.getContext("2d");
  if (!ctx) return null;

  const tau = Math.PI * 2;
  const styles = {
    subtle: { height: .78, opacity: .56 },
    pronounced: { height: 1.35, opacity: .96 }
  };
  const picker = document.querySelector(".wave-picker");
  const choices = picker.querySelectorAll("a");
  const reduced = window.matchMedia("(prefers-reduced-motion: reduce)");
  const stillPhase = .35;
  const bell = (x, spread) => Math.exp(-((x / spread) ** 2));
  const bandCount = 44;
  const bandOffsets = Array.from({ length: bandCount + 1 }, (_, i) => -1.72 + 2.36 * i / bandCount);
  // Pigment and opacity across the face of the wave stay fixed in material coordinates.
  const pigments = bandOffsets.slice(1).map((to, i) => {
    const s = (bandOffsets[i] + to) / 2;
    const main = bell(s + .15, .43), tail = bell(s + .96, .39), lip = bell(s, .12);
    const r = Math.round(62 + 29 * lip + 12 * tail);
    const g = Math.round(138 + 37 * main + 25 * lip - 16 * tail);
    const b = Math.round(167 + 22 * main + 14 * lip);
    return { color: `rgb(${r},${g},${b})`, opacity: .20 * main + .10 * tail + .145 * lip };
  });
  const rippleOffsets = [-1.50, -1.09, -.83, -.54, -.29, -.10, .03, .19];

  const rules = Array.from(document.querySelectorAll("[data-wave-rule], .capabilities-list > div"), el => {
    const bottom = el.dataset.waveRule === "bottom";
    const style = getComputedStyle(el);
    return { el, bottom, color: bottom ? style.borderBottomColor : style.borderTopColor };
  });
  let width, height, diagonal, nx, ny, bandWidth, amplitude;
  let dirty = true;
  let active = false;
  let still = false;
  let lastPhase = 0;
  let style = styles.subtle;

  function selectWave() {
    let name = document.documentElement.dataset.waveStyle || "subtle";
    for (const choice of choices) {
      if (choice.hash === location.hash) name = choice.hash.slice("#wave-".length);
    }
    style = styles[name];
    document.documentElement.dataset.waveStyle = name;
    for (const choice of choices) {
      if (choice.hash === "#wave-" + name) choice.setAttribute("aria-current", "true");
      else choice.removeAttribute("aria-current");
    }
    draw(still ? stillPhase : lastPhase);
  }

  function measure() {
    width = canvas.clientWidth;
    height = canvas.clientHeight;
    if (!width || !height) return false;
    const resolution = Math.min(devicePixelRatio || 1, 1.25, 1800 / width);
    canvas.width = Math.round(width * resolution);
    canvas.height = Math.round(height * resolution);
    ctx.setTransform(canvas.width / width, 0, 0, canvas.height / height, 0, 0);
    diagonal = Math.hypot(width, height);
    nx = width / diagonal;
    ny = height / diagonal;
    bandWidth = diagonal * .115;
    amplitude = Math.min(38, Math.max(20, height * .044));
    for (const rule of rules) {
      const rect = rule.el.getBoundingClientRect();
      rule.left = rect.left;
      rule.right = rect.right;
      rule.top = window.scrollY + (rule.bottom ? rect.bottom - .5 : rect.top + .5);
    }
    dirty = false;
    return true;
  }

  function draw(phase) {
    if ((!active && !still) || (dirty && !measure())) return;
    lastPhase = phase;
    ctx.clearRect(0, 0, width, height);
    // A train of crests moves down the screen diagonal. Water along each crest
    // rolls sideways as it advances; the trailing ripples fan out with a delay.
    const angle = phase * tau;
    const pitch = 1.05 * diagonal;
    const leading = (phase + .025) * pitch;
    const vMin = -width * ny - 24;
    const vMax = height * nx + 24;
    const bend = diagonal * .105 * style.height;
    function ridge(q) {
      return bend * (.64 * Math.sin(5.4 * q - 2 * angle + .4)
        + .29 * Math.sin(11.6 * q + angle - .65)
        + .12 * Math.sin(18 * q - 3 * angle));
    }
    function breadth(q) {
      return bandWidth * (.92 + .22 * Math.sin(7 * q + angle)
        + .12 * Math.sin(13 * q - 2 * angle));
    }

    // Cross-sections are shared by the light on the lip and the bands of color below it.
    const crossSections = [];
    for (let v = vMin; v <= vMax + 14; v += 14) {
      const q = v / diagonal;
      crossSections.push({
        v, ridge: ridge(q), breadth: breadth(q),
        roll: 12 * q - 2 * angle, ripple: 18.5 * q + 3 * angle
      });
    }
    function contour(offset) {
      const coordinates = new Float32Array(2 * crossSections.length);
      const wake = Math.max(0, -offset);
      crossSections.forEach((s, i) => {
        const lag = wake * (.26 * Math.sin(s.roll + 3.8 * offset) +
          .105 * Math.sin(s.ripple - 4.6 * offset));
        const u = s.ridge + s.breadth * (offset + lag);
        coordinates[2 * i] = nx * u - ny * s.v;
        coordinates[2 * i + 1] = ny * u + nx * s.v;
      });
      return coordinates;
    }

    function outline(points) {
      const path = new Path2D();
      path.moveTo(points[0], points[1]);
      for (let i = 2; i < points.length; i += 2) path.lineTo(points[i], points[i + 1]);
      return path;
    }

    // Adjacent bands share their boundary. Reuse their geometry for the next crest at the edge of the screen.
    const edges = bandOffsets.map(contour);
    const faces = pigments.map((_, i) => {
      const path = outline(edges[i]);
      const next = edges[i + 1];
      for (let j = next.length - 2; j >= 0; j -= 2) path.lineTo(next[j], next[j + 1]);
      path.closePath();
      return path;
    });
    const ripples = rippleOffsets.map(offset => {
      const light = ctx.createLinearGradient(-ny * vMin, nx * vMin, -ny * vMax, nx * vMax);
      for (let n = 0; n <= 8; n++) {
        const t = n / 8;
        const glint = (.5 + .5 * Math.cos(t * tau * 1.65 - 2 * angle + offset * 3)) ** 3;
        light.addColorStop(t, "rgba(143,216,218," + (.16 + .70 * glint) + ")");
      }
      const lip = offset === .03;
      return { path: outline(contour(offset)), light, thickness: lip ? 1.65 : 1,
        opacity: lip ? .93 : .20 + .25 * bell(offset + .25, .65) };
    });

    for (const center of [leading - pitch, leading, leading + pitch]) {
      if (center < -.32 * diagonal || center > 1.49 * diagonal) continue;
      ctx.save();
      ctx.translate(nx * center, ny * center);
      faces.forEach((face, i) => {
        ctx.globalAlpha = style.opacity * pigments[i].opacity;
        ctx.fillStyle = pigments[i].color;
        ctx.fill(face);
      });
      for (const ripple of ripples) {
        ctx.globalAlpha = style.opacity * ripple.opacity;
        ctx.lineWidth = ripple.thickness;
        ctx.strokeStyle = ripple.light;
        ctx.stroke(ripple.path);
      }
      ctx.restore();
    }

    ctx.globalAlpha = 1;
    ctx.lineWidth = 1;
    if (still) return; // Retain the page's native rules when the background is a still.
    function lift(x, y) {
      const q = (-x * ny + y * nx) / diagonal;
      const distance = x * nx + y * ny - leading - ridge(q);
      const nearest = distance - pitch * Math.round(distance / pitch);
      const s = nearest / breadth(q);
      return amplitude * style.height * (bell(s, .43) - .45 * bell(s + .53, .31)
        + .24 * bell(s + 1.05, .36));
    }
    const scroll = window.scrollY;
    for (const rule of rules) {
      const y = rule.top - scroll;
      if (y < -amplitude || y > height + amplitude) continue;
      ctx.strokeStyle = rule.color;
      ctx.beginPath();
      ctx.moveTo(rule.left, y - .27 * lift(rule.left, y));
      for (let x = rule.left + 16; x < rule.right; x += 16) {
        ctx.lineTo(x, y - .27 * lift(x, y));
      }
      ctx.lineTo(rule.right, y - .27 * lift(rule.right, y));
      ctx.stroke();
    }
  }

  selectWave();
  window.addEventListener("hashchange", selectWave);
  picker.hidden = false;
  const observer = new ResizeObserver(() => {
    dirty = true;
    if (still) draw(stillPhase);
  });
  observer.observe(canvas);
  observer.observe(document.body);
  rules.forEach(rule => observer.observe(rule.el));
  return {
    draw,
    setActive(on) {
      const showStill = !on && reduced.matches && !document.hidden;
      if (on === active && showStill === still) return;
      active = on;
      still = showStill;
      document.documentElement.classList.toggle("wave-active", on);
      dirty = true;
      if (still) draw(stillPhase);
      else if (!on) ctx.clearRect(0, 0, width || 0, height || 0);
    }
  };
};
