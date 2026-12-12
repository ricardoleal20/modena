(() => {
  "use strict";
  if (document.getElementById("project").hidden) return;
  const reduced = matchMedia("(prefers-reduced-motion: reduce)");

  // A miniature of the ridges responds to inspection. Only animate during a change.
  function contourArt(canvas) {
    const context = canvas.getContext("2d");
    const peaks = [
      [[.33, .12, .92], [.63, .16, .56]],
      [[.22, .09, .37], [.45, .09, .88], [.68, .09, .56]],
      [[.28, .11, .73], [.7, .11, .73]],
      [[.52, .22, .85]],
      [[.36, .18, .48], [.64, .1, .94]],
      [[.2, .075, .35], [.38, .075, .54], [.56, .075, .74], [.74, .075, .9]]
    ];
    const layers = 22;
    const samples = 128;
    function shape(index) {
      return Array.from({length:layers}, (_, row) => {
        const depth = row / (layers - 1);
        return Array.from({length:samples + 1}, (_, col) => {
          const x = col / samples;
          let y = 0;
          for (const [center, spread, height] of peaks[index]) {
            const dx = (x - center - .105 * (depth - .5)) / spread;
            y += height * Math.exp(-dx * dx) * (.75 + .25 * Math.sin(8 * center + 4 * depth + index));
          }
          return .64 + depth * .31 - y * .59;
        });
      });
    }
    let active = 0;
    let current = shape(0);
    let animation;
    function paint() {
      const {width, height} = canvas;
      context.clearRect(0, 0, width, height);
      current.forEach((points, row) => {
        const t = row / (layers - 1);
        context.beginPath();
        for (let i = 0; i <= samples; i++) context.lineTo(i * width / samples, points[i] * height);
        context.strokeStyle = 'hsl(' + (262 + t * 122) + ' 95% ' + (70 + t * 10) + '% / ' + (.34 + t * .65) + ')';
        context.lineWidth = height / 140;
        context.stroke();
      });
    }
    new ResizeObserver(() => {
      const density = Math.min(devicePixelRatio, 2);
      canvas.width = Math.round(canvas.clientWidth * density);
      canvas.height = Math.round(canvas.clientHeight * density);
      paint();
    }).observe(canvas);

    return index => {
      if (index === active) return;
      active = index;
      cancelAnimationFrame(animation);
      const start = performance.now();
      const from = current.map(points => points.slice());
      const target = shape(index);
      function update(now) {
        const progress = reduced.matches ? 1 : Math.min(1, Math.max(0, (now - start) / 530));
        current.forEach((points, row) => {
          const delay = .19 * row / layers;
          const weight = 1 - (1 - Math.max(0, progress - delay) / (1 - delay)) ** 3;
          for (let i = 0; i <= samples; i++) {
            points[i] = from[row][i] + (target[row][i] - from[row][i]) * weight;
          }
        });
        paint();
        if (progress < 1) animation = requestAnimationFrame(update);
      }
      update(start);
    };
  }

  const contours = document.getElementById("contours");
  const showShape = contours.clientWidth ? contourArt(contours) : () => {};
  const list = document.querySelector(".capabilities-list");
  const buttons = Array.from(list.querySelectorAll("button"));
  let current = 0;
  buttons.forEach((button, index) => {
    const panel = document.getElementById(button.getAttribute("aria-controls"));
    button.addEventListener("pointerenter", event => {
      if (event.pointerType === "mouse") showShape(index);
    });
    button.addEventListener("focus", () => showShape(index));
    button.addEventListener("click", () => {
      const opening = button.getAttribute("aria-expanded") !== "true";
      button.setAttribute("aria-expanded", String(opening));
      panel.inert = !opening;
      current = opening ? index : Math.max(0, buttons.findIndex(item => item.getAttribute("aria-expanded") === "true"));
      showShape(current);
    });
  });
  list.addEventListener("pointerleave", () => showShape(current));
  list.addEventListener("focusout", event => {
    if (!list.contains(event.relatedTarget)) showShape(current);
  });

  async function copy(block) {
    try {
      await navigator.clipboard.writeText(block.textContent);
      return true;
    } catch {
      const selection = window.getSelection();
      selection.selectAllChildren(block);
      // Keep line breaks and omit the generated shell prompts in older webviews.
      const plainText = event => {
        if (!event.clipboardData) return;
        event.clipboardData.setData("text/plain", block.textContent);
        event.preventDefault();
      };
      document.addEventListener("copy", plainText);
      try {
        if (document.execCommand("copy")) {
          selection.removeAllRanges();
          return true;
        }
      } catch { /* Leave the selection ready to copy manually. */ }
      finally { document.removeEventListener("copy", plainText); }
      return false;
    }
  }
  document.querySelectorAll("[data-copy]").forEach(button => {
    const block = document.getElementById(button.dataset.copy);
    const status = button.querySelector("[role=status]");
    let reset;
    button.addEventListener("click", async () => {
      if (button.dataset.state === "busy") return;
      clearTimeout(reset);
      button.dataset.state = "busy";
      const copied = await copy(block);
      button.dataset.state = copied ? "copied" : "selected";
      status.textContent = copied ? "Copied" : "Selected";
      reset = setTimeout(() => {
        delete button.dataset.state;
        status.textContent = "Copy";
      }, 1900);
    });
  });
})();
