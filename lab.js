(() => {
  "use strict";
  const byId = id => document.getElementById(id);
  const citationButton = byId("copy-citation");
  citationButton.hidden = false;
  citationButton.addEventListener("click", async () => {
    const bibtex = byId("bibtex");
    const status = byId("copy-status");
    try {
      await navigator.clipboard.writeText(bibtex.textContent.trim());
      status.textContent = "BibTeX copied.";
    } catch {
      byId("bibtex-details").open = true;
      const range = document.createRange();
      range.selectNodeContents(bibtex);
      const selection = window.getSelection();
      selection.removeAllRanges();
      selection.addRange(range);
      let copied = false;
      try { copied = document.execCommand("copy"); } catch { /* The user can copy the selection. */ }
      status.textContent = copied ? "BibTeX copied." : "BibTeX selected. Use your browser’s Copy command.";
    }
  });

  const reduced = window.matchMedia("(prefers-reduced-motion: reduce)");
  const wave = window.createSurfaceWave?.(byId("surface-wave"));
  const data = window.modenaArgonRun;
  const particles = byId("particles");
  const map = byId("map");
  const cycleMs = 7200;
  const waveCycleMs = 5600;
  let phase = reduced.matches ? .5 : 0;
  let wavePhase = 0;
  let inView = false;
  let tick = null;
  let previousTime = null;
  let instrument;

  function paintFigures() {
    // One pass through the saved sequence and back, with continuous velocity at both turns.
    const fraction = (1 - Math.cos(2 * Math.PI * phase)) / 2;
    instrument.draw(fraction * (data.frames.length - 1));
  }

  try {
    instrument = window.createParticleInstrument(particles, map, data);
    paintFigures();
    document.documentElement.classList.add("enhanced");
  } catch {
    instrument = null; // The saved figures remain visible if Canvas 2D is unavailable.
  }

  function animate(now) {
    if (previousTime !== null) {
      const elapsed = now - previousTime;
      phase = (phase + elapsed / cycleMs) % 1;
      wavePhase = (wavePhase + elapsed / waveCycleMs) % 1;
    }
    previousTime = now;
    wave?.draw(wavePhase);
    if (instrument && inView) paintFigures();
    tick = requestAnimationFrame(animate);
  }

  function syncMotion() {
    const enabled = !reduced.matches && !document.hidden;
    wave?.setActive(enabled);
    if (enabled && (wave || (instrument && inView))) {
      if (tick === null) tick = requestAnimationFrame(animate);
    } else {
      cancelAnimationFrame(tick);
      tick = null;
      previousTime = null;
    }
  }

  if (instrument) {
    const resize = new ResizeObserver(paintFigures);
    resize.observe(particles);
    resize.observe(map);
    new IntersectionObserver(([entry]) => {
      inView = entry.isIntersecting;
      syncMotion();
    }).observe(document.querySelector(".lab"));
  }
  reduced.addEventListener("change", syncMotion);
  document.addEventListener("visibilitychange", syncMotion);
  syncMotion();
})();
