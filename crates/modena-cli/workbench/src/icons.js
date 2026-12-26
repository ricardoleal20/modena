const paths = {
    down: "M6 9l6 6 6-6",
    live: "M14 12a2 2 0 1 1-4 0 2 2 0 1 1 4 0M8 7a7 7 0 0 0 0 10m8-10a7 7 0 0 1 0 10M5 4a11 11 0 0 0 0 16M19 4a11 11 0 0 1 0 16",
    cube: "M12 2 3 7v10l9 5 9-5V7z M3 7l9 5 9-5m-9 5v10",
    chart: "M3 3v18h18M6 15l4-5 4 3 7-9",
    atoms: "M7 9a3 3 0 1 1 0-6 3 3 0 1 1 0 6z M18 13a3 3 0 1 1 0-6 3 3 0 1 1 0 6z M9 21a3 3 0 1 1 0-6 3 3 0 1 1 0 6z M10 7l5 2m1 3-5 4m-3-1L7 9",
    help: "M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0 M9 9a3 3 0 1 1 4 3c-1 .5-1 1-1 2m0 3h.01",
    folder: "M3 18V5q0-1 1-1h5l2 3h8q2 0 2 2v1M3 19h16l3-9H6z",
    save: "M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5",
    expand: "M4 9V4h5m6 0h5v5m0 6v5h-5M9 20H4v-5",
    shrink: "M9 4v5H4m11-5v5h5M4 15h5v5m6 0v-5h5",
    reset: "M4 4v6h6M4 10a8 8 0 1 1 2 8",
    plus: "M12 5v14M5 12h14",
    minus: "M5 12h14",
    prev: "M6 5v14M18 5 8 12l10 7z",
    next: "M18 5v14M6 5l10 7-10 7z",
    play: "M7 4v16l12-8z",
    pause: "M6 5h4v14H6zM14 5h4v14h-4z",
    stop: "M6 6h12v12H6z",
    loop: "M17 2l4 4-4 4m4-4H7q-4 0-4 5M7 22l-4-4 4-4m-4 4h14q4 0 4-5",
    controls:
        "M3 6h9m5 0h4M3 12h3m5 0h10M3 18h11m5 0h2M17 6a2.5 2.5 0 1 1-5 0 2.5 2.5 0 1 1 5 0M11 12a2.5 2.5 0 1 1-5 0 2.5 2.5 0 1 1 5 0M19 18a2.5 2.5 0 1 1-5 0 2.5 2.5 0 1 1 5 0",
    target: "M20 12a8 8 0 1 1-16 0 8 8 0 1 1 16 0 M12 1v5m0 12v5M1 12h5m12 0h5M14 12a2 2 0 1 1-4 0 2 2 0 1 1 4 0",
    left: "M15 6l-6 6 6 6",
    right: "M9 6l6 6-6 6",
    eye: "M2 12Q12-4 22 12 12 28 2 12M15 12a3 3 0 1 1-6 0 3 3 0 1 1 6 0",
    ruler: "M2 16 16 2l6 6L8 22zM6 12l3 3m1-7 3 3m1-7 3 3",
    hist: "M3 20h18M5 16V9h3v7zm6 0V3h3v13zm6 0v-5h3v5z",
    table: "M3 4h18v16H3zM3 9h18M3 15h18M10 4v16",
    sigma: "M19 7V4H5l8 8-8 8h14v-3",
    range: "M7 5H4v14h3m10 0h3V5h-3M8 12h8",
    layers: "M2 7l10-5 10 5-10 5zM2 12l10 5 10-5M2 17l10 5 10-5",
    info: "M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0M11 11h1v5h1m-1-9h.01",
    x: "M5 5l14 14m0-14L5 19",
};
function icon(k) {
    return (
        '<svg viewBox="0 0 24 24" aria-hidden="true" stroke-linecap="round" stroke-linejoin="round" stroke-width="1.8" stroke="currentColor" fill="' +
        (["pause", "play", "prev", "next"].includes(k) ? "currentColor" : "none") +
        '"><path d="' +
        paths[k] +
        '"/></svg>'
    );
}
document.querySelectorAll("[data-i]").forEach((el) => (el.outerHTML = icon(el.dataset.i)));
