// Statistics for a finite, unweighted window. No assumption of independent samples.
function describe(points) {
    let n = 0,
        mean = 0,
        m2 = 0,
        lo = Infinity,
        hi = -Infinity;
    for (const { v } of points) {
        if (!Number.isFinite(v)) continue;
        const d = v - mean;
        mean += d / ++n;
        m2 += d * (v - mean);
        lo = Math.min(lo, v);
        hi = Math.max(hi, v);
    }
    return {
        n,
        mean: n ? mean : null,
        sd: n > 1 ? Math.sqrt(Math.max(0, m2) / (n - 1)) : null,
        lo: n ? lo : null,
        hi: n ? hi : null,
    };
}
function delta(x, L) {
    return L ? x - L * Math.round(x / L) : x;
}
function separation(p, a, b, L) {
    let q = 0;
    for (let k = 0; k < 3; k++) q += delta(p[a * 3 + k] - p[b * 3 + k], L) ** 2;
    return Math.sqrt(q);
}
// Only for a known 3D periodic cube and all particles at a single snapshot.
function radial(p, L, bins = 60) {
    const N = p.length / 3,
        dr = L / (2 * bins),
        counts = Array(bins).fill(0);
    if (!L || N < 2 || N > 800) return [];
    for (let i = 0; i < N; i++)
        for (let j = 0; j < i; j++) {
            const k = Math.floor(separation(p, i, j, L) / dr);
            if (k < bins) counts[k]++;
        }
    return counts.map((count, k) => {
        const shell = ((4 * Math.PI) / 3) * dr ** 3 * ((k + 1) ** 3 - k ** 3);
        return {
            x: (k + 0.5) * dr,
            v: (count * L ** 3) / (((N * (N - 1)) / 2) * shell),
            count,
            a: k * dr,
            b: (k + 1) * dr,
        };
    });
}
function histogram(series, stats) {
    if (!stats.n) return [];
    const bins = stats.hi === stats.lo ? 1 : Math.min(48, Math.ceil(Math.sqrt(stats.n)));
    const dx = (stats.hi - stats.lo) / bins || 1;
    const points = Array.from({ length: bins }, (_, i) => ({
        a: stats.lo + dx * i,
        b: i === bins - 1 ? stats.hi : stats.lo + dx * (i + 1),
        x: i,
        v: 0,
    }));
    for (const { v } of series)
        if (Number.isFinite(v)) points[Math.min(bins - 1, Math.floor((v - stats.lo) / dx))].v++;
    return points;
}
function nearest(series, x, key = "step") {
    let l = 0,
        r = series.length - 1;
    while (l < r) {
        const m = (l + r) >> 1;
        if (series[m][key] < x) l = m + 1;
        else r = m;
    }
    return l > 0 && x - series[l - 1][key] <= series[l][key] - x ? l - 1 : l;
}
