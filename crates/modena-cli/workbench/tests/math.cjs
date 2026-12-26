const fs = require("node:fs"),
    path = require("node:path");
const test = require("node:test"),
    assert = require("node:assert/strict");
const source = fs.readFileSync(path.join(__dirname, "../src/math.js"), "utf8");
const { describe, separation, radial, histogram, nearest } = require("node:vm").runInThisContext(
    "(()=>{" + source + ";return {describe,separation,radial,histogram,nearest}})()",
);

test("Sample standard deviation uses n-1 and missing values are never zero", () => {
    assert.deepEqual(describe([1, 2, 3, null].map((v) => ({ v }))), {
        n: 3,
        mean: 2,
        sd: 1,
        lo: 1,
        hi: 3,
    });
    assert.equal(describe([{ v: 5 }]).sd, null);
    assert.equal(describe([]).mean, null);
});
test("Minimum image across the cube boundary and direct distance", () => {
    const p = [0.1, 0, 0, 9.9, 0, 0];
    assert.ok(Math.abs(separation(p, 0, 1, 10) - 0.2) < 1e-12);
    assert.equal(separation(p, 0, 1, null), 9.8);
});
test("Instantaneous RDF counts unordered pairs once and divides by shell probability", () => {
    const points = radial([0, 0, 0, 1, 0, 0, 3, 0, 0], 8, 4);
    assert.deepEqual(
        points.map((p) => p.count),
        [0, 1, 1, 1],
    );
    assert.ok(Math.abs(points[1].v - 512 / (3 * ((4 * Math.PI) / 3) * 7)) < 1e-12);
    assert.equal(radial([0, 0, 0], 8).length, 0);
    assert.equal(radial([0, 0, 0, 1, 0, 0], null).length, 0);
});
test("Histogram conserves samples including the upper endpoint and constant input", () => {
    for (const xs of [
        [1, 2, 3, 4, 5],
        [5, 5, 5],
    ]) {
        const pts = xs.map((v) => ({ v }));
        assert.equal(
            histogram(pts, describe(pts)).reduce((a, b) => a + b.v, 0),
            xs.length,
        );
    }
});
test("Timeline snaps to earlier sample for equidistant frames", () => {
    const a = [100, 200, 500].map((step) => ({ step }));
    assert.equal(nearest(a, 150), 0);
    assert.equal(nearest(a, 151), 1);
    assert.equal(nearest(a, 500), 2);
});
