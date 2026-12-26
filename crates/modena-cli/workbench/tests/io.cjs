// SPDX-License-Identifier: MIT
// Run with node --test tests/io.cjs. No browser or third-party modules are required.
const assert = require("node:assert/strict");
const vm = require("node:vm");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const source = fs.readFileSync(path.join(__dirname, "../src/io.js"), "utf8");
const { parse, isAppend } = vm.runInThisContext("(() => {" + source + "\nreturn IO;})()");
const xyz = "2\nstep=100 time=0.500000 E=-2 T=0.7\nAr .2 .3 0\nNe -1 0 2e-3\n";
const next = xyz.replace("100", "200").replace("0.500000", "1.000000");
const head = "step,time,kinetic,potential,total,temperature,pressure,virial\n";
const csv = head + "100,0.5,1,-4,-3,1.1,0.2,-0.1\n150,0.75,1,-5,-4,1.2,0.3,-0.3\n";

test("XYZ comments and order survive BOM, CRLF and missing trailing newline", () => {
    const data = parse("\ufeff" + (xyz + next).trimEnd().replaceAll("\n", "\r\n"));
    assert.deepEqual(data.symbols, ["Ar", "Ne"]);
    assert.equal(data.indexed, false);
    assert.deepEqual(data.frames[0], { step: 100, time: 0.5, p: [0.2, 0.3, 0, -1, 0, 0.002] });
    assert.deepEqual(data.rows[1], { step: 200, time: 1, total: -2, temperature: 0.7 });
});

test("CSV takes precedence on independent cadence, including restored step", () => {
    const data = parse(xyz + next, csv);
    assert.deepEqual(
        data.rows.map((r) => r.step),
        [100, 150],
    );
    assert.deepEqual(
        data.frames.map((r) => r.step),
        [100, 200],
    );
    assert.equal(data.rows[0].total, -3);
    assert.equal(data.rows[1].virial, -0.3);
});

test("XYZ generic and typed input, including isolated particle", () => {
    const frame = "1\n\nO 0 2 3\n";
    const d = parse(frame + frame);
    assert.equal(d.indexed, true);
    assert.deepEqual(d.frames[1], { step: 1, time: null, p: [0, 2, 3] });
    assert.deepEqual(d.rows, []);
    const t =
        "1\nProperties=species:S:1:pos:R:3:type:I:1:mass:R:1:charge:R:1\nCl 0 1 2 3 35.5 -1\n";
    assert.deepEqual(parse(t).frames[0].p, [0, 1, 2]);
    assert.throws(() => parse(t + t.replace("3 35.5", "1 35.5")), /type/);
    assert.throws(() => parse(t.replace("35.5", "-5")), /mass/);
    assert.throws(() => parse(t.replace("species", "coords")), /Properties/);
    assert.throws(() => parse(frame, csv), /step/);
});

test("partial input never emits truncated frames, even when ending inside a coordinate", () => {
    for (let n = 0; n < next.length; ++n) {
        const partial = next.slice(0, n);
        assert.deepEqual(parse(partial, csv, true), {
            frames: [],
            symbols: [],
            rows: [],
            indexed: false,
        });
        assert.deepEqual(parse(xyz + partial, "", true), parse(xyz));
    }
    assert.equal(parse(xyz + next, "", true).frames.length, 2);
    assert.deepEqual(parse(xyz, "\n", true).rows, []);
    for (let n = 1; n < csv.length; ++n) {
        const prefix = csv.slice(0, n);
        assert.equal(
            parse(xyz, prefix, true).rows.length,
            Math.max(0, prefix.split("\n").length - 2),
        );
    }
    assert.equal(parse(xyz, csv, true).rows.length, 2);
});

test("rejects inconsistent steps, clocks and malformed numeric fields", () => {
    assert.throws(() => parse(""), /frames/);
    assert.throws(() => parse(xyz.slice(0, -14)), /incomplete/);
    assert.throws(() => parse(xyz + xyz), /steps/);
    assert.throws(() => parse(xyz + next.replace("Ne", "Ar")), /order/);
    assert.throws(() => parse(xyz + next.replace("step=", "frame=")), /step/);
    assert.throws(() => parse(xyz + next.replace("1.000000", "0.04")), /timestamps/);
    assert.throws(() => parse(xyz.replace("100", "9007199254740992")), /integer/);
    assert.throws(() => parse(xyz, csv.replace("100,0.5", "100,0.54")), /differs/);
    assert.throws(() => parse(xyz, csv.replace("150", "100")), /steps/);
    assert.throws(() => parse(xyz, csv.replace("total", "ener")), /columns/);
    assert.throws(() => parse(xyz, csv.replace(",-4,", ",")), /eight/);
    assert.throws(() => parse(xyz, head), /header/);
    for (const bad of ["NaN", "Infinity", "3e500", "0xBC", "2,3", "2ab"]) {
        assert.throws(() => parse(xyz.replace(".2 .3", bad + " .3")), /finite/);
        assert.throws(() => parse(xyz, csv.replace("-4", bad)));
    }
});

test("limits atom count, total coordinates, and thermo row count", () => {
    assert.throws(() => parse("5001\n", "", true), /5,000/);
    assert.throws(() => parse(("5000\n\n" + "H 0 0 0\n".repeat(5000)).repeat(201)), /million/);
    const large = Array.from({ length: 150001 }, (_, i) => i + 101 + ",1,0,0,0,0,0,0\n").join("");
    assert.throws(() => parse(xyz, head + large), /150,000/);
});

test("live growth preserves existing frames and earlier thermodynamic samples", () => {
    const previous = parse(xyz + next, csv);
    const more = xyz + next + next.replace("step=200", "step=300");
    assert.ok(isAppend(previous, parse(more, csv)));
    assert.ok(!isAppend(previous, parse(more.replace(".2 .3", ".1 .3"), csv)));
    assert.ok(!isAppend(previous, parse(more, csv.replace("1.1", "1.9"))));
    assert.ok(!isAppend(previous, parse(xyz, csv)));
});
