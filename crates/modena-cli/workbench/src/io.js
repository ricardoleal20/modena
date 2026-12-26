// SPDX-License-Identifier: MIT
// Parse complete MODENA samples. No DOM, I/O or unit conversion here.
const IO = (() => {
    "use strict";
    const columns = [
        "step",
        "time",
        "kinetic",
        "potential",
        "total",
        "temperature",
        "pressure",
        "virial",
    ];
    const typed = "species:S:1:pos:R:3:type:I:1:mass:R:1:charge:R:1";

    function fail(message) {
        throw new Error(message);
    }

    function lines(text, partial) {
        // The last line of a growing file might end halfway through a number.
        const a = text.replace(/^\uFEFF/, "").split(/\r?\n/);
        if (partial || a.at(-1) === "") a.pop();
        return a;
    }

    function number(text, where) {
        if (!/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/.test(text) || !Number.isFinite(+text))
            fail(where + " must be a finite number.");
        return +text;
    }

    function integer(text, where) {
        if (!/^\d+$/.test(text) || !Number.isSafeInteger(+text))
            fail(where + " must be a nonnegative safe integer.");
        return +text;
    }

    function checkOrder(sample, last, source) {
        if (!last) return;
        if (sample.step <= last.step)
            fail(
                source + " contains repeated or out-of-order steps. Open each segment separately.",
            );
        if (sample.time != null && last.time != null && sample.time < last.time)
            fail(source + " contains decreasing timestamps.");
    }

    function parseCSV(text, partial, frames) {
        const a = lines(text, partial);
        const rows = [];
        if (partial && (!a.length || !text.trim())) return rows;
        if (
            a[0]
                ?.split(",")
                .map((s) => s.trim())
                .join(",") !== columns.join(",")
        )
            fail("Expected a MODENA CSV with the columns " + columns.join(", ") + ".");
        const times = new Map(frames.map((f) => [f.step, f.time]));
        for (let i = 1; i < a.length; ++i) {
            if (!a[i].trim()) continue;
            if (rows.length >= 150000)
                fail("The CSV exceeds 150,000 samples. Open a shorter segment.");
            const v = a[i].split(",").map((s) => s.trim());
            const where = "CSV, line " + (i + 1);
            if (v.length !== columns.length) fail(where + " requires eight columns.");
            const r = { step: integer(v[0], where + ", step") };
            for (let k = 1; k < columns.length; ++k)
                r[columns[k]] = number(v[k], where + ", " + columns[k]);
            checkOrder(r, rows.at(-1), "The CSV");
            const t = times.get(r.step);
            // MODENA prints times to six decimals in both files.
            if (t != null && Math.abs(t - r.time) > 5.001e-7)
                fail(
                    "The time at step " +
                        r.step +
                        " differs between XYZ and CSV. Make sure both files are from the same run.",
                );
            rows.push(r);
        }
        if (!partial && !rows.length) fail("The CSV contains only a header.");
        return rows;
    }

    function parse(xyzText, csvText = "", partial = false) {
        const a = lines(xyzText, partial);
        const frames = [],
            symbols = [],
            samples = [],
            types = [];
        let cursor = 0,
            indexed = false;
        while (cursor < a.length) {
            const first = a[cursor++].trim();
            if (!first) continue;
            const where = "XYZ, frame " + (frames.length + 1);
            const n = integer(first, where + ", particle count");
            if (n < 1 || n > 5000) fail(where + " requires between 1 and 5,000 particles.");
            if (cursor + n >= a.length) {
                if (partial) break;
                fail(where + " is incomplete. Check the comment and coordinate rows.");
            }
            if (frames.length && n !== symbols.length)
                fail(where + " has a different particle count.");
            if (frames.length >= 100000)
                fail("The XYZ exceeds 100,000 frames. Open a shorter segment.");
            if ((frames.length + 1) * n > 1000000)
                fail("The XYZ exceeds one million particle positions. Open a shorter segment.");

            const meta = Object.create(null);
            for (const match of a[cursor++].matchAll(
                /(?:^|\s)(step|time|E|T|Properties)=([^\s]*)/g,
            )) {
                if (match[1] in meta) fail(where + " has a duplicate field in the comment.");
                meta[match[1]] = match[2];
            }
            if (meta.Properties !== undefined && meta.Properties !== typed)
                fail(
                    where +
                        " uses an unknown Properties schema. Export a plain XYZ or a MODENA typed XYZ file.",
                );
            const synthetic = meta.step === undefined;
            if (frames.length && synthetic !== indexed)
                fail(
                    where +
                        " has an inconsistent step field. Either include step in all frames or omit it from all frames.",
                );
            indexed = synthetic;
            if (indexed && csvText)
                fail("To load the CSV, include a step field in every XYZ comment.");
            const step = indexed ? frames.length : integer(meta.step, where + ", step");
            const time = meta.time === undefined ? null : number(meta.time, where + ", time");
            const frame = { step, time, p: [] };
            checkOrder(frame, frames.at(-1), "The XYZ");
            if (!csvText && (meta.E !== undefined || meta.T !== undefined)) {
                const row = { step, time };
                if (meta.E !== undefined) row.total = number(meta.E, where + ", E");
                if (meta.T !== undefined) row.temperature = number(meta.T, where + ", T");
                samples.push(row);
            }

            for (let j = 0; j < n; ++j) {
                const v = a[cursor++].trim().split(/\s+/);
                const at = "XYZ, line " + cursor;
                if (v.length < 4 || !/^[A-Za-z0-9][A-Za-z0-9_+.-]{0,31}$/.test(v[0]))
                    fail(at + " requires a symbol and x, y, z coordinates.");
                if (meta.Properties) {
                    if (v.length !== 7) fail(at + " requires seven fields in typed XYZ.");
                    const type = integer(v[4], at + ", type");
                    if (number(v[5], at + ", mass") <= 0) fail(at + " requires a positive mass.");
                    number(v[6], at + ", charge");
                    if (!frames.length) types.push(type);
                    if (type !== types[j]) fail(at + " changes the particle type.");
                } else if (types.length) fail(at + " is missing the particle type.");
                if (!frames.length) symbols.push(v[0]);
                if (v[0] !== symbols[j]) fail(at + " changes the particle order or species.");
                for (let k = 1; k <= 3; ++k) frame.p.push(number(v[k], at + ", coordinate"));
            }
            frames.push(frame);
        }
        if (!frames.length && !partial) fail("The XYZ contains no complete frames.");
        const rows = csvText && frames.length ? parseCSV(csvText, partial, frames) : samples;
        return { frames, rows, symbols, indexed };
    }

    // Validate the whole committed prefix. A restarted writer can replace the
    // earlier frames or CSV rows even if the new file is already larger.
    function isAppend(previous, next) {
        if (
            previous.indexed !== next.indexed ||
            previous.symbols.length !== next.symbols.length ||
            previous.frames.length > next.frames.length ||
            previous.rows.length > next.rows.length ||
            previous.symbols.some((s, i) => s !== next.symbols[i])
        )
            return false;
        for (let i = 0; i < previous.frames.length; i++) {
            const a = previous.frames[i],
                b = next.frames[i];
            if (a.step !== b.step || a.time !== b.time || a.p.some((v, j) => v !== b.p[j]))
                return false;
        }
        return previous.rows.every((row, i) => columns.every((k) => row[k] === next.rows[i][k]));
    }

    return { parse, isAppend };
})();
