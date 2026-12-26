"""Exercise a real MODENA report offline with Python 3.10+ and Playwright.

Run from the repository root after compiling the CLI:
    python crates/modena-cli/workbench/tests/browser.py target/release/modena

Set CHROMIUM_PATH to use a system Chromium instead of Playwright's browser.
Only the live file picker is simulated. All inputs come from the compiled engine.
"""

import argparse
import csv
import io
import itertools
import json
import math
import os
import re
import statistics
import subprocess
import tempfile
from pathlib import Path

from playwright.sync_api import expect, sync_playwright

N = 256
L = 4 * 1.6796
XYZ = "argon_nve_traj.xyz"
CSV = "argon_nve_energy.csv"


def generate(binary, folder):
    deck = Path("examples/argon_nve.toml").read_text(encoding="utf-8")
    for key, value in (("steps", 200), ("trajectory_every", 10), ("log_every", 5)):
        deck, count = re.subn(rf"(?m)^{key}\s*=\s*\d+", f"{key} = {value}", deck)
        assert count == 1, f"Expected one {key} setting in the argon example"
    (folder / "input.toml").write_text(deck, encoding="utf-8")
    subprocess.run([binary, "run", "-i", "input.toml"], cwd=folder, check=True)
    xyz = (folder / XYZ).read_text(encoding="utf-8")
    thermo = (folder / CSV).read_text(encoding="utf-8")
    subprocess.run(
        [binary, "workbench", "-i", "input.toml", "-o", "run.html"], cwd=folder, check=True
    )
    assert (folder / XYZ).read_text(encoding="utf-8") == xyz
    assert (folder / CSV).read_text(encoding="utf-8") == thermo
    return xyz, thermo


def read_xyz(text):
    lines = iter(text.splitlines())
    for count in lines:
        assert int(count) == N
        fields = dict(item.split("=", 1) for item in next(lines).split())
        coords = []
        for _ in range(N):
            species, *values = next(lines).split()
            assert species == "Ar" and len(values) == 3
            coords.extend(map(float, values))
        yield int(fields["step"]), float(fields["time"]), coords


def close(a, b):
    # The engine's text files use decimal formatting. Reports may store binary32.
    assert math.isclose(a, b, rel_tol=5e-7, abs_tol=2e-7), (a, b)


def check_data(page, frames, rows):
    got = page.evaluate("""() => ({
        symbols: D.symbols, units: D.units, L: D.L, rows: D.rows,
        frames: D.frames.map(f => [f.step, f.time, Array.from(f.p)])
    })""")
    assert got["symbols"] == ["Ar"] * N and got["units"] == "reduced"
    close(got["L"], L)
    for (step, t, p), (want, time, coords) in zip(got["frames"], frames, strict=True):
        assert step == want
        close(t, time)
        for x, y in zip(p, coords, strict=True):
            close(x, y)
    for sample, row in zip(got["rows"], rows, strict=True):
        for key, value in row.items():
            close(sample[key], float(value))


def download(page, button):
    page.click("#export")
    with page.expect_download() as event:
        page.click("#" + button)
    page.click("#close")
    return event.value.path().read_text(encoding="utf-8")


def chart_rows(page):
    return list(csv.DictReader(io.StringIO(download(page, "seriesFile"))))


def check_analysis(page, rows):
    page.click('[data-tab="analysis"]')
    page.select_option("#metric", "temperature")
    page.click("#range")
    page.fill("#from", "50")
    page.fill("#until", "150")
    page.click("#apply")
    expect(page.locator("#sample")).to_contain_text("21 samples")
    expected = rows[10:31]
    for result, row in zip(chart_rows(page), expected, strict=True):
        assert result["step"] == row["step"]
        close(float(result["temperature"]), float(row["temperature"]))
    summary = json.loads(download(page, "metaFile"))
    assert summary["engine"] == page.evaluate("D.native")
    assert summary["interval"] == [50, 150]
    stats = summary["statistics"]
    data = [float(row["temperature"]) for row in expected]
    assert stats["n"] == len(data)
    close(stats["mean"], statistics.mean(data))
    close(stats["sd"], statistics.stdev(data))
    close(stats["lo"], min(data))
    close(stats["hi"], max(data))
    page.click('[data-mode="hist"]')
    bins = chart_rows(page)
    assert len(bins) > 1 and sum(int(row["count"]) for row in bins) == len(data)
    page.click('[data-mode="table"]')
    page.click('#grid tr[data-j="75"] button')
    expect(page.locator("#step")).to_have_text("Step 70")
    expect(page.locator("#toast")).to_contain_text("no exact frame")
    page.click('[data-mode="line"]')
    page.click("#range")
    page.click("#all")
    page.click('[data-tab="scene"]')


def distance(a, b, side):
    return math.hypot(*(math.remainder(x - y, side) for x, y in zip(a, b)))


def check_structure(page, frames):
    step, time, coords = frames[7]
    page.click("#isolate")
    expect(page.locator("#isolate")).to_have_attribute("aria-pressed", "true")
    page.click("#isolate")
    page.fill("#pid", "1")
    page.press("#pid", "Tab")
    page.click("#measure")
    page.fill("#pid", str(N))
    page.press("#pid", "Tab")
    expect(page.locator("#distance")).to_contain_text("Minimum image")
    distances = chart_rows(page)
    key = f"distance_1_{N}"
    for row, (s, _, p) in zip(distances, frames, strict=True):
        assert int(row["step"]) == s
        close(float(row[key]), distance(p[:3], p[-3:], L))
    summary = json.loads(download(page, "metaFile"))
    assert summary["selected"] == [1, N] and summary["normalization"] == "minimum image"
    assert summary["step"] == step and summary["engine"]
    [(s, t, xyz)] = read_xyz(download(page, "xyzFile"))
    assert s == step
    close(t, time)
    for a, b in zip(xyz, coords, strict=True):
        close(a, b)

    # Check every shell against independent pair counts. Use the verified report
    # coordinates to avoid rounding a pair to opposite sides of a bin boundary.
    page.click("#isolate")
    page.select_option("#metric", "rdf")
    radial = chart_rows(page)
    assert len(radial) == 60
    p, side = page.evaluate("[Array.from(D.frames[fi].p), D.L]")
    positions = [p[i : i + 3] for i in range(0, len(p), 3)]
    counts = [0] * 60
    for a, b in itertools.combinations(positions, 2):
        i = int(distance(a, b, side) / (side / 120))
        if i < 60:
            counts[i] += 1
    for i, row in enumerate(radial):
        assert int(row["step_or_index"]) == step and int(row["pair_count"]) == counts[i]
        r0, r1 = i * side / 120, (i + 1) * side / 120
        close(float(row["r_min"]), r0)
        close(float(row["r_max"]), r1)
        volume = 4 * math.pi * (r1**3 - r0**3) / 3
        close(float(row["g_r"]), counts[i] * side**3 / (math.comb(N, 2) * volume))


def open_dialog(page):
    page.click("#open")
    page.select_option("#ioUnits", "reduced")
    page.fill("#ioBox", str(L))


def check_live(page, xyz, thermo):
    frames = xyz.splitlines(keepends=True)
    logs = thermo.splitlines(keepends=True)
    page.evaluate("""() => {
        window.files = {};
        window.showOpenFilePicker = async () => ['csv','xyz'].map(ext => ({
            name: 'live.' + ext,
            async getFile() { return new File([window.files[ext]], this.name); }
        }));
    }""")

    def write(n_frames, n_samples, partial=False):
        end = n_frames * (N + 2)
        pos = "".join(frames[:end + (10 if partial else 0)])
        log = "".join(logs[:1 + n_samples])
        if partial:
            log += logs[1 + n_samples][:12]
        page.evaluate("data => { window.files = data; }", {"xyz": pos, "csv": log})

    write(1, 0)
    page.evaluate("window.files.csv = ''")
    open_dialog(page)
    page.click("#live")
    expect(page.locator("#source")).to_have_text("Following")
    expect(page.locator("#metric")).to_have_value("temperature")
    expect(page.locator("#current")).to_have_text("No sample")
    write(1, 2, partial=True)
    expect(page.locator("#sample")).to_contain_text("2 samples")
    expect(page.locator("#counter")).to_have_text("1 / 1")
    write(2, 3)
    expect(page.locator("#step")).to_have_text("Step 10")
    page.click("#follow")
    expect(page.locator("#source")).to_have_text("Reviewing")
    write(21, 40)
    expect(page.locator("#counter")).to_have_text("2 / 21")
    expect(page.locator("#step")).to_have_text("Step 10")
    page.click("#follow")
    expect(page.locator("#step")).to_have_text("Step 200")
    expect(page.locator("#current")).to_have_text("No sample")
    write(21, 41)
    expect(page.locator("#sample")).to_contain_text("41 samples")
    expect(page.locator("#current")).to_contain_text("T* =")
    page.click("#disconnect")


def verify(page, folder, xyz, thermo):
    frames = list(read_xyz(xyz))
    rows = list(csv.DictReader(io.StringIO(thermo)))
    assert [f[0] for f in frames] == list(range(0, 201, 10))
    assert [int(r["step"]) for r in rows] == list(range(0, 201, 5))
    page.goto((folder / "run.html").as_uri())
    expect(page.locator("#source")).to_have_text("Engine")
    meta = page.evaluate("D.native")
    assert meta["ensemble"] == "nve" and meta["seed"] == "42"
    assert meta["start_step"] == 0 and meta["end_step"] == 200
    assert meta["log_every"] == 5 and meta["trajectory_every"] == 10
    close(meta["dt"], 0.005)
    assert page.evaluate("fi") == 0
    expect(page.locator("#counter")).to_have_text("1 / 21")
    expect(page.locator("#step")).to_have_text("Step 0")
    page.click("#provenance")
    expect(page.locator("#content")).to_contain_text("MODENA")
    expect(page.locator("#content")).to_contain_text("21 frames")
    page.click("#close")
    check_data(page, frames, rows)
    check_analysis(page, rows)
    check_structure(page, frames)
    print("OK embedded engine data, provenance, statistics, distance, RDF and exports")

    open_dialog(page)
    page.set_input_files("#xyz", folder / XYZ)
    page.set_input_files("#csv", folder / CSV)
    page.click("#readFile")
    expect(page.locator("#source")).to_have_text("File")
    check_data(page, frames, rows)
    check_live(page, xyz, thermo)
    check_data(page, frames, rows)
    page.click("#choose")
    page.click("#restore")
    expect(page.locator("#source")).to_have_text("Engine")
    assert page.evaluate("!!D.native && fi === 0")
    check_data(page, frames, rows)
    print("OK reimport, partial writes, pause, catch-up, delayed CSV and report restore")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="Path to the compiled modena CLI")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp, sync_playwright() as pw:
        folder = Path(tmp).resolve()
        xyz, thermo = generate(args.binary.resolve(), folder)
        browser = pw.chromium.launch(executable_path=os.getenv("CHROMIUM_PATH"))
        try:
            page = browser.new_page(viewport={"width": 1440, "height": 900}, offline=True)
            errors = []
            page.on("pageerror", lambda e: errors.append(e.stack))
            page.on("console", lambda msg: errors.append(msg.text) if msg.type == "error" else None)
            page.set_default_timeout(8000)
            verify(page, folder, xyz, thermo)
            assert not errors, errors
        finally:
            browser.close()


if __name__ == "__main__":
    main()
