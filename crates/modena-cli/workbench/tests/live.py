"""Test the local Rust server, event stream and UI with Python 3.10+ and Playwright.

Run from the repository root after building the CLI:
    python crates/modena-cli/workbench/tests/live.py target/release/modena

Set CHROMIUM_PATH to use a system Chromium. The builder, live sessions and offline
references all use the compiled CPU engine.
"""

import argparse
import os
import re
import subprocess
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


@contextmanager
def session(binary, folder, *flags, builder=False):
    """Discover the CLI's ephemeral port and reap the listener even on assertion failure."""
    log = folder / "server.log"
    source = ["--no-open"] if builder else ["-i", "input.toml"]
    with log.open("wb") as output:
        process = subprocess.Popen(
            [binary, "workbench", *source, *flags], cwd=folder, stdout=output
        )
        try:
            deadline = time.monotonic() + 20
            while time.monotonic() < deadline:
                if process.poll() is not None:
                    raise RuntimeError(f"Workbench exited with status {process.returncode}")
                match = re.search(rb"http://127\.0\.0\.1:\d+/[\w/-]+/", log.read_bytes())
                if match:
                    yield match.group().decode()
                    return
                time.sleep(0.05)
            raise TimeoutError("Workbench did not print its local URL")
        finally:
            if process.poll() is None:
                process.terminate()
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()


def open_session(page, url):
    with page.expect_response(lambda r: r.url == url + "events") as event:
        page.goto(url)
    response = event.value
    assert response.ok and response.headers["content-type"].startswith("text/event-stream")
    expect(page.locator("#simulation")).to_be_visible()
    expect(page.locator("#runState")).to_have_text("Ready")
    expect(page.locator("#runTarget")).to_have_text("200")
    expect(page.locator("#runStep")).to_have_text("0")
    expect(page.locator("#runToggle")).to_be_enabled()
    assert page.evaluate("[D.frames.length, D.rows.length]") == [1, 1]


def samples(page):
    return page.evaluate("({frames: D.frames, rows: D.rows, native: D.native})")


def complete(page):
    page.select_option("#runRate", "10")
    expect(page.locator("#runRate")).to_have_value("10")
    page.click("#runToggle")
    expect(page.locator("#runState")).to_have_text("Running")
    expect(page.locator("#runStep")).to_have_text(re.compile(r"^[1-9]\d+$"))
    page.click("#runToggle")
    expect(page.locator("#runState")).to_have_text("Paused")
    paused = int(page.inner_text("#runStep"))
    assert 10 <= paused < 199
    page.click("#runStepOnce")
    step = paused + 1
    expect(page.locator("#runStep")).to_have_text(str(step))
    expect(page.locator("#runState")).to_have_text("Paused")
    before = samples(page)
    assert [f["step"] for f in before["frames"]] == list(range(0, step + 1, 2))
    assert [r["step"] for r in before["rows"]] == list(range(0, step + 1, 5))

    # A new stream replays the same recorded history without advancing the solver.
    page.reload()
    expect(page.locator("#runState")).to_have_text("Paused")
    expect(page.locator("#runStep")).to_have_text(str(step))
    assert samples(page) == before
    expect(page.locator("#scrub")).to_be_enabled()
    page.press("#scrub", "Home")
    expect(page.locator("#runFollow")).to_have_attribute("aria-pressed", "false")
    expect(page.locator("#step")).to_have_text("Step 0")
    page.click("#runFollow")
    expect(page.locator("#step")).to_have_text(f"Step {step // 2 * 2}")
    expect(page.locator("#runStep")).to_have_text(str(step))
    page.select_option("#runRate", "0")
    page.click("#runToggle")
    expect(page.locator("#runState")).to_have_text("Completed", timeout=30000)
    expect(page.locator("#runStep")).to_have_text("200")
    expect(page.locator("#step")).to_have_text("Step 200")
    expect(page.locator("#counter")).to_have_text("101 / 101")
    expect(page.locator("#sample")).to_contain_text("41 samples")
    # A fresh connection after completion needs multiple packets to catch up.
    page.reload()
    expect(page.locator("#runState")).to_have_text("Completed")
    expect(page.locator("#counter")).to_have_text("101 / 101")
    expect(page.locator("#sample")).to_contain_text("41 samples")


def stop_early(page):
    # Step 1 has a preview but no scheduled frame or thermodynamic sample.
    original = page.inner_text("#coords")
    page.click("#runStepOnce")
    expect(page.locator("#runState")).to_have_text("Paused")
    expect(page.locator("#runStep")).to_have_text("1")
    expect(page.locator("#runPreview")).to_be_visible()
    expect(page.locator("#coords")).not_to_have_text(original)
    expect(page.locator("#step")).to_have_text("Step 0")
    page.click("#runStop")
    expect(page.locator("#runState")).to_have_text("Stopped")
    expect(page.locator("#runStep")).to_have_text("1")
    assert page.evaluate("[D.frames.length, D.rows.length]") == [1, 1]


def check_run(page, binary, folder, exercise, *flags):
    report = folder / f"{exercise.__name__}.html"
    with session(binary, folder, *flags) as url:
        open_session(page, url)
        exercise(page)
        expect(page.locator("#runToggle")).to_be_disabled()
        expect(page.locator("#runStepOnce")).to_be_disabled()
        expect(page.locator("#runStop")).to_be_disabled()
        live = samples(page)
        with page.expect_download() as download:
            page.click("#runReport")
        download.value.save_as(report)
        assert url.rstrip("/").rsplit("/", 1)[1] not in report.read_text(encoding="utf-8")

    # Reports must remain usable after closing the server.
    page.goto(report.as_uri())
    expect(page.locator("#simulation")).to_be_hidden()
    expect(page.locator("#source")).to_have_text("Engine")
    assert samples(page) == live
    end = live["native"]["end_step"]
    assert end == (200 if exercise is complete else 1)
    assert live["native"]["conservation"]["diagnostics"]["samples"] == end + 1
    return live


def check_builder(page, binary, folder):
    # Start in an empty directory. No input file or second Start click is needed.
    desktop = page.viewport_size
    with session(binary, folder, builder=True) as url:
        page.goto(url)
        expect(page.locator("#preset")).to_have_value("argon")
        expect(page.locator("#atoms")).to_have_text("256")
        expect(page.locator("#frames")).to_have_text("451")
        expect(page.locator("#thermostat")).to_be_hidden()
        assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth")
        page.fill("input[name=cells]", "2")
        page.click("#run")
        expect(page.locator("#issue")).to_contain_text("half the box")
        expect(page.locator("input[name=cutoff]")).to_have_attribute("aria-invalid", "true")
        assert page.url == url

        page.select_option("#preset", "thermostat")
        expect(page.locator("select[name=ensemble]")).to_have_value("nvt")
        expect(page.locator("#thermostat")).to_be_visible()
        for key, value in (
            ("cells", "3"), ("seed", "17"), ("target_temperature", "1.2"),
            ("gamma", "0.75"), ("steps", "50"), ("trajectory_every", "5"),
        ):
            page.fill(f"input[name={key}]", value)
        expect(page.locator("#atoms")).to_have_text("108")
        expect(page.locator("#frames")).to_have_text("11")
        with page.expect_download() as download:
            page.click("#download")
        download.value.save_as(folder / "settings.toml")
        page.click("#run")
        expect(page.locator("#runState")).to_have_text("Completed", timeout=30000)
        expect(page.locator("#runStep")).to_have_text("50")
        live = samples(page)
        assert live["native"]["ensemble"] == "nvt" and live["native"]["seed"] == "17"
        assert [f["step"] for f in live["frames"]] == list(range(0, 51, 5))
        assert [r["step"] for r in live["rows"]] == list(range(0, 51, 2))
        first_run = page.url

        page.click("#runNew")
        expect(page.locator("#return")).to_be_visible()
        expect(page.locator("input[name=gamma]")).to_have_value("0.75")
        page.set_viewport_size({"width": 390, "height": 844})
        page.select_option("#preset", "quick")
        expect(page.locator("#thermostat")).to_be_hidden()
        assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth")
        page.click("#run")
        expect(page.locator("#runState")).to_have_text("Completed", timeout=30000)
        assert page.url != first_run
        assert page.evaluate("D.native.ensemble") == "nve"
        page.set_viewport_size(desktop)

    # Reproduce the stochastic trajectory exactly from the downloaded settings.
    subprocess.run(
        [binary, "workbench", "-i", "settings.toml", "-o", "replay.html"], cwd=folder, check=True
    )
    page.goto((folder / "replay.html").as_uri())
    assert samples(page) == live


def verify(page, binary, folder):
    check_builder(page, binary, folder)
    deck = Path("examples/argon_nve.toml").read_text(encoding="utf-8")
    for key, value in (("steps", 200), ("trajectory_every", 2), ("log_every", 5)):
        deck, count = re.subn(rf"(?m)^{key}\s*=\s*\d+", f"{key} = {value}", deck)
        assert count == 1
    (folder / "input.toml").write_text(deck, encoding="utf-8")
    finished = check_run(page, binary, folder, complete)
    check_run(page, binary, folder, stop_early, "--live")
    subprocess.run(
        [binary, "workbench", "-i", "input.toml", "-o", "offline.html"], cwd=folder, check=True
    )
    page.goto((folder / "offline.html").as_uri())
    assert samples(page) == finished
    assert not list(folder.glob("*.xyz")) and not list(folder.glob("*.csv"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="Path to the compiled modena CLI")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp, sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=os.getenv("CHROMIUM_PATH"))
        try:
            page = browser.new_page(viewport={"width": 1440, "height": 900})
            errors = []
            page.on("pageerror", lambda e: errors.append(e.stack))
            page.set_default_timeout(10000)
            verify(page, args.binary.resolve(), Path(tmp).resolve())
            assert not errors, errors
            print("OK browser setup, TOML replay, streaming, solver controls and offline parity")
        finally:
            browser.close()


if __name__ == "__main__":
    main()
