"""Test the local Rust server, event stream and UI with Python 3.10+ and Playwright.

Run from the repository root after building the CLI:
    python crates/modena-cli/workbench/tests/live.py target/release/modena

Set CHROMIUM_PATH to use a system Chromium. The two sessions and offline reference
all use the compiled CPU engine.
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
def session(binary, folder, *flags):
    """Discover the CLI's ephemeral port and reap the listener even on assertion failure."""
    log = folder / "server.log"
    with log.open("wb") as output:
        process = subprocess.Popen(
            [binary, "workbench", "-i", "input.toml", *flags], cwd=folder, stdout=output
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


def verify(page, binary, folder):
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
            print("OK direct streaming, solver controls, replay, reports and offline parity")
        finally:
            browser.close()


if __name__ == "__main__":
    main()
