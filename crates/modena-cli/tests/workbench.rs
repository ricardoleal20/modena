//! Exercise the packaged CLI and the data contract consumed by the browser.
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::{json, Value};

const DECK: &str = r#"
[structure]
type = "fcc"
lattice_constant = 4.0
replicas = [2, 2, 2]
element = "Ar"
mass = 3.0
[model]
type = "lennard_jones"
sigma = 2.0
epsilon = 0.6
cutoff = 3.5
[integrator]
type = "velocity_verlet"
dt = 0.001
[run]
steps = 5
trajectory_every = 2
log_every = 3
trajectory_file = "out.xyz"
log_file = "out.csv"
pressure_jsonl = "pressure.jsonl"
restart_file = "state.chk"
"#;

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "modena-workbench-{}-{}",
            std::process::id(),
            std::thread::current().name().unwrap()
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn invoke(&self, input: &str, command: &str) -> Output {
        fs::write(self.0.join("input.toml"), input).unwrap();
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_modena"));
        cmd.current_dir(&self.0).args([command, "-i", "input.toml"]);
        if command == "workbench" {
            cmd.args(["-o", "run.html"]);
        }
        cmd.output().unwrap()
    }

    fn report(&self, input: &str) -> Value {
        let output = self.invoke(input, "workbench");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let page = fs::read_to_string(self.0.join("run.html")).unwrap();
        assert!(!page.contains("<script src="));
        assert!(page.contains("function runDetails("));
        assert!(page.contains("function icon("));
        assert!(!page.contains("<script>alert(1)</script>"));
        let json = page
            .split_once(r#"<script type="application/json" id="modena-data">"#)
            .unwrap()
            .1
            .split_once("</script>")
            .unwrap()
            .0;
        serde_json::from_str(json).unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn steps(rows: &Value) -> Vec<u64> {
    rows.as_array()
        .unwrap()
        .iter()
        .map(|row| row["step"].as_u64().unwrap())
        .collect()
}

#[test]
fn independent_strides_do_not_touch_outputs_or_overwrite_reports() {
    let case = Case::new();
    let files = ["out.xyz", "out.csv", "state.chk", "pressure.jsonl"];
    for file in files {
        fs::write(case.0.join(file), "sentinel").unwrap();
    }
    let d = case.report(&format!("{DECK}seed = 9007199254740993\n"));
    assert_eq!(steps(&d["frames"]), [0, 2, 4]);
    assert_eq!(steps(&d["rows"]), [0, 3]);
    assert_eq!(d["native"]["conservation"]["diagnostics"]["samples"], 6);
    assert_eq!(d["native"]["seed"], "9007199254740993");
    assert_eq!(d["native"]["end_step"], 5);
    assert_eq!(d["L"], 8.0);
    assert_eq!(d["units"], "reduced");
    assert_eq!(d["symbols"], json!(vec!["Ar"; 32]));
    assert_eq!(d["frames"][0]["p"].as_array().unwrap().len(), 96);
    let before = fs::read(case.0.join("run.html")).unwrap();
    assert!(!case.invoke(DECK, "workbench").status.success());
    assert_eq!(before, fs::read(case.0.join("run.html")).unwrap());
    for file in files {
        assert_eq!(fs::read(case.0.join(file)).unwrap(), b"sentinel");
    }
}

#[test]
fn real_units_apply_to_initial_and_later_frames() {
    let case = Case::new();
    let d = case.report(&format!(
        "units = \"real\"\n{DECK}initial_temperature = 100.0\n"
    ));
    assert_eq!(d["units"], "real");
    assert_eq!(d["L"], 8.0);
    assert_eq!(d["frames"][0]["p"][3], 2.0);
    assert!((d["frames"][1]["p"][3].as_f64().unwrap() - 2.0).abs() < 0.1);
    assert!((d["frames"][1]["time"].as_f64().unwrap() - 0.002).abs() < 1e-10);
    assert!((d["rows"][0]["temperature"].as_f64().unwrap() - 100.0).abs() < 1e-8);
}

#[test]
fn resumed_segment_preserves_global_steps_and_non_cubic_geometry() {
    let case = Case::new();
    let input = DECK.replace("[2, 2, 2]", "[2, 2, 3]");
    let out = case.invoke(&input, "run");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let data = case.report(&input.replace("restart_file", "restore_file"));
    assert!(data["L"].is_null());
    assert_eq!(steps(&data["frames"]), [5, 6, 8, 10]);
    assert_eq!(steps(&data["rows"]), [5, 6, 9]);
    assert_eq!(data["frames"][0]["time"], 0.005);
    assert_eq!(data["rows"][0]["time"], data["frames"][0]["time"]);
}

#[test]
fn strings_cannot_escape_the_data_block() {
    let case = Case::new();
    let label = "</script><script>alert(1)</script>";
    let d = case.report(&DECK.replace("Ar", label));
    assert_eq!(d["symbols"][0], label);
}

#[test]
fn oversized_requests_fail_before_integration() {
    let case = Case::new();
    let out = case.invoke(&DECK.replace("steps = 5", "steps = 100000"), "workbench");
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("trajectory_every"));
    assert!(!case.0.join("run.html").exists());
}
