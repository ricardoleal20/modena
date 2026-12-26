use serde_json::Value;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

const SWEEP: &str = include_str!("../../../examples/art_mts/f64.toml");
const BINDING: &str = include_str!("../../../examples/art_mts/binding.toml");
const EXHAUSTED: &str = include_str!("../../../examples/art_mts/exhausted.toml");
const FIXED: &str = include_str!("../../../examples/art_mts/fixed.toml");

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let p = std::env::temp_dir().join(format!(
            "modena_art_mts_{}_{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&p).unwrap();
        Self(p)
    }

    fn invoke(&self, contents: &str, trace: Option<&str>) -> Output {
        self.invoke_with(contents, trace, &[])
    }

    fn invoke_with(&self, contents: &str, trace: Option<&str>, flags: &[&str]) -> Output {
        fs::write(self.0.join("case.toml"), contents).unwrap();
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_modena"));
        cmd.current_dir(&self.0)
            .args(["art-mts", "-i", "case.toml"])
            .args(flags);
        if let Some(path) = trace {
            cmd.args(["--trace", path]);
        }
        cmd.output().unwrap()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn summary(o: &Output, success: bool) -> Value {
    assert_eq!(
        o.status.success(),
        success,
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    serde_json::from_slice(&o.stdout).unwrap()
}

#[test]
fn reuse_is_scoped_to_art_mts_alongside_workbench() {
    for command in ["art-mts", "workbench", "run"] {
        let output = Command::new(env!("CARGO_BIN_EXE_modena"))
            .args([command, "--help"])
            .output()
            .unwrap();
        assert!(output.status.success(), "{command} --help failed");
        let help = String::from_utf8(output.stdout).unwrap();
        assert_eq!(help.contains("--reuse"), command == "art-mts", "{help}");
    }
}

#[test]
fn adaptive_trace_covers_exact_horizon_with_local_bounds() {
    let d = Scratch::new();
    let s = summary(&d.invoke(SWEEP, Some("trace.csv")), true);
    assert_eq!(s["status"], "completed");
    assert_eq!(s["method"], "art_mts_estimate");
    assert_eq!(s["bound_check"], "experimental_interval");
    assert_eq!(s["reached_ticks"], 2048);
    let trace = fs::read_to_string(d.0.join("trace.csv")).unwrap();
    let mut tick = 0_u64;
    let mut steps = 0_u64;
    let mut inner = 0_u64;
    let factor = s["propagation_factor"].as_f64().unwrap();
    for line in trace.lines().skip(1) {
        let cells: Vec<_> = line.split(',').collect();
        assert_eq!(cells.len(), 13);
        let h = cells[3].parse::<u64>().unwrap();
        assert!(h > 0);
        tick += h;
        steps += 1;
        inner += cells[4].parse::<u64>().unwrap();
        assert_eq!(tick, cells[2].parse::<u64>().unwrap());
        let fraction = h as f64 / 2048.;
        assert!(cells[9].parse::<f64>().unwrap() <= fraction / (256. * factor));
        assert!(cells[10].parse::<f64>().unwrap() <= fraction / 4.);
    }
    assert_eq!(tick, 2048);
    assert_eq!(s["accepted"], steps);
    assert_eq!(s["inner_steps"], inner);
    assert_eq!(
        s["proposals"].as_u64().unwrap(),
        steps + s["rejected"].as_u64().unwrap()
    );
    let last = trace.lines().last().unwrap().split(',').collect::<Vec<_>>();
    assert_eq!(s["last"]["q"][0], last[5].parse::<f64>().unwrap());
    assert_eq!(s["last"]["p"][1], last[8].parse::<f64>().unwrap());
}

#[test]
fn energy_binding_example_rejects_and_completes() {
    let d = Scratch::new();
    let s = summary(&d.invoke(BINDING, None), true);
    assert_eq!(s["status"], "completed");
    assert!(s["rejected"].as_u64().unwrap() > 0);
    assert!(s["max_abs_energy_drift"].as_f64().unwrap() <= 1e-4);
}

#[test]
fn incomplete_run_preserves_prefix_and_fails_exit_status() {
    let d = Scratch::new();
    let s = summary(&d.invoke(EXHAUSTED, Some("empty.csv")), false);
    assert_eq!(s["status"], "exhausted");
    assert_eq!(s["reached_ticks"], 0);
    assert_eq!(s["initial"], s["last"]);
    assert_eq!(
        fs::read_to_string(d.0.join("empty.csv"))
            .unwrap()
            .lines()
            .count(),
        1
    );
    let limited = FIXED.replace("max_steps = 256", "max_steps = 1");
    let s = summary(&d.invoke(&limited, None), false);
    assert_eq!(s["status"], "limit");
    assert_eq!(s["reached_ticks"], 16);
    assert_eq!(s["accepted"], 1);
}

#[test]
fn fixed_uses_native_vv_or_impulse_and_labels_raw_checks() {
    let d = Scratch::new();
    let s = summary(&d.invoke(FIXED, None), true);
    assert_eq!(s["method"], "mts_cert");
    let vv = FIXED
        .replace("inner = 16", "inner = 1")
        .replace("ticks = 16\n", "ticks = 2\n")
        .replace("certified = true", "certified = false")
        .replace("max_steps = 256", "max_steps = 1024");
    let raw = summary(&d.invoke(&vv, Some("vv.csv")), true);
    assert_eq!(raw["method"], "vv_raw");
    assert_eq!(raw["bound_check"], "none");
    assert_eq!(raw["certificates"], 0);
    assert!(raw["propagation_factor"].is_null());
    for row in fs::read_to_string(d.0.join("vv.csv"))
        .unwrap()
        .lines()
        .skip(1)
    {
        let fields = row.split(',').collect::<Vec<_>>();
        assert_eq!(fields.len(), 13);
        assert_eq!(&fields[9..11], ["", ""]);
    }
}

#[test]
fn complete_cost_table_and_explicit_exhaustive_search() {
    let d = Scratch::new();
    let input = SWEEP
        .replace("64.0]", "4.0]")
        .replace("estimate", "exhaustive")
        + "costs = [[1, 150], [2, 100], [4, 160], [8, 180], [16, 200]]\n";
    let s = summary(&d.invoke(&input, Some("costs.csv")), true);
    assert_eq!(s["method"], "art_mts_exhaustive");
    assert_eq!(s["search"]["costs"][1][1], 100);
    let csv = fs::read_to_string(d.0.join("costs.csv")).unwrap();
    assert_eq!(csv.lines().nth(1).unwrap().split(',').nth(4), Some("2"));
}

#[test]
fn invalid_inputs_fail_before_trace_or_summary() {
    let d = Scratch::new();
    for input in [
        SWEEP.to_string() + "typo = 3\n",
        SWEEP.to_string() + "costs = [[1,10]]\n",
        SWEEP.replace("gamma = 0.5", "gamma = nan"),
        SWEEP.replace("energy = 0.25", "energy = -1.0"),
        SWEEP.replace("estimate", "typo"),
        SWEEP.replace("[1, 2, 4, 8, 16]", "[1, 2, 2]"),
        SWEEP.replace("[1, 2, 4, 8, 16]", "[1, 3]"),
        FIXED.to_string() + "screen = \"interval\"\n",
        " ".repeat(65537),
    ] {
        let o = d.invoke(&input, Some("trace.csv"));
        assert!(!o.status.success(), "unexpected success: {input}");
        assert!(o.stdout.is_empty());
        assert!(!d.0.join("trace.csv").exists());
    }
}

#[test]
fn trace_path_never_overwrites_input_or_existing_files() {
    let d = Scratch::new();
    fs::write(d.0.join("sentinel.csv"), "keep").unwrap();
    for name in ["case.toml", "sentinel.csv"] {
        let o = d.invoke(EXHAUSTED, Some(name));
        assert!(!o.status.success());
        assert!(o.stdout.is_empty());
        assert!(String::from_utf8_lossy(&o.stderr).contains("cannot create new trace"));
    }
    assert_eq!(
        fs::read_to_string(d.0.join("case.toml")).unwrap(),
        EXHAUSTED
    );
    assert_eq!(
        fs::read_to_string(d.0.join("sentinel.csv")).unwrap(),
        "keep"
    );
}

#[test]
fn profiling_keeps_original_input_and_decisions() {
    let d = Scratch::new();
    let input = BINDING.replace("q = [0.5, 0.25]", "q = [0.1, 0.25]");
    let plain = summary(&d.invoke(&input, None), true);
    assert_eq!(plain["initial"]["q"][0], 0.1);
    assert_eq!(plain["invalid_bounds"], 0);
    assert!(plain["phases_ns"].is_null());
    let out = d.invoke_with(&input, None, &["--profile"]);
    let mut profiled = summary(&out, true);
    for key in ["screen", "certificate", "trial", "transaction"] {
        assert!(profiled["phases_ns"][key].is_u64());
    }
    profiled["phases_ns"] = Value::Null;
    assert_eq!(profiled, plain);
}

#[test]
fn original_sweep_is_unchanged_unless_enabled() {
    let d = Scratch::new();
    let plain = summary(&d.invoke(SWEEP, Some("plain.csv")), true);
    let disabled = format!("{SWEEP}\nreuse = false\n");
    assert_eq!(plain, summary(&d.invoke(&disabled, Some("off.csv")), true));
    assert_eq!(
        fs::read(d.0.join("plain.csv")).unwrap(),
        fs::read(d.0.join("off.csv")).unwrap()
    );
    assert_eq!(plain["accepted"], 128);
    assert_eq!(plain["inner_steps"], 1376);
    assert_eq!(plain["examined"], 3569);
    for key in ["reuse", "global_screen", "pretrial_energy"] {
        assert_eq!(plain[key], false, "{key}");
    }
    for key in [
        "reuse_attempts",
        "reuse_hits",
        "global_durations",
        "pretrial_checks",
        "pretrial_reject",
    ] {
        assert_eq!(plain[key], 0, "{key}");
    }
}

#[test]
fn reuse_from_cli_or_toml_rechecks_the_previous_pair_and_falls_back() {
    let d = Scratch::new();
    let enabled = format!("{SWEEP}\nreuse = true\n");
    let via_toml = summary(&d.invoke(&enabled, Some("toml.csv")), true);
    let mut via_cli = summary(&d.invoke_with(SWEEP, Some("cli.csv"), &["--reuse"]), true);
    assert_eq!(
        fs::read(d.0.join("toml.csv")).unwrap(),
        fs::read(d.0.join("cli.csv")).unwrap()
    );
    for key in ["reuse", "global_screen", "pretrial_energy"] {
        assert_eq!(via_cli[key], true, "{key}");
    }
    let hits = via_cli["reuse_hits"].as_u64().unwrap();
    let attempts = via_cli["reuse_attempts"].as_u64().unwrap();
    assert!(0 < hits && hits < attempts);
    assert!(via_cli["global_durations"].as_u64().unwrap() > 0);
    assert_eq!(via_cli["reached_ticks"], 2048);
    assert!(via_cli["certificates"].as_u64().unwrap() >= via_cli["accepted"].as_u64().unwrap());
    // The nested search object reflects the input file, independent of flags.
    assert_eq!(via_cli["search"]["reuse"], false);
    via_cli["search"]["reuse"] = Value::Bool(true);
    assert_eq!(via_cli, via_toml);
}

#[test]
fn filters_alone_preserve_the_accepted_trace() {
    let d = Scratch::new();
    let input = BINDING.replace("estimate", "interval");
    let plain = summary(&d.invoke(&input, Some("plain.csv")), true);
    let filtered = summary(
        &d.invoke_with(&input, Some("filtered.csv"), &["--validated-filters"]),
        true,
    );
    assert_eq!(filtered["reuse"], false);
    assert_eq!(filtered["reuse_attempts"], 0);
    assert_eq!(filtered["global_screen"], true);
    assert_eq!(filtered["pretrial_energy"], true);
    let exclusions = filtered["pretrial_reject"].as_u64().unwrap();
    assert!(exclusions > 0 && exclusions <= filtered["pretrial_checks"].as_u64().unwrap());
    assert_eq!(
        filtered["proposals"].as_u64().unwrap() + exclusions,
        plain["proposals"].as_u64().unwrap()
    );
    assert_eq!(filtered["last"], plain["last"]);
    assert_eq!(
        fs::read(d.0.join("plain.csv")).unwrap(),
        fs::read(d.0.join("filtered.csv")).unwrap()
    );
}

#[test]
fn filters_and_reuse_require_non_exhaustive_adaptive_search() {
    let d = Scratch::new();
    let exhaustive = SWEEP.replace("estimate", "exhaustive");
    for input in [FIXED, &exhaustive] {
        for flag in ["--reuse", "--validated-filters"] {
            let out = d.invoke_with(input, Some("trace.csv"), &[flag]);
            assert!(!out.status.success());
            assert!(out.stdout.is_empty());
        }
        let out = d.invoke(&format!("{input}\nreuse = true\n"), Some("trace.csv"));
        assert!(!out.status.success());
        assert!(out.stdout.is_empty());
    }
    assert!(!d.0.join("trace.csv").exists());
}
