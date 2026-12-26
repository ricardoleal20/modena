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
            std::thread::current().name().unwrap().replace(':', "-")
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
// Exercise real HTTP and SSE without a browser or external dependencies.
mod live {
    use super::{Case, Value, DECK};
    use std::io::{BufRead, BufReader, Read, Write};
    use std::net::TcpStream;
    use std::process::{Child, Command, Stdio};
    use std::sync::mpsc;
    use std::time::Duration;

    struct Process(Child);
    impl Drop for Process {
        fn drop(&mut self) {
            let _ = self.0.kill();
            let _ = self.0.wait();
        }
    }

    struct Client {
        _process: Process,
        host: String,
        path: String,
    }

    impl Client {
        fn open(case: &Case) -> Self {
            std::fs::write(case.0.join("input.toml"), DECK).unwrap();
            Self::launch(case, &["-i", "input.toml", "--port", "0"])
        }

        fn launch(case: &Case, flags: &[&str]) -> Self {
            let mut process = Process(
                Command::new(env!("CARGO_BIN_EXE_modena"))
                    .current_dir(&case.0)
                    .arg("workbench")
                    .args(flags)
                    .env("PATH", &case.0)
                    .stdout(Stdio::piped())
                    .spawn()
                    .unwrap(),
            );
            let stdout = process.0.stdout.take().unwrap();
            let (tx, rx) = mpsc::channel();
            std::thread::spawn(move || {
                for line in BufReader::new(stdout).lines().map_while(Result::ok) {
                    if let Some(address) = line.strip_prefix("http://127.0.0.1:") {
                        let _ = tx.send(address.to_owned());
                    }
                }
            });
            let address = rx.recv_timeout(Duration::from_secs(10)).unwrap();
            let (port, path) = address.split_once('/').unwrap();
            assert!(path.ends_with('/') && path.len() > 32);
            Self {
                _process: process,
                host: format!("127.0.0.1:{port}"),
                path: format!("/{path}"),
            }
        }

        fn exchange(&self, request: &str, expected: u16) -> String {
            self.request(&format!("{request}\r\n"), expected)
        }

        fn request(&self, request: &str, expected: u16) -> String {
            let mut socket = TcpStream::connect(&self.host).unwrap();
            socket
                .set_read_timeout(Some(Duration::from_secs(5)))
                .unwrap();
            socket.write_all(request.as_bytes()).unwrap();
            let mut response = String::new();
            socket.read_to_string(&mut response).unwrap();
            let status = response.lines().next().unwrap();
            assert!(
                status.starts_with(&format!("HTTP/1.1 {expected} ")),
                "received {status}"
            );
            response
        }

        fn get(&self, route: &str, extra: &str, status: u16) -> String {
            self.exchange(
                &format!(
                    "GET {}{route} HTTP/1.1\r\nHost: {}\r\n{extra}",
                    self.path, self.host
                ),
                status,
            )
        }

        fn submit(&self, route: &str, body: &str, expected: u16) -> String {
            let request = format!(
                "POST {}{route} HTTP/1.1\r\nHost: {}\r\nOrigin: http://{}\r\nX-Modena-Workbench: 1\r\nContent-Type: application/json\r\nContent-Length: {}\r\n\r\n{body}",
                self.path, self.host, self.host, body.len()
            );
            self.request(&request, expected)
        }

        fn command(&self, command: &str, status: u16) {
            self.exchange(&format!("POST {}control/{command} HTTP/1.1\r\nHost: {}\r\nOrigin: http://{}\r\nX-Modena-Workbench: 1\r\n",self.path,self.host,self.host), status);
        }
    }

    #[test]
    fn private_origin_and_transitions_are_checked_before_simulation() {
        let case = Case::new();
        let c = Client::open(&case);
        assert!(c.get("", "", 200).contains("connect-src 'self'"));
        c.exchange(&format!("GET / HTTP/1.1\r\nHost: {}\r\n", c.host), 404);
        c.exchange(
            &format!("GET {} HTTP/1.1\r\nHost: local.invalid\r\n", c.path),
            403,
        );
        c.get("report", "", 409);
        c.get("events", "Last-Event-ID: 300:1\r\n", 400);
        c.get("control/start", "", 404);
        for origin in ["http://other.invalid", "null"] {
            c.exchange(&format!("POST {}control/start HTTP/1.1\r\nHost: {}\r\nOrigin: {origin}\r\nX-Modena-Workbench: 1\r\n",c.path,c.host),403);
        }
        c.exchange(
            &format!(
                "POST {}control/start HTTP/1.1\r\nHost: {}\r\nOrigin: http://{}\r\n",
                c.path, c.host, c.host
            ),
            403,
        );
        c.command("resume", 409);
        c.command("rate/1", 409);
        c.command("stop", 204);
        let response = c.get("events", "", 200);
        let last = response
            .lines()
            .filter_map(|l| l.strip_prefix("data: "))
            .next_back()
            .unwrap();
        let state: Value = serde_json::from_str(last).unwrap();
        assert_eq!(state["state"], "stopped");
        assert_eq!(state["step"], 0);
        c.command("start", 409);
        let report = c.get("report", "", 200);
        assert!(!report.contains(&c.path));
        assert!(!report.contains("new EventSource("));
        assert!(!report.contains("connect-src 'self'"));
    }

    #[test]
    fn reconnect_returns_only_records_after_the_acknowledged_cursor() {
        let case = Case::new();
        let c = Client::open(&case);
        c.command("rate/0", 204);
        c.command("start", 204);
        let response = c.get("events", "", 200);
        assert!(response.contains("Content-Type: text/event-stream"));
        assert!(response.contains("id: 3:2\n"));
        let replay = c.get("events", "Last-Event-ID: 2:1\r\n", 200);
        let data = replay
            .lines()
            .find_map(|l| l.strip_prefix("data: "))
            .unwrap();
        let packet: Value = serde_json::from_str(data).unwrap();
        assert_eq!(packet["state"], "completed");
        assert_eq!(packet["step"], 5);
        assert_eq!(super::steps(&packet["frames"]), [4]);
        assert_eq!(super::steps(&packet["rows"]), [3]);
        assert_eq!(packet["preview"]["step"], 5);
        assert_eq!(packet["conservation"]["diagnostics"]["samples"], 6);
        assert!(!case.0.join("out.xyz").exists());
        assert!(!case.0.join("out.csv").exists());
    }

    #[test]
    #[cfg(target_os = "linux")]
    fn default_launch_opens_the_private_url_and_survives_launcher_failure() {
        use std::os::unix::fs::PermissionsExt;
        let case = Case::new();
        let opener = case.0.join("xdg-open");
        std::fs::write(&opener, "#!/bin/sh\nprintf '%s' \"$1\" > opened\nexit 1\n").unwrap();
        std::fs::set_permissions(opener, std::fs::Permissions::from_mode(0o755)).unwrap();
        let c = Client::launch(&case, &[]);
        let url = format!("http://{}{}", c.host, c.path);
        let opened = case.0.join("opened");
        for _ in 0..200 {
            if std::fs::read_to_string(&opened).ok().as_ref() == Some(&url) {
                break;
            }
            std::thread::sleep(Duration::from_millis(10));
        }
        assert_eq!(std::fs::read_to_string(opened).unwrap(), url);
        assert!(c.get("", "", 200).contains("New simulation"));
    }

    #[test]
    fn reporting_requires_input_and_never_opens_the_builder() {
        let case = Case::new();
        for args in [
            &["-o", "result.html"][..],
            &["-i", "input.toml", "-o", "result.html", "--no-open"],
        ] {
            let result = Command::new(env!("CARGO_BIN_EXE_modena"))
                .current_dir(&case.0)
                .arg("workbench")
                .args(args)
                .output()
                .unwrap();
            assert_eq!(result.status.code(), Some(2));
            assert!(!case.0.join("result.html").exists());
        }
    }

    #[test]
    fn builder_rejects_untrusted_requests_and_unsupported_fields() {
        let case = Case::new();
        let c = Client::launch(&case, &["--no-open"]);
        let post = format!("POST {}runs HTTP/1.1\r\nHost: {}\r\n", c.path, c.host);
        let origin = format!("Origin: http://{}\r\n", c.host);
        let header = "X-Modena-Workbench: 1\r\n";
        c.exchange(&format!("{post}{origin}"), 403);
        c.exchange(&format!("{post}{header}"), 403);
        c.exchange(&format!("{post}{header}Origin: null\r\n"), 403);
        c.exchange(
            &format!("{post}{origin}{header}Content-Type: text/plain\r\n"),
            415,
        );
        let json = format!("{post}{origin}{header}Content-Type: application/json\r\n");
        c.exchange(&format!("{json}Content-Length: 4097\r\n"), 413);
        c.exchange(&format!("{json}Transfer-Encoding: chunked\r\n"), 400);
        c.exchange(
            &format!("{json}Content-Length: 0\r\nContent-Length: 0\r\n"),
            400,
        );
        c.submit("runs", "{", 422);
        c.submit("config", r#"{"trajectory_file":"out.xyz"}"#, 422);
        assert!(c.get("current", "", 200).ends_with("{}"));
        assert_eq!(std::fs::read_dir(&case.0).unwrap().count(), 0);
    }

    #[test]
    fn one_active_simulation_and_distinct_run_urls() {
        let case = Case::new();
        let mut c = Client::launch(&case, &["--no-open"]);
        let form = serde_json::json!({
            "ensemble":"nve", "cells":3, "lattice_constant":1.6796,
            "sigma":1, "epsilon":1, "cutoff":2.5, "dt":0.005,
            "steps":10000, "initial_temperature":0.8, "seed":42,
            "trajectory_every":10, "log_every":5
        })
        .to_string();
        let download = c.submit("config", &form, 200);
        let toml = download.split_once("\r\n\r\n").unwrap().1;
        modena_core::InputConfig::from_str(toml).unwrap();
        assert!(c.get("current", "", 200).ends_with("{}"));
        assert!(c.submit("runs", &form, 201).contains("run/1/"));
        assert!(c.submit("runs", &form, 409).contains("run/1/"));
        let root = c.path.clone();
        c.path.push_str("run/1/");
        // Wait for the engine to acknowledge the automatic start.
        let mut events = TcpStream::connect(&c.host).unwrap();
        events
            .set_read_timeout(Some(Duration::from_secs(5)))
            .unwrap();
        write!(
            events,
            "GET {}events HTTP/1.1\r\nHost: {}\r\n\r\n",
            c.path, c.host
        )
        .unwrap();
        assert!(BufReader::new(events)
            .lines()
            .map_while(Result::ok)
            .any(|line| line.contains(r#""state":"running""#)));
        c.command("stop", 204);
        assert!(c.get("events", "", 200).contains(r#""state":"stopped""#));
        c.path = root;
        c.submit("runs", "{}", 422);
        c.get("run/1/report", "", 200);
        assert!(c.submit("runs", &form, 201).contains("run/2/"));
        c.get("run/1/", "", 410);
        c.get("run/1/events", "", 404);
        c.submit("run/1/control/stop", "", 404);
        assert!(c.get("current", "", 200).contains("run/2/"));
        assert_eq!(std::fs::read_dir(&case.0).unwrap().count(), 0);
    }
}
