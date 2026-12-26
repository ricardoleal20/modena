//! Loopback HTTP/1.1 transport. Each connection serves one request. Only the
//! builder accepts a body, a small JSON object without paths or raw TOML.
use std::io::{Read, Write};
use std::net::{Ipv4Addr, TcpListener, TcpStream};
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::{Duration, Instant};

use super::session::Session;
use anyhow::{Context, Result};
use serde_json::{json, Value};

const HEADERS: &str = concat!(
    "Cache-Control: no-store\r\n",
    "Referrer-Policy: same-origin\r\n",
    "Cross-Origin-Resource-Policy: same-origin\r\n",
    "X-Content-Type-Options: nosniff\r\n",
    "X-Frame-Options: DENY\r\n",
    "Connection: close\r\n",
);
const HTML: &str = "Content-Type: text/html; charset=utf-8\r\n";
const MAX_BODY: usize = 4096;

struct Server {
    host: String,
    prefix: String,
    mode: Mode,
}

enum Mode {
    Input(Arc<LiveRun>),
    Builder(Mutex<Option<Arc<LiveRun>>>),
}

struct LiveRun {
    id: u64,
    session: Arc<Session>,
    download: OnceLock<String>,
}

fn open_browser(url: String) {
    // A desktop launcher can wait for the browser to close. Keep accepting
    // requests in the meantime, and never pass the private URL to a shell.
    std::thread::spawn(move || {
        #[cfg(target_os = "windows")]
        let mut opener = Command::new("rundll32.exe");
        #[cfg(target_os = "windows")]
        opener.arg("url.dll,FileProtocolHandler");
        #[cfg(target_os = "macos")]
        let mut opener = Command::new("open");
        #[cfg(not(any(target_os = "macos", target_os = "windows")))]
        let mut opener = Command::new("xdg-open");
        let result = opener
            .arg(url)
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status();
        if !result.is_ok_and(|s| s.success()) {
            eprintln!("Could not launch the default browser. Open the private URL above manually.");
        }
    });
}

pub fn serve(input: Option<&Path>, port: u16, no_open: bool) -> Result<()> {
    let mode = match input {
        Some(path) => {
            let (sim, report) = super::prepare(path)?;
            Mode::Input(Arc::new(LiveRun {
                id: 0,
                session: Session::launch(sim, report)?,
                download: OnceLock::new(),
            }))
        }
        None => Mode::Builder(Mutex::new(None)),
    };
    let listener = TcpListener::bind((Ipv4Addr::LOCALHOST, port))
        .context("could not bind the Workbench loopback listener")?;
    let host = listener.local_addr()?.to_string();
    let mut bytes = [0u8; 24];
    getrandom::fill(&mut bytes).map_err(|e| anyhow::anyhow!("session ID unavailable: {e}"))?;
    let token: String = bytes.iter().map(|byte| format!("{byte:02x}")).collect();
    let server = Arc::new(Server {
        host,
        prefix: format!("/{token}/"),
        mode,
    });
    let url = format!("http://{}{}", server.host, server.prefix);
    println!("MODENA Workbench · open this private session URL in a browser\n{url}");
    println!("Press Ctrl+C here to close the session.");
    std::io::stdout().flush()?;
    if input.is_none() && !no_open {
        open_browser(url);
    }
    for incoming in listener.incoming() {
        let mut stream = incoming?;
        // The accept loop is the sole producer. Each worker owns one reference
        // until the socket closes, including idle streams and partial requests.
        if Arc::strong_count(&server) > 16 {
            continue;
        }
        let server = Arc::clone(&server);
        std::thread::Builder::new()
            .name("modena-http".into())
            .spawn(move || {
                // Browser navigation and reconnects routinely close sockets early.
                let _ = server.handle(&mut stream);
            })?;
    }
    Ok(())
}

fn reply(socket: &mut TcpStream, status: &str, headers: &str, body: &str) -> Result<()> {
    write!(socket, "HTTP/1.1 {status}\r\n{HEADERS}{headers}")?;
    if !status.starts_with("204") {
        write!(socket, "Content-Length: {}\r\n", body.len())?;
    }
    socket.write_all(b"\r\n")?;
    socket.write_all(body.as_bytes())?;
    Ok(())
}

fn empty(socket: &mut TcpStream, status: &str) -> Result<()> {
    reply(socket, status, "", "")
}

impl Server {
    fn handle(&self, socket: &mut TcpStream) -> Result<()> {
        socket.set_write_timeout(Some(Duration::from_secs(5)))?;
        let deadline = Instant::now() + Duration::from_secs(4);
        let mut buf = [0u8; 8192];
        let mut n = 0;
        loop {
            let Some(timeout) = deadline.checked_duration_since(Instant::now()) else {
                return empty(socket, "408 Request Timeout");
            };
            socket.set_read_timeout(Some(timeout))?;
            let size = socket.read(&mut buf[n..])?;
            if size == 0 {
                return Ok(());
            }
            n += size;
            if buf[..n].windows(4).any(|end| end == b"\r\n\r\n") {
                break;
            }
            if n == buf.len() {
                return empty(socket, "431 Request Header Fields Too Large");
            }
        }
        let mut headers = [httparse::EMPTY_HEADER; 48];
        let mut req = httparse::Request::new(&mut headers);
        let Ok(httparse::Status::Complete(header_len)) = req.parse(&buf[..n]) else {
            return empty(socket, "400 Bad Request");
        };
        if req.version != Some(1) {
            return empty(socket, "400 Bad Request");
        }
        let fields = |key: &str| {
            let mut it = req
                .headers
                .iter()
                .filter(|h| h.name.eq_ignore_ascii_case(key));
            match (it.next(), it.next()) {
                (Some(h), None) => Some(std::str::from_utf8(h.value).unwrap_or("")),
                (None, None) => None,
                _ => Some(""),
            }
        };
        if fields("Transfer-Encoding").is_some() {
            return empty(socket, "400 Bad Request");
        }
        let origin = format!("http://{}", self.host);
        if fields("Host") != Some(self.host.as_str())
            || fields("Origin").is_some_and(|o| o != origin)
            || fields("Sec-Fetch-Site") == Some("cross-site")
        {
            return empty(socket, "403 Forbidden");
        }
        let length = fields("Content-Length").unwrap_or("0");
        if !length.bytes().all(|b| b.is_ascii_digit()) {
            return empty(socket, "400 Bad Request");
        }
        let Ok(length) = length.parse::<usize>() else {
            return empty(socket, "400 Bad Request");
        };
        let Some(path) = req.path.and_then(|path| path.strip_prefix(&self.prefix)) else {
            return empty(socket, "404 Not Found");
        };
        let method = req.method.unwrap_or_default();
        if method == "POST"
            && (fields("Origin") != Some(origin.as_str())
                || fields("X-Modena-Workbench") != Some("1"))
        {
            return empty(socket, "403 Forbidden");
        }
        if let Mode::Builder(current) = &self.mode {
            if method == "POST" && matches!(path, "runs" | "config") {
                if fields("Content-Type") != Some("application/json") {
                    return empty(socket, "415 Unsupported Media Type");
                }
                if length > MAX_BODY {
                    return empty(socket, "413 Content Too Large");
                }
                // The first read can contain any prefix of the body.
                let mut body = buf[header_len..n].to_vec();
                let mut chunk = [0; MAX_BODY];
                if body.len() > length {
                    return empty(socket, "400 Bad Request");
                }
                while body.len() < length {
                    let Some(timeout) = deadline.checked_duration_since(Instant::now()) else {
                        return empty(socket, "408 Request Timeout");
                    };
                    socket.set_read_timeout(Some(timeout))?;
                    let size = socket.read(&mut chunk[..length - body.len()])?;
                    if size == 0 {
                        return empty(socket, "400 Bad Request");
                    }
                    body.extend_from_slice(&chunk[..size]);
                }
                return configure(socket, current, path, &body);
            }
        }
        if length != 0 || n != header_len {
            return empty(socket, "400 Bad Request");
        }
        let (run, route) = match &self.mode {
            Mode::Input(run) => (Arc::clone(run), path),
            Mode::Builder(current) => {
                if method == "GET" && path.is_empty() {
                    return reply(socket, "200 OK", HTML, &super::setup_page());
                }
                let current = current.lock().unwrap().clone();
                if method == "GET" && path == "current" {
                    let info = current.map_or_else(
                        || json!({}),
                        |run| {
                            json!({
                                "url": run.url(), "finished": run.session.finished()
                            })
                        },
                    );
                    return json_reply(socket, "200 OK", info);
                }
                let Some(run) = current else {
                    return empty(socket, "404 Not Found");
                };
                let Some(route) = path.strip_prefix(&run.url()) else {
                    // A tab on a previous run must never operate the next one.
                    if method == "GET" && path.starts_with("run/") && path.ends_with('/') {
                        return reply(socket, "410 Gone", HTML,
                            "<!doctype html><html lang=en><title>MODENA Workbench</title><p>This run has been replaced. <a href=\"../../\">Return to Workbench</a></p></html>");
                    }
                    return empty(socket, "404 Not Found");
                };
                (run, route)
            }
        };
        run.serve(socket, method, route, fields("Last-Event-ID"))
    }
}

fn json_reply(socket: &mut TcpStream, status: &str, data: Value) -> Result<()> {
    reply(
        socket,
        status,
        "Content-Type: application/json\r\n",
        &data.to_string(),
    )
}

fn configure(
    socket: &mut TcpStream,
    current: &Mutex<Option<Arc<LiveRun>>>,
    path: &str,
    body: &[u8],
) -> Result<()> {
    let (toml, config) = match super::config::build(body) {
        Ok(pair) => pair,
        Err(e) => {
            return json_reply(
                socket,
                "422 Unprocessable Content",
                json!({"error":format!("{e:#}")}),
            )
        }
    };
    if path == "config" {
        return reply(
            socket,
            "200 OK",
            concat!(
                "Content-Type: application/toml; charset=utf-8\r\n",
                "Content-Disposition: attachment; filename=\"modena.toml\"\r\n"
            ),
            &toml,
        );
    }

    // Serialize admission and initialization. Keep the old run on validation
    // errors and release the lock before writing anything to the client.
    let (status, result) = {
        let mut slot = current.lock().unwrap();
        match slot.as_ref() {
            Some(run) if !run.session.finished() => (
                "409 Conflict",
                json!({
                    "error":"Stop the active simulation before starting another.", "url":run.url()
                }),
            ),
            previous => {
                let id = previous.map_or(1, |run| run.id + 1);
                let launch =
                    super::prepare_config(&config, Path::new("."), format!("Argon · Run {id}"))
                        .and_then(|(sim, report)| Session::launch(sim, report));
                match launch {
                    Ok(session) => {
                        session.command("start");
                        let run = LiveRun {
                            id,
                            session,
                            download: OnceLock::new(),
                        };
                        let result = json!({"url":run.url()});
                        *slot = Some(Arc::new(run));
                        ("201 Created", result)
                    }
                    Err(e) => (
                        "422 Unprocessable Content",
                        json!({"error":format!("{e:#}")}),
                    ),
                }
            }
        }
    };
    json_reply(socket, status, result)
}

impl LiveRun {
    fn url(&self) -> String {
        format!("run/{}/", self.id)
    }

    fn serve(
        &self,
        socket: &mut TcpStream,
        method: &str,
        path: &str,
        last: Option<&str>,
    ) -> Result<()> {
        match (method, path) {
            ("GET", "") => reply(socket, "200 OK", HTML, &self.session.page()),
            ("GET", "events") => {
                let Some(mut cursor) = self.session.cursor(last) else {
                    return empty(socket, "400 Bad Request");
                };
                socket.set_nodelay(true)?;
                write!(socket, "HTTP/1.1 200 OK\r\n{HEADERS}Content-Type: text/event-stream; charset=utf-8\r\n\r\nretry: 750\n\n")?;
                loop {
                    let (event, done) = self.session.next(&mut cursor)?;
                    socket.write_all(event.as_bytes())?;
                    if done {
                        break;
                    }
                    // Coalesce fast trajectories independently of the solver.
                    std::thread::sleep(Duration::from_millis(33));
                }
                Ok(())
            }
            ("GET", "report") => {
                if self.download.get().is_none() {
                    let Some(body) = self.session.download()? else {
                        return empty(socket, "409 Conflict");
                    };
                    let _ = self.download.set(body);
                }
                reply(
                    socket,
                    "200 OK",
                    concat!(
                        "Content-Type: text/html; charset=utf-8\r\n",
                        "Content-Disposition: attachment; filename=\"MODENA-run.html\"\r\n"
                    ),
                    self.download.get().unwrap(),
                )
            }
            ("POST", path) if path.starts_with("control/") => {
                let status = if self.session.command(&path["control/".len()..]) {
                    "204 No Content"
                } else {
                    "409 Conflict"
                };
                empty(socket, status)
            }
            _ => empty(socket, "404 Not Found"),
        }
    }
}
