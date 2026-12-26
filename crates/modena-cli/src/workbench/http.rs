//! Small, loopback-only HTTP/1.1 transport for a single Workbench run.
//! Each connection serves one bodyless request. No file paths are accepted.
use std::io::{Read, Write};
use std::net::{Ipv4Addr, TcpListener, TcpStream};
use std::path::Path;
use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};

use super::session::Session;
use anyhow::{Context, Result};

const HEADERS: &str = concat!(
    "Cache-Control: no-store\r\n",
    "Referrer-Policy: same-origin\r\n",
    "Cross-Origin-Resource-Policy: same-origin\r\n",
    "X-Content-Type-Options: nosniff\r\n",
    "X-Frame-Options: DENY\r\n",
    "Connection: close\r\n",
);

struct Server {
    host: String,
    prefix: String,
    session: Arc<Session>,
    download: OnceLock<String>,
}

pub fn serve(input: &Path, port: u16) -> Result<()> {
    let (sim, report) = super::prepare(input)?;
    let listener = TcpListener::bind((Ipv4Addr::LOCALHOST, port))
        .context("could not bind the Workbench loopback listener")?;
    let host = listener.local_addr()?.to_string();
    let mut bytes = [0u8; 24];
    getrandom::fill(&mut bytes).map_err(|e| anyhow::anyhow!("session ID unavailable: {e}"))?;
    let token: String = bytes.iter().map(|byte| format!("{byte:02x}")).collect();
    let server = Arc::new(Server {
        host,
        prefix: format!("/{token}/"),
        session: Session::launch(sim, report)?,
        download: OnceLock::new(),
    });
    println!(
        "MODENA Workbench · open this private session URL in a browser\nhttp://{}{}",
        server.host, server.prefix
    );
    println!("Press Ctrl+C here to close the session.");
    std::io::stdout().flush()?;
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
        if !matches!(req.parse(&buf[..n]), Ok(httparse::Status::Complete(size)) if size == n)
            || req.version != Some(1)
        {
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
        if fields("Transfer-Encoding").is_some()
            || fields("Content-Length").is_some_and(|v| v != "0")
        {
            return empty(socket, "400 Bad Request");
        }
        let origin = format!("http://{}", self.host);
        if fields("Host") != Some(self.host.as_str())
            || fields("Origin").is_some_and(|o| o != origin)
            || fields("Sec-Fetch-Site") == Some("cross-site")
        {
            return empty(socket, "403 Forbidden");
        }
        let Some(path) = req.path.and_then(|path| path.strip_prefix(&self.prefix)) else {
            return empty(socket, "404 Not Found");
        };
        match (req.method, path) {
            (Some("GET"), "") => reply(
                socket,
                "200 OK",
                "Content-Type: text/html; charset=utf-8\r\n",
                &self.session.page(),
            ),
            (Some("GET"), "events") => {
                let Some(mut cursor) = self.session.cursor(fields("Last-Event-ID")) else {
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
            (Some("GET"), "report") => {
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
            (Some("POST"), path) if path.starts_with("control/") => {
                if fields("Origin") != Some(origin.as_str())
                    || fields("X-Modena-Workbench") != Some("1")
                {
                    return empty(socket, "403 Forbidden");
                }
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
