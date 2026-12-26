//! One simulation owns the numerical state. HTTP clients can only request
//! transitions at an integration boundary or consume published snapshots.
use std::sync::{Arc, Condvar, Mutex, MutexGuard};
use std::time::{Duration, Instant};

use anyhow::{ensure, Context, Result};
use modena_core::{ConservationReport, RunEvent, Simulation};
use serde::Serialize;

use super::{Frame, Report, Sample};

#[derive(Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
enum State {
    Ready,
    Running,
    Paused,
    Stopped,
    Completed,
    Failed,
}

impl State {
    fn finished(self) -> bool {
        matches!(self, Self::Completed | Self::Stopped | Self::Failed)
    }
}

enum Request {
    Run,
    Pause,
    Step,
    // A second command cannot race a single step already granted to the engine.
    Stepping,
    Stop,
}

struct Run {
    report: Report,
    initial_page: Option<Arc<str>>,
    state: State,
    request: Option<Request>,
    rate: u32,
    step: usize,
    target: usize,
    preview: Option<Frame>,
    error: Option<String>,
    // Events for a step may arrive separately. Only publish a consistent prefix
    // after all callbacks for that step, including when a client reconnects.
    published: (usize, usize),
    conservation: ConservationReport,
    revision: u64,
}

pub(super) struct Session {
    inner: Mutex<Run>,
    changed: Condvar,
}

#[derive(Serialize)]
struct Update<'a> {
    state: State,
    step: usize,
    target: usize,
    rate: u32,
    frames: &'a [Frame],
    rows: &'a [Sample],
    conservation: ConservationReport,
    preview: Option<&'a Frame>,
    error: Option<&'a str>,
    more: bool,
}

pub(super) struct Cursor {
    frames: usize,
    rows: usize,
    revision: u64,
}

impl Session {
    pub fn launch(mut sim: Simulation, report: Report) -> Result<Arc<Self>> {
        let session = Arc::new(Self {
            inner: Mutex::new(Run {
                initial_page: None,
                state: State::Ready,
                request: None,
                rate: 100,
                step: report.native.start_step,
                target: report.native.end_step,
                preview: None,
                error: None,
                published: (0, 0),
                conservation: report.native.conservation,
                revision: 0,
                report,
            }),
            changed: Condvar::new(),
        });
        let worker = Arc::clone(&session);
        std::thread::Builder::new()
            .name("modena-simulation".into())
            .spawn(move || {
                let mut last = None;
                let result = sim.run_controlled(
                    |sim| worker.gate(sim, &mut last),
                    |event| worker.record(event),
                );
                let mut run = worker.lock();
                if let Err(err) = result {
                    run.fail(err.to_string());
                } else if run.state != State::Failed {
                    run.state = if sim.current_step() == run.target {
                        State::Completed
                    } else {
                        State::Stopped
                    };
                    run.publish(&sim);
                }
                worker.changed.notify_all();
            })?;
        let run = session
            .changed
            .wait_while(session.lock(), |r| {
                r.initial_page.is_none() && r.error.is_none()
            })
            .unwrap();
        if let Some(err) = &run.error {
            anyhow::bail!("failed to initialize Workbench: {err}");
        }
        drop(run);
        Ok(session)
    }

    fn lock(&self) -> MutexGuard<'_, Run> {
        self.inner.lock().unwrap()
    }

    fn record(&self, event: &RunEvent) {
        if matches!(event, RunEvent::Pressure { .. } | RunEvent::Failed { .. }) {
            return;
        }
        let mut run = self.lock();
        if run.state != State::Failed {
            if let Err(err) = run.report.record(event) {
                run.fail(err.to_string());
                self.changed.notify_all();
            }
        }
    }

    // The condition variable releases the lock while paused or pacing. No
    // network write or browser acknowledgement is on the integration path.
    fn gate(&self, sim: &Simulation, last: &mut Option<Instant>) -> bool {
        let mut run = self.lock();
        run.publish(sim);
        self.changed.notify_all();
        loop {
            if run.state == State::Failed {
                return false;
            }
            match run.request.take() {
                Some(Request::Stop) => {
                    // Keep the terminal command reserved during finalization.
                    run.request = Some(Request::Stop);
                    return false;
                }
                Some(Request::Run) => {
                    run.state = State::Running;
                    *last = None;
                }
                Some(Request::Step) => {
                    run.request = Some(Request::Stepping);
                    return true;
                }
                Some(Request::Pause | Request::Stepping) => run.state = State::Paused,
                None => {
                    if run.state != State::Running {
                        run = self.changed.wait(run).unwrap();
                        continue;
                    }
                    if let Some(t) = *last {
                        if run.rate > 0 {
                            let period = Duration::from_secs_f64(1.0 / f64::from(run.rate));
                            if let Some(delay) = period.checked_sub(t.elapsed()) {
                                run = self.changed.wait_timeout(run, delay).unwrap().0;
                                continue;
                            }
                        }
                    }
                    *last = Some(Instant::now());
                    return true;
                }
            }
            run.publish(sim);
            self.changed.notify_all();
        }
    }

    pub fn command(&self, path: &str) -> bool {
        let mut run = self.lock();
        if run.state.finished() || run.request.is_some() {
            return false;
        }
        let request = match (run.state, path) {
            (State::Ready, "start") | (State::Paused, "resume") => Some(Request::Run),
            (State::Running, "pause") => Some(Request::Pause),
            (State::Paused | State::Ready, "step") => Some(Request::Step),
            (_, "stop") => Some(Request::Stop),
            (_, "rate/0" | "rate/10" | "rate/100" | "rate/500") => {
                run.rate = path[5..].parse().unwrap();
                run.revision += 1;
                None
            }
            _ => return false,
        };
        run.request = request;
        self.changed.notify_all();
        true
    }

    pub fn finished(&self) -> bool {
        self.lock().state.finished()
    }

    pub fn page(&self) -> Arc<str> {
        self.lock().initial_page.as_ref().unwrap().clone()
    }

    pub fn download(&self) -> Result<Option<String>> {
        let run = self.lock();
        if matches!(run.state, State::Stopped | State::Completed) {
            return Ok(Some(run.report.html(false)?));
        }
        Ok(None)
    }

    // EventSource sends back the last fully received record ID. The HTML
    // already carries the initial frame and sample on every fresh page load.
    pub fn cursor(&self, last: Option<&str>) -> Option<Cursor> {
        let (f, r) = last.unwrap_or("1:1").split_once(':')?;
        let frames = f.parse::<usize>().ok()?;
        let rows = r.parse::<usize>().ok()?;
        let (nf, nr) = self.lock().published;
        (frames > 0 && frames <= nf && rows > 0 && rows <= nr).then_some(Cursor {
            frames,
            rows,
            revision: 0,
        })
    }

    pub fn next(&self, cursor: &mut Cursor) -> Result<(String, bool)> {
        let (run, _) = self
            .changed
            .wait_timeout_while(self.lock(), Duration::from_secs(5), |r| {
                r.revision == cursor.revision
            })
            .unwrap();
        if run.revision == cursor.revision {
            return Ok((": keep-alive\n\n".to_owned(), false));
        }
        // Bound serialization work while holding the lock. A slow client
        // retains only a cursor, never an unbounded queue of event copies.
        let (nf, nr) = run.published;
        let end_f = nf.min(cursor.frames + 16_384 / run.report.symbols.len());
        let end_r = nr.min(cursor.rows + 512);
        let more = end_f < nf || end_r < nr;
        let json = serde_json::to_string(&Update {
            state: run.state,
            step: run.step,
            target: run.target,
            rate: run.rate,
            frames: &run.report.frames[cursor.frames..end_f],
            rows: &run.report.rows[cursor.rows..end_r],
            conservation: run.conservation,
            preview: run.preview.as_ref().filter(|_| !more),
            error: run.error.as_deref(),
            more,
        })?;
        cursor.frames = end_f;
        cursor.rows = end_r;
        if !more {
            cursor.revision = run.revision;
        }
        Ok((
            format!("id: {end_f}:{end_r}\ndata: {json}\n\n"),
            !more && run.state.finished(),
        ))
    }
}

impl Run {
    fn fail(&mut self, error: String) {
        self.error = Some(error);
        self.state = State::Failed;
        self.preview = None;
        self.revision += 1;
    }

    fn publish(&mut self, sim: &Simulation) {
        if self.state == State::Failed {
            return;
        }
        if let Err(err) = self.sync(sim) {
            self.fail(err.to_string());
        }
    }

    fn sync(&mut self, sim: &Simulation) -> Result<()> {
        if self.initial_page.is_none() {
            self.initial_page = Some(self.report.html(true)?.into());
        }
        let step = sim.current_step();
        self.preview = if self.state != State::Running
            && self
                .report
                .frames
                .last()
                .context("missing initial frame")?
                .step
                != step
        {
            let (time, p) = sim.trajectory_snapshot()?;
            let f = Frame { step, time, p };
            ensure!(
                f.valid(self.report.symbols.len()),
                "invalid preview at step {step}"
            );
            Some(f)
        } else {
            None
        };
        self.step = step;
        self.published = (self.report.frames.len(), self.report.rows.len());
        self.conservation = self.report.native.conservation;
        self.revision += 1;
        Ok(())
    }
}
