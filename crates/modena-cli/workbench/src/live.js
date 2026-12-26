// One local Rust session. The engine controls are independent of playback.
// Downloaded reports contain the same viewer but never initiate a connection.
if (embedded.live === true) {
    const bar = $("simulation"),
        toggleRun = $("runToggle"),
        rate = $("runRate"),
        follow = $("runFollow"),
        issue = $("runIssue");
    const terminal = (state) => ["completed", "stopped", "failed"].includes(state);
    let state = "connecting",
        connected = false,
        pending = false,
        redraw = 0,
        dirty = false;

    bar.hidden = false;
    document.body.classList.add("session");
    $("now").hidden = $("open").hidden = true;
    $("choose").disabled = true;
    $("choose").removeAttribute("title");
    $("runStep").textContent = D.native.start_step;
    $("runTarget").textContent = D.native.end_step;
    runSession = {
        following: true,
        preview: null,
        updateView() {
            follow.setAttribute("aria-pressed", this.following);
            $("source").textContent = this.following ? "Engine" : "Reviewing";
            const showing = this.following && this.preview;
            $("runPreview").hidden = !showing;
            if (showing) {
                $("runPreview").textContent =
                    "Step " + this.preview.step + " preview · last frame at " + D.frames[fi].step;
            }
        },
    };
    playState();

    function showIssue(message) {
        issue.textContent = message;
        issue.hidden = !message;
    }

    function controls() {
        const available = connected && !pending && !terminal(state);
        const text = state === "running" ? "Pause" : state === "paused" ? "Resume" : "Start";
        if (toggleRun.textContent !== text) {
            toggleRun.innerHTML = icon(state === "running" ? "pause" : "play") + text;
        }
        toggleRun.disabled = !available;
        $("runStop").disabled = !available;
        $("runStepOnce").disabled = !available || state === "running";
        rate.disabled = !available;
    }

    async function command(action) {
        if (!connected || pending || terminal(state)) return;
        pending = true;
        controls();
        showIssue("");
        try {
            const response = await fetch("control/" + action, {
                method: "POST",
                headers: { "X-Modena-Workbench": "1" },
            });
            if (response.status === 409) {
                showIssue("The simulation changed before the command arrived. Check its status.");
            } else if (!response.ok) {
                showIssue("The engine did not accept this command.");
            }
        } catch {
            showIssue("The command could not be confirmed. Check the simulation status.");
        } finally {
            pending = false;
            controls();
        }
    }

    toggleRun.onclick = () =>
        command(state === "running" ? "pause" : state === "paused" ? "resume" : "start");
    $("runStepOnce").onclick = () => command("step");
    $("runStop").onclick = () => command("stop");
    rate.onchange = () => command("rate/" + rate.value);
    follow.onclick = () => {
        halt();
        runSession.following = !runSession.following;
        if (runSession.following) fi = D.frames.length - 1;
        sync();
    };

    function status(label) {
        if (bar.dataset.state === label) return;
        bar.dataset.state = label;
        $("runState").textContent = label[0].toUpperCase() + label.slice(1);
    }

    function draw() {
        redraw = 0;
        if (runSession.following) fi = D.frames.length - 1;
        if (dirty) extent();
        sync(dirty, true);
        dirty = false;
    }

    const events = new EventSource("events");
    const backlog = [];
    events.onmessage = (event) => {
        const packet = JSON.parse(event.data);
        // EventSource resumes with the last event ID. The server sends only
        // missing records, potentially split across multiple catch-up packets.
        backlog.push(packet);
        if (packet.more) return;
        for (const chunk of backlog) {
            for (const frame of chunk.frames) D.frames.push(frame);
            for (const row of chunk.rows) D.rows.push(row);
            if (chunk.frames.length || chunk.rows.length) dirty = true;
        }
        backlog.length = 0;

        if (!connected) showIssue("");
        connected = true;
        state = packet.state;
        const refreshPreview = packet.preview || runSession.preview;
        runSession.preview = packet.preview;
        D.native = {
            ...D.native,
            end_step: packet.step,
            conservation: packet.conservation ?? D.native.conservation,
        };
        status(state);
        $("runStep").textContent = packet.step;
        $("runTarget").textContent = packet.target;
        $("runProgress").max = Math.max(packet.target - D.native.start_step, 1);
        $("runProgress").value = packet.step - D.native.start_step;
        if (+rate.value !== packet.rate) rate.value = packet.rate;
        if (terminal(state)) {
            events.close();
            bar.querySelector(".runControls").hidden = true;
            $("runReport").hidden = state === "failed";
            $("runNew").hidden = !/\/run\/\d+\/$/.test(location.pathname);
            showIssue(packet.error || "");
        }
        controls();
        if (!redraw && (dirty || refreshPreview)) redraw = requestAnimationFrame(draw);
    };
    events.onerror = () => {
        connected = false;
        const retry = events.readyState !== EventSource.CLOSED;
        status(retry ? "reconnecting" : "offline");
        controls();
        showIssue(
            retry
                ? "Connection interrupted. Reconnecting to the Rust engine…"
                : "This session is offline. Check the terminal and reopen the session URL.",
        );
    };
}
