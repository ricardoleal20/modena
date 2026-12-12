#!/bin/sh
# Each test symlinks this immutable launcher into its own directory. Keep the
# worker PID so the session tests observe and reap the actual Python process.
exec python3 "${0%/*}/worker.py" "$@"
