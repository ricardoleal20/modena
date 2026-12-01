#!/usr/bin/env python3
"""Sequential MPI profiling campaign; preserves raw logs in a new output directory.

All statistics are observations on this host. Phase maxima cannot be added;
communication includes MPI wait time. Original B12 evidence is never rewritten.
"""
import argparse
import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
PHASES = ("halo_local", "halo_forward_mpi", "halo_reverse_mpi", "migration_local",
          "migration_mpi", "reductions_mpi", "neighbor_check", "neighbor_rebuild",
          "forces", "integration", "other")
TIMINGS = ("step_total", *PHASES, "communication_total", "migration_total")
COUNTERS = ("wire_bytes", "halo_records", "rank_rebuilds", "migrations")
DEFAULT_CASES = ("12,8,8/2,1,1", "12,8,8/1,2,1", "12,8,8/2,2,1",
                 "12,8,8/4,1,1", "12,8,8/2,1,2", "12,16,8/2,2,1")


class DataError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise DataError(message)


def parse_case(text):
    try:
        cells, grid = (tuple(int(n) for n in part.split(',')) for part in text.split('/'))
        require(len(cells) == len(grid) == 3, "case requires three cells and three grid axes")
        require(all(0 < n <= 2**32 - 1 for n in cells + grid), "invalid case dimensions")
        require(all(n % r == 0 for n, r in zip(cells, grid)), "cells must be divisible by grid")
        require(math.prod(grid) <= 2**31 - 1 and 4 * math.prod(cells) <= 2**53,
                "case exceeds exact identity or MPI size range")
        return cells, grid
    except (ValueError, TypeError) as error:
        raise argparse.ArgumentTypeError(f"invalid CELLS/GRID {text!r}: {error}") from error


def finite(value, name, nonnegative=False):
    require(type(value) in (int, float) and math.isfinite(value), f"nonfinite/non-numeric {name}")
    require(not nonnegative or value >= 0, f"negative {name}")
    return value


def integer(value, name):
    require(type(value) is int and value >= 0, f"invalid integer {name}")
    return value


def close(left, right):
    return math.isclose(left, right, rel_tol=2e-10, abs_tol=1e-8)


def check_stats(stats, values=None):
    require(set(stats) == {"min", "mean", "max"}, "invalid statistic fields")
    for key, value in stats.items():
        finite(value, key, True)
    require((stats["min"] <= stats["mean"] or close(stats["min"], stats["mean"])) and
            (stats["mean"] <= stats["max"] or close(stats["mean"], stats["max"])),
            "unordered rank statistics")
    if values is not None:
        expected = dict(min=min(values), mean=math.fsum(values)/len(values), max=max(values))
        require(all(close(stats[k], expected[k]) for k in expected), "rank aggregate mismatch")


def strict_json(text):
    def pairs(items):
        result = {}
        for key, value in items:
            require(key not in result, f"duplicate JSON key: {key}")
            result[key] = value
        return result
    def invalid(value):
        raise DataError(f"nonstandard JSON number: {value}")
    try:
        result = json.loads(text, parse_constant=invalid, object_pairs_hook=pairs)
        require(isinstance(result, dict), "expected one JSON object")
        return result
    except json.JSONDecodeError as error:
        raise DataError(f"invalid benchmark JSON: {error}") from error


def validate_record(data, case, steps, warmup, threads, profiled):
    """Validate physical/counter/timing semantics without asserting a speedup."""
    try:
        cells, grid = case
        atoms, ranks = 4 * math.prod(cells), math.prod(grid)
        for key, expected in dict(schema_version=1, atoms=atoms, ranks=ranks, steps=steps,
                                  warmup=warmup, rayon_threads_per_rank=threads).items():
            require(integer(data[key], key) == expected, f"configuration mismatch: {key}")
        for name, expected in (('cells', cells), ('grid', grid)):
            require([integer(value, name) for value in data[name]] == list(expected), "geometry mismatch")
        require(data['profiled'] is profiled, "profiling mode mismatch")
        for key, expected in dict(dt=.002, skin=.35, cutoff=2.5, lattice_constant=1.6796).items():
            require(finite(data[key], key) == expected, f"fixture mismatch: {key}")
        for key in COUNTERS:
            integer(data[key], key)
        check_stats(data['wall_us_per_step'])
        require(finite(data['us_per_step'], 'wall', True) > 0 and
                close(data['us_per_step'], data['wall_us_per_step']['max']), "wall maximum mismatch")
        physical = data['physical']
        require(finite(physical['mass'], 'mass') == atoms, "mass conservation failed")
        require(integer(physical['atom_count'], 'atom_count') == atoms, "atom conservation failed")
        require(integer(physical['final_step'], 'final_step') == steps + warmup, "step count mismatch")
        for key in ('start_energy', 'final_energy', 'potential', 'kinetic', 'virial'):
            finite(physical[key], key)
        for key in ('start_momentum', 'final_momentum'):
            require(len(physical[key]) == 3, "momentum must have three components")
            for value in physical[key]:
                finite(value, key)
        require(close(physical['final_energy'], physical['kinetic'] + physical['potential']),
                "inconsistent final energy")
        delta = finite(data['delta_energy_per_atom'], 'energy drift')
        expected_delta = (physical['final_energy'] - physical['start_energy']) / atoms
        require(math.isclose(delta, expected_delta, rel_tol=2e-10, abs_tol=1e-12), "energy drift mismatch")
        if not profiled:
            require(data['profile'] is None, "unexpected profile in baseline")
            return data
        profile = data['profile']
        rows = profile['by_rank']
        require(len(rows) == ranks and sorted(integer(row['rank'], 'rank') for row in rows)
                == list(range(ranks)), "missing or duplicate rank")
        for row in rows:
            timings = row['timings_us_per_step']
            require(set(timings) == set(TIMINGS), "incomplete timing phases")
            for name, value in timings.items():
                finite(value, name, True)
            wall = finite(row['wall_us_per_step'], 'rank wall', True)
            require(close(math.fsum(timings[k] for k in PHASES), timings['step_total']),
                    "exclusive phases do not sum to step_total")
            require(timings['step_total'] <= wall + 1e-8, "step_total exceeds enclosing wall")
            communication = math.fsum(timings[k] for k in
                                     ('halo_forward_mpi', 'halo_reverse_mpi', 'migration_mpi', 'reductions_mpi'))
            require(close(timings['communication_total'], communication), "communication total mismatch")
            require(close(timings['migration_total'], timings['migration_local'] + timings['migration_mpi']),
                    "migration total mismatch")
        for global_name, local_name in (('wire_bytes', 'wire_bytes'), ('halo_records', 'halo_records'),
                                       ('rank_rebuilds', 'neighbor_rebuilds')):
            require(sum(integer(row[local_name], local_name) for row in rows) == data[global_name],
                    f"counter reduction mismatch: {global_name}")
        # migrations is already global in MpiLocalStep; never sum it over ranks.
        check_stats(data['wall_us_per_step'], [row['wall_us_per_step'] for row in rows])
        require(set(profile['aggregates_us_per_step']) == set(TIMINGS), "incomplete aggregate phases")
        for name in TIMINGS:
            check_stats(profile['aggregates_us_per_step'][name],
                        [row['timings_us_per_step'][name] for row in rows])
        return data
    except (KeyError, TypeError, AttributeError, OverflowError) as error:
        raise DataError(f"malformed benchmark result: {error}") from error


def compare_pair(baseline, profiled):
    for key in COUNTERS:
        require(baseline[key] == profiled[key], f"profile changed counter {key}")
    for key in baseline['physical']:
        left, right = baseline['physical'][key], profiled['physical'][key]
        pairs = zip(left, right) if isinstance(left, list) else [(left, right)]
        require(all(close(a, b) for a, b in pairs), f"profile changed physical quantity {key}")
    require(math.isclose(baseline['delta_energy_per_atom'], profiled['delta_energy_per_atom'],
                         rel_tol=2e-10, abs_tol=1e-12), "profile changed energy drift")


def aggregate_pairs(pairs):
    """Only validated, physically matching baseline/profile pairs enter medians."""
    require(bool(pairs), "no validated pairs")
    for baseline, profiled in pairs:
        compare_pair(baseline, profiled)
    return {'valid_pairs': len(pairs),
            'median_wall_us_per_step': {
                mode: statistics.median(pair[i]['us_per_step'] for pair in pairs)
                for i, mode in enumerate(('unprofiled', 'profiled'))},
            'median_profile_us_per_step': {
                name: {stat: statistics.median(pair[1]['profile']['aggregates_us_per_step'][name][stat]
                                                for pair in pairs) for stat in ('min', 'mean', 'max')}
                for name in TIMINGS},
            'observed_profile_overhead_ratio': statistics.median(
                profiled['us_per_step'] / baseline['us_per_step'] for baseline, profiled in pairs)}


def schedule(cases, repeats):
    for repeat in range(repeats):
        for offset in range(len(cases)):
            index = (offset + repeat) % len(cases)
            for profiled in ((False, True) if (repeat + index) % 2 == 0 else (True, False)):
                yield repeat, index, cases[index], profiled


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def inventory():
    paths = [ROOT / n for n in ('Cargo.toml', 'Cargo.lock', 'rust-toolchain.toml',
                               'bench/mpi_local_profile.py', 'bench/tests/test_mpi_local_profile.py')]
    paths += list((ROOT / 'crates').rglob('*.rs')) + list((ROOT / 'crates').rglob('Cargo.toml'))
    paths += [p for p in (ROOT / '.cargo/config', ROOT / '.cargo/config.toml') if p.is_file()]
    return {str(p.relative_to(ROOT)): digest(p) for p in sorted(set(paths))}


def write_new(path, value):
    with path.open('x', encoding='utf-8') as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')


def probe(command):
    try:
        result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=15)
        return {'command': command, 'returncode': result.returncode,
                'stdout': result.stdout, 'stderr': result.stderr}
    except (OSError, subprocess.TimeoutExpired) as error:
        return {'command': command, 'error': str(error)}


def execute(command, directory, name, env, timeout):
    receipt = {'command': command, 'shell_display': shlex.join(command),
               'started_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()}
    write_new(directory / f'{name}.command.json', receipt)
    started = time.monotonic()
    with (directory / f'{name}.stdout').open('xb') as stdout, (directory / f'{name}.stderr').open('xb') as stderr:
        child = None
        try:
            child = subprocess.Popen(command, cwd=ROOT, env=env, stdout=stdout, stderr=stderr,
                                     start_new_session=(os.name == 'posix'))
            receipt['returncode'] = child.wait(timeout=timeout)
        except (OSError, subprocess.TimeoutExpired, KeyboardInterrupt) as error:
            receipt['error'] = type(error).__name__ + ': ' + str(error)
            if child is not None:
                try:
                    if os.name == 'posix':
                        os.killpg(child.pid, signal.SIGKILL)
                    else:
                        child.kill()
                except ProcessLookupError:
                    pass
                receipt['returncode'] = child.wait()
            if isinstance(error, KeyboardInterrupt):
                receipt['interrupted'] = True
    receipt['elapsed_seconds'] = time.monotonic() - started
    receipt['status'] = 'complete' if receipt.get('returncode') == 0 and 'error' not in receipt else 'failed'
    write_new(directory / f'{name}.status.json', receipt)
    return receipt


def positive(text):
    value = int(text)
    if value <= 0:
        raise argparse.ArgumentTypeError('must be positive')
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path, help='new directory; existing paths are refused')
    parser.add_argument('--steps', type=positive, default=200)
    parser.add_argument('--warmup', type=int, default=20)
    parser.add_argument('--repeats', type=positive, default=3)
    parser.add_argument('--threads', type=positive, default=1)
    parser.add_argument('--mpiexec', default='mpiexec')
    parser.add_argument('--mpi-arg', action='append', default=[], help='one launcher token; use --mpi-arg=--bind-to')
    parser.add_argument('--case', type=parse_case, action='append', help='CELLS/GRID, e.g. 12,8,8/2,1,1')
    parser.add_argument('--timeout', type=positive, default=600, help='seconds per build/run')
    args = parser.parse_args(argv)
    if args.warmup < 0:
        parser.error('--warmup must be nonnegative')
    cases = args.case or [parse_case(text) for text in DEFAULT_CASES]
    if len(set(cases)) != len(cases):
        parser.error('duplicate --case')
    output = args.output.resolve()
    try:
        output.mkdir(parents=True, exist_ok=False)
    except FileExistsError:
        parser.error('--output must not already exist')
    env = dict(os.environ, RAYON_NUM_THREADS=str(args.threads))
    records, results, errors = [], {}, []
    summary = {'schema_version': 1, 'status': 'failed', 'runs': records, 'errors': errors, 'cases': [],
               'interpretation': 'Host observations only. MPI times include waits. Do not add phase maxima. '
                                 'Profile-overhead ratios include run-to-run scheduling variation.'}
    try:
        sources = inventory()
        metadata = {'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
                    'invocation': [sys.executable, str(Path(__file__).resolve()),
                                   *(sys.argv[1:] if argv is None else argv)],
                    'git_head': probe(['git', 'rev-parse', 'HEAD']),
                    'git_status': probe(['git', 'status', '--porcelain=v1']),
                    'source_sha256': sources, 'host': platform.uname()._asdict(), 'cpu_count': os.cpu_count(),
                    'affinity_cpus': sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None,
                    'versions': {name: probe(command) for name, command in {
                        'rustc': ['rustc', '--version', '--verbose'], 'cargo': ['cargo', '--version'],
                        'mpi': [args.mpiexec, '--version']}.items()},
                    'environment': {key: env[key] for key in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS',
                        'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'CARGO_BUILD_TARGET') if key in env},
                    'build_environment_sha256': {key: hashlib.sha256(env[key].encode()).hexdigest()
                        for key in ('RUSTFLAGS', 'CARGO_ENCODED_RUSTFLAGS', 'RUSTC', 'RUSTC_WRAPPER',
                                    'RUSTC_WORKSPACE_WRAPPER', 'RUSTUP_TOOLCHAIN') if key in env},
                    'cases': [{'cells': c, 'grid': g} for c, g in cases],
                    'steps': args.steps, 'warmup': args.warmup, 'repeats': args.repeats,
                    'launcher_arguments': args.mpi_arg,
                    'binding_note': 'Launcher affinity only; supply MPI binding/reporting flags to capture rank binding.'}
        write_new(output / 'metadata.json', metadata)
        build = execute([shutil.which('cargo') or 'cargo', 'build', '--locked', '--release', '-p', 'modena-core',
                         '--features', 'mpi', '--example', 'mpi_local_scaling', '--message-format=json'],
                        output, 'build', env, args.timeout)
        require(build['status'] == 'complete', 'release build failed; see build logs')
        artifacts = [json.loads(line) for line in (output / 'build.stdout').read_text().splitlines() if line.startswith('{')]
        binaries = [row['executable'] for row in artifacts if row.get('reason') == 'compiler-artifact'
                    and row.get('target', {}).get('name') == 'mpi_local_scaling' and row.get('executable')]
        require(len(binaries) == 1, 'build did not identify exactly one example executable')
        binary = Path(binaries[0]).resolve()
        binary_hash = digest(binary)
        require(inventory() == sources, 'sources changed during build')
        write_new(output / 'build-artifact.json', {'binary': str(binary), 'binary_sha256': binary_hash,
                  'build_stdout_sha256': digest(output / 'build.stdout'),
                  'build_stderr_sha256': digest(output / 'build.stderr'), 'source_sha256': sources})
        for repeat, index, case, profiled in schedule(cases, args.repeats):
            cells, grid = case
            name = f'run-r{repeat:02d}-c{index:02d}-p{int(profiled)}'
            command = [args.mpiexec, *args.mpi_arg, '-n', str(math.prod(grid)), str(binary),
                       *map(str, cells), str(args.steps), '--grid', *map(str, grid), '--warmup',
                       str(args.warmup), '--format', 'json', *(['--profile'] if profiled else [])]
            receipt = execute(command, output, name, env, args.timeout)
            row = dict(id=name, repeat=repeat, case=index, profiled=profiled, status=receipt['status'])
            records.append(row)
            if receipt['status'] == 'complete':
                try:
                    data = strict_json((output / f'{name}.stdout').read_text())
                    validate_record(data, case, args.steps, args.warmup, args.threads, profiled)
                    results[repeat, index, profiled] = data
                except (ValueError, UnicodeError) as error:
                    row.update(status='validation_failed', error=str(error))
            if row['status'] != 'complete':
                errors.append(f'{name}: {row.get("error", "process failed; see logs")}')
            if receipt.get('interrupted'):
                raise DataError('campaign interrupted')
        for index, (cells, grid) in enumerate(cases):
            pairs = []
            for repeat in range(args.repeats):
                pair = [results.get((repeat, index, mode)) for mode in (False, True)]
                if all(item is not None for item in pair):
                    try:
                        compare_pair(*pair)
                        pairs.append(pair)
                    except DataError as error:
                        errors.append(f'case {index}, repeat {repeat}: {error}')
            item = {'cells': cells, 'grid': grid, 'status': 'complete' if len(pairs) == args.repeats else 'failed'}
            item.update(aggregate_pairs(pairs) if pairs else {'valid_pairs': 0})
            summary['cases'].append(item)
        require(inventory() == sources and digest(binary) == binary_hash, 'sources or binary changed during campaign')
        summary['status'] = 'complete' if not errors else 'failed'
    except (OSError, ValueError, KeyboardInterrupt) as error:
        errors.append(type(error).__name__ + ': ' + str(error))
    write_new(output / 'summary.json', summary)
    print(f'{summary["status"]}: {output / "summary.json"}')
    return 0 if summary['status'] == 'complete' else 1


if __name__ == '__main__':
    raise SystemExit(main())
