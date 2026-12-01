"""Parser/accounting tests use synthetic times, never molecular evidence."""
import argparse
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest

PATH = Path(__file__).parents[1] / 'mpi_local_profile.py'
SPEC = importlib.util.spec_from_file_location('mpi_local_profile', PATH)
campaign = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(campaign)
CASE = ((12, 8, 8), (2, 1, 1))


def fixture(profiled=True, wall=20.0):
    phases = dict.fromkeys(campaign.PHASES, 1.0)
    phases.update(step_total=11.0, communication_total=4.0, migration_total=2.0)
    ranks = [dict(rank=i, wall_us_per_step=wall + i,
                  timings_us_per_step=dict(phases), wire_bytes=10 + i,
                  halo_records=2 + i, neighbor_rebuilds=i) for i in range(2)]
    aggregate = {key: dict(min=value, mean=value, max=value) for key, value in phases.items()}
    return dict(schema_version=1, atoms=3072, ranks=2, steps=4, warmup=20,
                cells=[12, 8, 8], grid=[2, 1, 1], profiled=profiled,
                rayon_threads_per_rank=1, dt=.002, skin=.35, cutoff=2.5,
                lattice_constant=1.6796, us_per_step=wall + 1,
                wall_us_per_step=dict(min=wall, mean=wall + .5, max=wall + 1),
                wire_bytes=21, halo_records=5, rank_rebuilds=1, migrations=3,
                delta_energy_per_atom=.5 / 3072,
                physical=dict(mass=3072.0, atom_count=3072, final_step=24,
                              start_energy=100.0, final_energy=100.5, kinetic=10.0,
                              potential=90.5, virial=23.0, start_momentum=[1.0, 2.0, 3.0],
                              final_momentum=[1.0, 2.0, 3.0]),
                profile=dict(by_rank=ranks, aggregates_us_per_step=aggregate) if profiled else None)


def validate(data):
    return campaign.validate_record(data, CASE, 4, 20, 1, data['profiled'])


class ParserTests(unittest.TestCase):
    def test_configuration_and_strict_json(self):
        self.assertEqual(campaign.parse_case('12,8,8/2,1,1'), CASE)
        for value in ('12,8/2,1,1', '0,8,8/2,1,1', '11,8,8/2,1,1',
                      '12,8,8/0,1,1', '12,8,8/2,1,1/1', '-12,8,8/2,1,1',
                      '4294967296,8,8/2,1,1'):
            with self.subTest(value=value), self.assertRaises(argparse.ArgumentTypeError):
                campaign.parse_case(value)
        for text in ('[]', '{}\n{}', '{"x": NaN}', '{"x": Infinity}', '{"x": 1,"x": 2}'):
            with self.subTest(text=text), self.assertRaises(campaign.DataError):
                campaign.strict_json(text)
        data = fixture()
        self.assertEqual(campaign.strict_json(json.dumps(data)), data)

    def test_rank_statistics_and_global_migrations(self):
        data = fixture()
        self.assertIs(validate(data), data)
        self.assertEqual(data['migrations'], 3)  # Already global, not 3 * 2.
        validate(fixture(False))
        campaign.compare_pair(fixture(False), data)

    def test_rejects_config_mass_count_and_drift_changes(self):
        changes = [lambda d: d.update(steps=5), lambda d: d.update(atoms=True),
                   lambda d: d.update(cells=[8, 8, 8]), lambda d: d.update(grid=[2, True, 1]),
                   lambda d: d.update(rayon_threads_per_rank=2),
                   lambda d: d['physical'].update(atom_count=3071),
                   lambda d: d['physical'].update(mass=3071.0),
                   lambda d: d['physical'].update(final_step=4),
                   lambda d: d['physical'].update(start_momentum=[0.0, float('nan'), 0.0]),
                   lambda d: d.update(delta_energy_per_atom=0.1),
                   lambda d: d['physical'].pop('virial')]
        for change in changes:
            data = fixture()
            change(data)
            with self.subTest(change=change), self.assertRaises(campaign.DataError):
                validate(data)

    def test_rejects_missing_ranks_counter_mismatches_and_bad_budgets(self):
        changes = [lambda d: d['profile']['by_rank'].pop(),
                   lambda d: d['profile']['by_rank'][1].update(rank=0),
                   lambda d: d.update(wire_bytes=42),
                   lambda d: d['profile']['by_rank'][0]['timings_us_per_step'].update(forces=-1),
                   lambda d: d['profile']['by_rank'][0]['timings_us_per_step'].update(forces=float('inf')),
                   lambda d: d['profile']['by_rank'][0]['timings_us_per_step'].update(other=2),
                   lambda d: d['profile']['by_rank'][0]['timings_us_per_step'].update(communication_total=2),
                   lambda d: d['profile']['by_rank'][0]['timings_us_per_step'].update(migration_total=4),
                   lambda d: d['profile']['by_rank'][0].update(wall_us_per_step=10),
                   lambda d: d['profile']['aggregates_us_per_step']['forces'].update(mean=7),
                   lambda d: d['profile']['by_rank'][0].update(halo_records=True)]
        for change in changes:
            data = fixture()
            change(data)
            with self.subTest(change=change), self.assertRaises(campaign.DataError):
                validate(data)

    def test_maxima_are_checked_per_phase_not_summed(self):
        data = fixture()
        left, right = data['profile']['by_rank']
        left['timings_us_per_step'].update(forces=1, other=9, step_total=19)
        right['timings_us_per_step'].update(forces=9, other=1, step_total=19)
        for phase in ('forces', 'other', 'step_total'):
            values = [row['timings_us_per_step'][phase] for row in (left, right)]
            data['profile']['aggregates_us_per_step'][phase] = dict(
                min=min(values), mean=sum(values)/2, max=max(values))
        validate(data)
        self.assertGreater(sum(data['profile']['aggregates_us_per_step'][k]['max']
                               for k in campaign.PHASES), 19)

    def test_profile_parity_is_a_gate_for_aggregation(self):
        baseline, profiled = fixture(False), fixture()
        profiled['migrations'] = 6
        with self.assertRaises(campaign.DataError):
            campaign.aggregate_pairs([(baseline, profiled)])
        profiled = fixture()
        profiled['physical']['final_momentum'][0] += 1e-4
        with self.assertRaises(campaign.DataError):
            campaign.compare_pair(baseline, profiled)
        with self.assertRaises(campaign.DataError):
            campaign.aggregate_pairs([])

    def test_known_medians_and_order(self):
        pairs = [(fixture(False, 9), fixture(True, 19)),
                 (fixture(False, 19), fixture(True, 29)),
                 (fixture(False, 29), fixture(True, 32))]
        summary = campaign.aggregate_pairs(pairs)
        self.assertEqual(summary['valid_pairs'], 3)
        self.assertEqual(summary['median_wall_us_per_step'], dict(unprofiled=20, profiled=30))
        self.assertEqual(summary['observed_profile_overhead_ratio'], 1.5)
        cases = [CASE, ((12, 8, 8), (1, 2, 1))]
        order = list(campaign.schedule(cases, 3))
        self.assertEqual(len(order), 12)
        self.assertEqual([(r, i, p) for r, i, _, p in order[:4]],
                         [(0, 0, False), (0, 0, True), (0, 1, True), (0, 1, False)])
        self.assertEqual(order, list(campaign.schedule(cases, 3)))
        self.assertEqual(order[4][1], 1)  # Rotate case order next repetition.

    def test_existing_evidence_is_never_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'summary.json'
            campaign.write_new(path, {'original': True})
            with self.assertRaises(FileExistsError):
                campaign.write_new(path, {'original': False})
            self.assertEqual(json.loads(path.read_text()), {'original': True})
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
                campaign.main(['--output', directory])
            self.assertEqual(error.exception.code, 2)


if __name__ == '__main__':
    unittest.main()
