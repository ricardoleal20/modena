"""Run the frozen Quantum ESPRESSO convergence matrix for FCC aluminium."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time
import xml.etree.ElementTree as ET


HARTREE_EV = 27.211386245981
BOHR_ANGSTROM = 0.529177210544
EV_PER_ANGSTROM3_TO_GPA = 160.2176634
AL_PSEUDO_SHA256 = "fd7b78921e6d0939095b681c328732668eaefd1dee6882fdbc03be463550cc97"
ATOMS = (
    (0.0, 0.0, 0.0), (0.0, 2.025, 2.025), (2.025, 0.0, 2.025), (2.025, 2.025, 0.0),
)
STRUCTURES = {
    "fcc": (
        ((4.05, 0, 0), (0, 4.05, 0), (0, 0, 4.05)),
        ATOMS,
    ),
    "shear_displaced": (
        ((4.05, 0.0405, 0), (0, 4.05, 0), (0, 0, 4.05)),
        tuple((x, y + 0.01 * x, z) if i else (0.035, -0.020, 0.010)
              for i, (x, y, z) in enumerate(ATOMS)),
    ),
}


@dataclass(frozen=True)
class Settings:
    ecutwfc: int
    ecutrho: int
    mesh: int
    scf_threshold: float


SETTINGS = {
    "high": Settings(60, 480, 10, 1e-10),
    "wavefunction_45": Settings(45, 480, 10, 1e-10),
    "charge_360": Settings(60, 360, 10, 1e-10),
    "mesh_8": Settings(60, 480, 8, 1e-10),
    "mesh_6": Settings(60, 480, 6, 1e-10),
    "scf_1e8": Settings(60, 480, 10, 1e-8),
}
LIMITS = {"free_energy_ev_per_atom": 0.001, "force_ev_per_angstrom": 0.01, "stress_gpa": 0.1}


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def input_deck(family, settings, pseudo_name, *, structure=None):
    cell, positions = STRUCTURES[family] if structure is None else structure
    cell_rows = [" ".join(f"{value:.12f}" for value in row) for row in cell]
    position_rows = ["Al " + " ".join(f"{value:.12f}" for value in row) for row in positions]
    mesh = settings.mesh
    threshold = f"{settings.scf_threshold:.1e}".replace("e", "d")
    return "\n".join([
        "&CONTROL", "  calculation = 'scf'", "  prefix = 'al'",
        "  pseudo_dir = '.'", "  outdir = './scratch'", "  disk_io = 'nowf'",
        "  tprnfor = .true.", "  tstress = .true.", "/",
        "&SYSTEM", "  ibrav = 0", "  nat = 4", "  ntyp = 1", "  input_dft = 'PBE'",
        f"  ecutwfc = {settings.ecutwfc}", f"  ecutrho = {settings.ecutrho}",
        "  occupations = 'smearing'", "  smearing = 'fd'", "  degauss = 0.015", "/",
        "&ELECTRONS", f"  conv_thr = {threshold}", "  startingwfc = 'atomic'", "/",
        "ATOMIC_SPECIES", f"Al 26.9815385 {pseudo_name}", "CELL_PARAMETERS angstrom",
        *cell_rows, "ATOMIC_POSITIONS angstrom", *position_rows, "K_POINTS automatic",
        f"{mesh} {mesh} {mesh} 1 1 1", "",
    ])


def verify_xml_input(root, settings, pseudo_name, geometry):
    source = root.find("input")
    if source is None:
        raise ValueError("missing PWSCF input metadata")
    pack = source.find("k_points_IBZ/monkhorst_pack")
    smearing = source.find("bands/smearing")
    if (pack is None or smearing is None or smearing.text != "fd"
            or float(smearing.get("degauss", "nan")) * 2 != 0.015
            or any(pack.get(f"nk{i}") != str(settings.mesh) or pack.get(f"k{i}") != "1"
                   for i in range(1, 4))
            or source.findtext("control_variables/calculation") != "scf"
            or source.findtext("dft/functional") != "PBE"
            or source.findtext("bands/occupations") != "smearing"
            or float(source.findtext("bands/tot_charge", "nan")) != 0.0
            or any(source.findtext(f"spin/{field}") != "false"
                   for field in ("lsda", "noncolin", "spinorbit"))):
        raise ValueError("PWSCF XML reported different grid or electronic conditions")
    cutoffs = (("basis/ecutwfc", settings.ecutwfc), ("basis/ecutrho", settings.ecutrho),
               ("electron_control/conv_thr", settings.scf_threshold))
    if any(not math.isclose(2 * float(source.findtext(path, "nan")), expected, rel_tol=1e-12)
           for path, expected in cutoffs):
        raise ValueError("PWSCF XML reported different cutoffs or SCF tolerance")
    cell, positions = geometry
    for stage in ("input", "output"):
        species = root.findall(f"{stage}/atomic_species/species")
        if (len(species) != 1 or species[0].get("name") != "Al"
                or species[0].findtext("pseudo_file") != pseudo_name):
            raise ValueError("PWSCF XML reported different atomic species or pseudopotential")
        structure = root.find(f"{stage}/atomic_structure")
        if structure is None or structure.get("nat") != str(len(positions)):
            raise ValueError("PWSCF XML reported a different atom count")
        atoms = structure.findall("atomic_positions/atom")
        if [atom.get("name") for atom in atoms] != ["Al"] * len(positions):
            raise ValueError("PWSCF XML reported different atom types")
        rows = [structure.findtext(f"cell/a{i}", "") for i in range(1, 4)]
        rows.extend(atom.text or "" for atom in atoms)
        for row, expected in zip(rows, (*cell, *positions), strict=True):
            values = [BOHR_ANGSTROM * float(value) for value in row.split()]
            if len(values) != 3 or any(not math.isclose(x, y, abs_tol=1e-8, rel_tol=0)
                                       for x, y in zip(values, expected, strict=True)):
                raise ValueError(f"PWSCF XML {stage} geometry differs from the frozen deck")


def read_result(xml, settings, pseudo_name, geometry):
    root = ET.parse(xml).getroot()
    creator = root.find("general_info/creator")
    if creator is None or creator.attrib.get("NAME") != "PWSCF" or "VERSION" not in creator.attrib:
        raise ValueError("missing PWSCF creator metadata")
    if root.findtext("exit_status") != "0" or root.findtext(
        "output/convergence_info/scf_conv/convergence_achieved"
    ) != "true":
        raise ValueError("PWSCF did not report successful SCF convergence")
    verify_xml_input(root, settings, pseudo_name, geometry)

    def finite(path):
        values = [float(token) for token in root.findtext(path, "").split()]
        if not values or any(not math.isfinite(value) for value in values):
            raise ValueError(f"missing or nonfinite PWSCF result at {path}")
        return values

    free, = finite("output/total_energy/etot")
    minus_ts, = finite("output/total_energy/demet")
    scf_error, = finite("output/convergence_info/scf_conv/scf_error")
    forces, stress = finite("output/forces"), finite("output/stress")
    if len(forces) != 12 or len(stress) != 9:
        raise ValueError("unexpected dimensions for the four-atom FCC label")
    force_scale = HARTREE_EV / BOHR_ANGSTROM
    # QE reports compression-positive stress. The exported convention is
    # tensile-positive dF/d(strain)/volume, as in ASE.
    stress_scale = -HARTREE_EV / BOHR_ANGSTROM**3 * EV_PER_ANGSTROM3_TO_GPA
    return {
        "pwscf_version": creator.attrib["VERSION"],
        "free_energy_ev": free * HARTREE_EV,
        "internal_energy_ev": (free - minus_ts) * HARTREE_EV,
        "smearing_minus_ts_ev": minus_ts * HARTREE_EV,
        "scf_error_ry": 2 * scf_error,
        "forces_ev_per_angstrom": [
            [forces[i + j] * force_scale for j in range(3)] for i in range(0, 12, 3)
        ],
        "stress_gpa_tensile_positive": [
            [stress[i + j] * stress_scale for j in range(3)] for i in range(0, 9, 3)
        ],
    }


def run_case(binary, pseudo, campaign, family, identifier, settings, timeout, *, structure=None):
    case = campaign / family / identifier
    case.mkdir(parents=True)
    (case / pseudo.name).symlink_to(pseudo)
    deck = case / "input.in"
    deck.write_text(input_deck(family, settings, pseudo.name, structure=structure), encoding="utf-8")
    stdout, stderr = case / "output.log", case / "stderr.log"
    start = time.monotonic()
    row = {"settings": asdict(settings), "data_directory": str(case.relative_to(campaign))}
    try:
        with stdout.open("xb") as out, stderr.open("xb") as err:
            process = subprocess.run(
                [str(binary), "-in", deck.name], cwd=case, stdin=subprocess.DEVNULL,
                stdout=out, stderr=err, timeout=timeout,
                env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
                check=False,
            )
        if process.returncode:
            raise ValueError(f"PWSCF returned status {process.returncode}")
        if "JOB DONE." not in stdout.read_text(encoding="utf-8"):
            raise ValueError("incomplete PWSCF stdout")
        schema = case / "scratch" / "al.save" / "data-file-schema.xml"
        geometry = STRUCTURES[family] if structure is None else structure
        row.update(read_result(schema, settings, pseudo.name, geometry))
        row["xml_sha256"] = sha256(schema)
    except (OSError, ValueError, ET.ParseError, subprocess.TimeoutExpired) as error:
        row["failure"] = str(error)
    row["wall_seconds"] = time.monotonic() - start
    row["input_sha256"] = sha256(deck)
    if stdout.is_file():
        row["stdout_sha256"] = sha256(stdout)
    (case / "result.json").write_text(json.dumps(row, indent=2, allow_nan=False), encoding="utf-8")
    return family, identifier, row


def convergence(results):
    def maximum_delta(reference, candidate, field):
        return max(
            abs(a - b)
            for row_a, row_b in zip(reference[field], candidate[field], strict=True)
            for a, b in zip(row_a, row_b, strict=True)
        )

    comparisons = {}
    for family, rows in results.items():
        comparisons[family] = {}
        reference = rows["high"]
        for name, candidate in rows.items():
            if name == "high":
                continue
            if "failure" in reference or "failure" in candidate:
                comparisons[family][name] = {"outcome": "inconclusive"}
                continue
            metrics = {
                "free_energy_ev_per_atom": abs(reference["free_energy_ev"] - candidate["free_energy_ev"]) / 4,
                "force_ev_per_angstrom": maximum_delta(reference, candidate, "forces_ev_per_angstrom"),
                "stress_gpa": maximum_delta(reference, candidate, "stress_gpa_tensile_positive"),
            }
            passed = all(value <= LIMITS[key] for key, value in metrics.items())
            comparisons[family][name] = {"metrics": metrics, "outcome": "passed" if passed else "failed"}
    return {"limits": LIMITS, "comparisons": comparisons}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pw_x", type=Path)
    parser.add_argument("pseudopotential", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    binary, pseudo, campaign = (
        args.pw_x.resolve(strict=True), args.pseudopotential.resolve(strict=True),
        args.output_directory.resolve(),
    )
    if sha256(pseudo) != AL_PSEUDO_SHA256:
        raise ValueError("pseudopotential does not match the frozen SSSP aluminium file")
    campaign.mkdir()
    timeout = 1_200
    manifest = {
        "pw_x_sha256": sha256(binary), "pseudopotential_sha256": AL_PSEUDO_SHA256,
        "settings": {name: asdict(settings) for name, settings in SETTINGS.items()},
        "limits": LIMITS, "structures": STRUCTURES, "maximum_parallel_cases": 2,
        "timeout_per_case_seconds": timeout,
    }
    (campaign / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    results = {family: {} for family in STRUCTURES}
    with ThreadPoolExecutor(max_workers=2) as work:
        futures = [
            work.submit(run_case, binary, pseudo, campaign, family, name, settings, timeout)
            for name, settings in SETTINGS.items()
            for family in STRUCTURES
        ]
        for future in futures:
            family, name, result = future.result()
            results[family][name] = result
            print(f"{family}/{name}: {'failed' if 'failure' in result else 'finished'}", flush=True)
    (campaign / "results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    report = convergence(results)
    (campaign / "convergence.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return int(any("failure" in row for family in results.values() for row in family.values()))


if __name__ == "__main__":
    raise SystemExit(main())
