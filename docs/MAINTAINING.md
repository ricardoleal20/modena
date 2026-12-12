# Maintaining MODENA

The maintainer and decision process are documented in
[GOVERNANCE.md](../GOVERNANCE.md). This guide covers routine repository upkeep
and release preparation. It does not publish packages or promise release dates.

## Review and merge

Keep changes focused and follow the [commit and PR title rules](../COMMIT_RULES.md).
The community workflow checks new pull request titles. Prefer squash merging
with the reviewed PR title; individual work-in-progress commits need not be
rewritten. Require a passing CI run for the exact commit being merged. Optional
GPU and MPI checks must report what ran and what skipped.

For numerical changes, review the independent reference, units, tolerances,
sampling limits, and affected validation claims. Update
[VALIDATED_SCOPE.md](VALIDATED_SCOPE.md) when the evidence or limitations change.
Keep historical results intact and attach fresh provenance to new measurements.

Do not combine a release with unrelated refactoring. Do not publish a version
whose documented installation path or package contents have not been checked.

## Repository settings

The public repository is <https://github.com/ricardoleal20/modena>, with `main`
as the default branch. The source uses MIT. Issue
templates and contribution files become active on GitHub after they reach the
default branch.

The following security settings were enabled and checked on 2026-10-23:

- Private vulnerability reporting, linked from [SECURITY.md](../SECURITY.md).
- Dependabot vulnerability alerts and automated security fixes.
- Secret scanning and secret push protection.

[Dependabot configuration](../.github/dependabot.yml) adds weekly version-update
checks for the root Cargo workspace, the standalone validation harness, Python,
and GitHub Actions after it reaches `main`. Review dependency updates with the
same numerical and compatibility checks as other changes. Compatible Cargo
updates are grouped per workspace, and Actions updates share one weekly PR.
Major Cargo updates remain separate. The Python policy avoids raising a minimum
that already admits the new version unless a compatibility or security reason
requires it. The numeric `dtolnay/rust-toolchain` ref is excluded from automatic
version bumps because it selects the declared Rust compiler floor; change that
floor deliberately in both Cargo metadata and CI.

Keep both Cargo lockfiles coherent when changing shared workspace dependencies.
The compiler-floor CI job builds the standalone validation harness as well as
the root workspace. Python distribution jobs verify Python 3.11 and 3.12,
including installation and import of the optional MCP tooling.

Branch protection on `main` requires a current pull request branch, resolved
conversations and eight CI checks. The active repository ruleset also requires
one code owner approval and dismisses stale reviews after a push. Check the
[current rules](https://github.com/ricardoleal20/modena/rules/22869153) and
[`CODEOWNERS`](../.github/CODEOWNERS) before requesting a review.

The required checks cover format, Clippy, Linux and macOS tests, Rust 1.90,
MPI, GPU and benchmark compilation. When renaming a job, update the required
check to match the exact name emitted by Actions. For MPI this is
`MPI backend (2 and 4 ranks)`.

## Release checklist

1. Review open regressions, the latest validation scope, dependency alerts, and
   the diff since the previous release. Record accepted limitations.
2. Update the workspace version in `Cargo.toml`, the Python version in
   `python/pyproject.toml` and `python/modena/__init__.py`, `CITATION.cff`, and
   `CHANGELOG.md`. Internal Cargo dependency versions and lockfiles must agree.
   Use the actual release date and preserve historical release records.
   Remove the previous version's `doi` from `CITATION.cff` when changing
   the version number.
3. Confirm that `LICENSE`, each distributable Rust crate's `LICENSE`, and
   `python/LICENSE` are byte-identical. Preserve third-party notices if future
   contributions include third-party material.
4. From the repository root, build and freeze the current `layout_step`
   example with its source hashes as described in the
   [B03 contract instructions](B03_PACKED_LAYOUT.md#required-actual-rust-executable-test).
   Use a fresh directory for each build. Export both paths for the benchmark
   tests, adjusting the directory below to match the frozen example. For ASE
   checks use the pinned Python environment from CI and set
   `MODENA_ASE_PYTHON` to its interpreter.

   ```sh
   cargo fmt --all -- --check
   cargo clippy --locked --workspace --all-targets -- -D warnings
   RAYON_NUM_THREADS=1 cargo test --locked --workspace
   cargo build --locked --release --workspace
   export MODENA_BINARY="$PWD/target/release/modena"
   export B03_LAYOUT_STEP_BINARY="$PWD/target/b03-contract-example/layout_step"
   export B03_LAYOUT_STEP_PROVENANCE="$PWD/target/b03-contract-example/provenance.json"
   python3 -m unittest discover -s python/modena/tests -v
   python3 -m unittest discover -s bench/tests -v
   cargo run --locked --release --bin modena -- check -i examples/argon_nve.toml
   ```

5. Run the compiler-floor, GPU, MPI, and numerical smoke checks defined in
   [CI](../.github/workflows/ci.yml). Confirm two and four real MPI ranks.
   On hardware, use `MODENA_REQUIRE_GPU=1` when running `gpu_resident` to fail
   if no adapter is available. Record any skipped hardware or optional ASE tests.
6. Build the Python sdist and wheel from `python/` with `python3 -m build` in an
   isolated environment containing the build frontend. Inspect both archives
   for `LICENSE` and metadata, install the wheel into a fresh environment,
   and import `modena` from outside the checkout. Verify a CLI-backed example
   separately: the Python wheel does not contain the Rust executable.
7. Use `cargo package --list -p modena-core`, and the equivalent commands for
   `modena-cli` and `modena-mcp`, to inspect the package README and MIT notice.
   Package from a clean commit for a release. If publishing to crates.io,
   validate and publish `modena-core` before packages that depend on it.
   Registry publication is a separate maintainer action; source availability
   does not imply that a package name or version is available on a registry.
8. Record toolchain, platform, exact commit, commands, results, skips, and
   validation limitations in a versioned release note under `docs/releases/`.
   Confirm the GitHub CI run for that commit, then tag and publish the release
   deliberately. Mark early development releases as prereleases.
9. After Zenodo archives the release, check that the record links to the
   correct GitHub tag. Add the version DOI to `CITATION.cff`, the README badge
   and the example citation in a follow-up PR. Keep the project DOI for
   citations covering all versions. Leave the published tag unchanged.

GitHub releases and registry uploads are separate steps. A successful local
check is not evidence that a package was uploaded or that hosted CI passed.

## Identity changes

Follow [DESIGN.md](../DESIGN.md). The visual system is proposed, and logo artwork
is deferred. Any future identity contribution should include editable sources,
accessible descriptions, and a preview covering light, dark, monochrome, and
small-size use. New images, fonts, datasets, and copied source need a known
redistribution license and any required notices before they are added.
