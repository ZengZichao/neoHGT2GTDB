# Contributing

Contributions to the GTDB adaptation are welcome. This page describes the development environment, the test suites, documentation checks and the conventions for changing the command line, configuration and user guides.

## Development environment

```sh
conda create -n neoHGT-dev -c conda-forge python=3.11 pyyaml numpy scipy pandas scikit-learn matplotlib pytest
conda activate neoHGT-dev
conda install -c bioconda diamond blast
pip install -e .
```

The GTDB offline tests use only the KB-scale fixtures under `neoHGT/tests/data/GTDB/`; a full GTDB release is not required. Tests that need a release skip themselves when `GTDB_DIR` is not set.

`tools/env.sh` is a convenience wrapper for a workspace layout. It reads optional machine paths from `tools/env.local` (git-ignored). Do not commit absolute paths.

## Tests

Run the fast unit tests:

```sh
python -m pytest neoHGT/tests/test_util.py neoHGT/tests/test_util_gtdb.py neoHGT/tests/test_gtdb_core.py -q
```

Run the GTDB integration tests on the committed fixtures:

```sh
python -m pytest neoHGT/tests/test_gtdb_pipeline.py -q
```

Run the NCBI regression suite:

```sh
python -m pytest neoHGT/tests/test_search.py neoHGT/tests/test_analyze.py neoHGT/tests/test_database.py -q
```

The NCBI suite has pre-existing failures inherited from upstream; `ci/upstream_baseline_failures.txt` records the accepted set, and CI fails on any new failure. When `GTDB_DIR` points at a full release, the fixture-provenance guard also checks the committed fixtures against it:

```sh
python tools/verify_fixture_provenance.py --code . --gtdb-dir "$GTDB_DIR"
```

## Documentation checks

Run the documentation check before opening a pull request:

```sh
python tools/verify_docs.py .
```

It verifies relative links and in-repository anchors, checks that English documents contain no stray Chinese text, checks that shell variables used in fenced examples are defined in the same document, and rejects leftover internal working references. It accepts a repository root as its argument, so it can be run from any directory.

## Adding a CLI option

1. Add the option to the module's `arguments` table, with a clear help string, a `choices` list where applicable, and the correct destination attribute.
2. Add a test that passes each documented value to the real parser.
3. Document the option in `docs/cli-reference.md` and, when it affects users, in the GTDB guide and README.
4. If the option reads a configuration key, add the key to `neoHGT/config.yml` and document it in `docs/config-reference.md`.
5. Run the documentation check and the relevant tests.

## Adding a GTDB feature

- Keep the NCBI route unchanged. The regression suite and its recorded baseline are there to catch accidental changes.
- For a new file format or side table, add a provenance line and a reader that skips `#` lines.
- For a behaviour that users must know about, update both language versions of the GTDB guide and the README.
- Add an offline test using the KB-scale fixtures whenever possible.

## Documentation style

- User guides describe what the software does and how to use it. They do not record internal planning notes, debugging sessions or task IDs.
- Commands must be copy-pasteable. Define every environment variable before its first use, or use explicit paths.
- English and Chinese versions of the GTDB guide keep the same section structure and the same numbers.
- `docs/cli-reference.md` and `docs/config-reference.md` are maintained by hand against the shipped code and configuration; update them in the same change whenever an option, a value or a default changes.
- Relative links must resolve inside the repository. Run `python tools/verify_docs.py .` before opening a pull request.
- External links (NCBI, OneDrive, conda pages) are not checked by CI; check the URLs in the README and the GTDB guide before a release and replace dead links.

## Submitting changes

- Keep each change focused.
- Include the tests and documentation updates in the same change.
- Describe the user-visible behaviour in the pull request.
- Do not commit local paths, dataset files or generated caches.