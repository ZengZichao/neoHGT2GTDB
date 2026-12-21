# Documentation index

This directory contains the user manuals for neoHGT2GTDB. Start with the README for installation and a quick tour; use the GTDB guide for complete coverage of the GTDB route.

## User documentation

| File | Language | Audience | Contents |
| --- | --- | --- | --- |
| [`../README.md`](../README.md) | English | First-time users | Installation, GTDB quick start, NCBI route, search and analysis |
| [`../README.zh-CN.md`](../README.zh-CN.md) | Chinese | First-time users | Chinese version of the README |
| [`GTDB-数据库.md`](GTDB-数据库.md) | Chinese | GTDB users | Complete GTDB guide: data preparation, probe, build, search, analyze, hybrid mode, budgets, limitations, troubleshooting |
| [`en/GTDB-database.md`](en/GTDB-database.md) | English | GTDB users | English version of the complete GTDB guide |
| [`cli-reference.md`](cli-reference.md) | English | All users | Every command-line option, grouped by sub-command |
| [`config-reference.md`](config-reference.md) | English | All users | `config.yml` keys and defaults |
| [`troubleshooting.md`](troubleshooting.md) | English | All users | Common errors and fixes |
| [`../CHANGELOG.md`](../CHANGELOG.md) | English | All users | Release notes |
| [`../CONTRIBUTING.md`](../CONTRIBUTING.md) | English | Contributors | Development setup, tests and documentation maintenance |
| [`../CITATION.cff`](../CITATION.cff) | — | All users | Machine-readable citation metadata |

## Documentation conventions

- **Code is authoritative.** `docs/cli-reference.md` and `docs/config-reference.md` are maintained by hand against the shipped argument tables and `neoHGT/config.yml`. If a reference page and `neoHGT <sub-command> --help` disagree, the parser is correct; update the page in the same change.
- **Bilingual parity.** The English and Chinese GTDB guides keep the same section structure, command examples and measured numbers. Update both versions together.
- **Executable examples.** Commands must be copy-pasteable. Define every environment variable before its first use, or use an explicit placeholder path.
- **No process notes.** User documentation describes what the software does and how to use it; pull requests and internal working notes belong in the issue or review discussion, not in these files.
- **Links.** Relative links must resolve inside the repository. Run the documentation check before submitting a change:

  ```sh
  python tools/verify_docs.py .
  ```

  External links (NCBI, OneDrive, conda pages) are not checked by CI; verify them manually before a release and replace dead links.

## What CI checks

| Check | Where |
| --- | --- |
| Relative links, in-repository anchors, language of English documents, shell variables in examples, internal-reference leftovers | `tools/verify_docs.py` |
| GTDB fixture provenance | `tools/verify_fixture_provenance.py` |
| NCBI regression against the recorded baseline | `pytest` + `ci/upstream_baseline_failures.txt` |
| Read-only GTDB input guard | CI workspace check |
| External URL status (advisory; hosts may rate-limit) | `tools/check_external_links.py` |