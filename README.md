English (primary) | [简体中文](README.zh-CN.md)

# neoHGT2GTDB: 🧬 Horizontal gene transfer on the GTDB reference frame

> **This is NOT the official neoHGT / neoHGT2.** neoHGT2GTDB is an independent, unofficial adaptation of [neoHGT2](https://github.com/cgneo/neoHGT), maintained in this repository. It is not endorsed by, affiliated with, or supported by the upstream author(s) or [Qiyun lab](https://github.com/qiyunlab). The official project remains at [cgneo/neoHGT](https://github.com/cgneo/neoHGT); no official logo or branding is used here.

**neoHGT2GTDB** is a GTDB-focused adaptation of [neoHGT2](https://github.com/cgneo/neoHGT). It keeps the upstream NCBI route, database downloader, search and analysis pipeline, and adds a GTDB route: reference databases built from a local, read-only [GTDB](https://gtdb.ecogenomic.org/) release, synthetic taxIds recorded in an append-only mapping manifest, GTDB ranks and donor labels, and an optional hybrid NCBI+GTDB tree.

The command-line entry point stays `neoHGT`, inherited from upstream, so existing neoHGT/neoHGT2 scripts keep working. GTDB additions live under the `gtdb` utility subcommands and the `--source gtdb|hybrid` database option.

**Naming:** the *repository* and the *pip distribution* are named **neoHGT2GTDB**; the *import package* and the *command* remain `neoHGT`. This is a compatibility choice: documented examples and existing scripts use the upstream spelling. `pip install .` installs a distribution called `neoHGT2GTDB` that provides the `neoHGT` command and the `neoHGT` package.

Project lineage: [HGTector](https://github.com/qiyunlab/HGTector) → neoHGT (v1) → [neoHGT2](https://github.com/cgneo/neoHGT) → **neoHGT2GTDB** (this repository). To reproduce the results of the [upstream publication](https://www.nature.com/articles/s41467-023-36487-z), the previous version neoHGT1 is available [here](https://github.com/cgneo/neoHGT-v1). Bugs in the NCBI route inherited from neoHGT2 are best reported in [upstream's issue tracker](https://github.com/cgneo/neoHGT/issues); bugs in the GTDB adaptation belong in this repository's issue tracker.

## Contents

1. [Overview](#overview)
2. [Installation](#installation)
3. [GTDB database](#gtdb-database)
4. [NCBI database](#ncbi-database)
5. [Compiling](#compiling)
6. [Search](#search)
7. [Analyze](#analyze)
8. [Documentation](#documentation)
9. [Citation](#citation)
10. [License](#license)

## Overview

**neoHGT2GTDB** predicts horizontal/lateral gene transfer (HGT) for species of interest. Like the upstream [neoHGT](https://github.com/cgneo/neoHGT) project it descends from, it is based on [HGTector](https://github.com/qiyunlab/HGTector) developed by Qiyun lab. The GTDB route rebuilds the reference frame on GTDB's standardized, rank-complete prokaryotic taxonomy and optionally grafts the top of the NCBI tree onto it.

Both routes share the same three-stage workflow: build a reference database, search query proteins against it, and analyse the hits. The [GTDB guide](docs/en/GTDB-database.md) documents GTDB-specific behaviour, measured resource use and known limitations.

## Installation

The project is written entirely in Python 3.

1. Create and activate a conda environment:

   ```sh
   conda create -n neoHGT -c conda-forge python=3 pyyaml pandas matplotlib scikit-learn
   conda activate neoHGT
   ```

2. Install DIAMOND from bioconda. The GTDB route has been tested with DIAMOND 2.1.10.

   ```sh
   conda install -c bioconda diamond
   diamond version
   ```

3. From a clone of this repository, install the package:

   ```sh
   conda activate neoHGT
   pip install .
   ```

To install the upstream project instead, use `pip install git+https://github.com/cgneo/neoHGT.git`.

### Uninstall

```sh
conda remove -n neoHGT --all
```

Note: `bioconda` is a conda *channel*, not a package. To remove DIAMOND separately, run `conda remove -n neoHGT diamond`, or delete the whole environment as above.

## GTDB database

The GTDB route builds a reference database directly from a **local, read-only GTDB release**. Nothing is downloaded: taxonomy is converted from GTDB's `*_taxonomy_r220.tsv` and `*_metadata_r220.tsv`, protein sequences are read from the per-genome `.faa` files, and every synthetic taxId is recorded in an append-only mapping manifest so IDs stay stable across rebuilds.

### Environment

Outputs may live anywhere unless a workspace is configured. Setting `NEOHGT_ROOT` makes the tool refuse writes outside that root; the read-only GTDB input is never written to either way. The examples below use these variables:

```sh
export GTDB_DIR=/path/to/GTDB_r220
export NEOHGT_ROOT=/path/to/workspace
export NEOHGT_CACHE="$NEOHGT_ROOT/cache"
export NEOHGT_TMP="$NEOHGT_ROOT/tmp"
```

Alternatively, source the bundled wrapper, which derives the code directory from its own location:

```sh
export GTDB_DIR=/path/to/GTDB_r220
. /path/to/neoHGT2GTDB/tools/env.sh
```

The wrapper also honours `tools/env.local` (git-ignored) for machine-specific paths.

### Quick start

```sh
# 0) Read-only preflight: layout detection and dataset self-checks.
#    n_checks is dataset-dependent; on the r220 reference copy it is 19.
neoHGT gtdb probe --dir "$GTDB_DIR" \
  --out "$NEOHGT_CACHE/logs/layout_probe.json"

# 1) Build: one representative genome per family, archaea (~564 genomes)
neoHGT database --source gtdb --gtdb-dir "$GTDB_DIR" \
  --rank-sample family --domain archaea --seq-source local \
  --compile diamond --threads 16 \
  -o "$NEOHGT_CACHE/db/ar_family"

# 2) Search: the DIAMOND database carries GTDB taxIds, so staxids comes out directly
diamond blastp --query sample.faa \
  --db "$NEOHGT_CACHE/db/ar_family/diamond/db" --threads 16 \
  --outfmt 6 qseqid sseqid pident evalue bitscore qcovhsp staxids \
  --max-target-seqs 25 --sensitive -o hits.tsv
neoHGT search -i sample.faa -m precomp -s hits.tsv \
  -t "$NEOHGT_CACHE/db/ar_family/taxdump" \
  -o "$NEOHGT_CACHE/search/sample"

# 3) Analyze with GTDB ranks and official donor labels
neoHGT analyze -i "$NEOHGT_CACHE/search/sample/sample.tsv" \
  -t "$NEOHGT_CACHE/db/ar_family/taxdump" \
  -o "$NEOHGT_CACHE/analyze/sample" \
  --self-rank genus --donor-rank genus --donor-label prefixed \
  --donor-ncbi-map yes
```

Keep in mind:

- Only DIAMOND is supported with GTDB IDs; `makeblastdb` rejects sequence IDs longer than 50 characters.
- `neoHGT search` **appends** to `<output>/<sample>.tsv`. Use a fresh `-o` directory per run.
- In GTDB mode, `--fetch-enable no` is forced and a hit table without a `staxids` column is rejected by default.
- `--keep-faa drop` deletes `db.faa` after a successful build; use `compress` to retain the sequences.
- `--source hybrid` grafts the top of the NCBI tree onto the GTDB tree, but searchable sequences are still GTDB proteins only.

### Further reading

The [English GTDB guide](docs/en/GTDB-database.md) and the [Chinese GTDB guide](docs/GTDB-数据库.md) cover [data preparation](docs/en/GTDB-database.md#data-preparation), [environment and workspace](docs/en/GTDB-database.md#environment-and-workspace), [probe](docs/en/GTDB-database.md#read-only-preflight-probe), [database builds](docs/en/GTDB-database.md#building-a-database), [search](docs/en/GTDB-database.md#search), [analyze](docs/en/GTDB-database.md#analyze), [hybrid mode](docs/en/GTDB-database.md#hybrid-mode), [resource budgets](docs/en/GTDB-database.md#resource-budgets) and [troubleshooting](docs/en/GTDB-database.md#troubleshooting).

## NCBI database

Compared with HGTector, the neoHGT2 downloader inherited by this project fixes several known HGTector bugs and downloads files in parallel with multiple processes.

neoHGT2GTDB keeps the upstream `server.py`, which downloads and installs the NCBI database without a graphical user interface. `server.py` is **NCBI-only**: it fetches the prebuilt `hgtdb_20230102` database and knows nothing about GTDB. A GTDB or hybrid database is built from the command line as described under [GTDB database](#gtdb-database).

Downloading the database manually is the recommended approach.

### Option 1: Manual download (comprehensive)

First, obtain a `taxdump` and a `prot.accession2taxid` mapping.

- Compact `taxdump` (about 0.4 GB unpacked): `https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.Z`
- Full, latest `taxdump` (about 1.8 GB unpacked): `https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.Z`
- Compact `prot.accession2taxid` (about 7 GB): `https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.gz`
- Full, latest `prot.accession2taxid` (about 12 GB): `https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz`

Paste a URL into your browser to start the download.

### Option 2: Prebuilt database (time-saving)

A prebuilt database is available at [this OneDrive link](https://arizonastateu-my.sharepoint.com/personal/qzhu44_asurite_asu_edu/_layouts/15/onedrive.aspx?id=%2Fpersonal%2Fqzhu44%5Fasurite%5Fasu%5Fedu%2FDocuments%2FPublic%2FHGTector). Download the latest `hgtdb___.tar.xz` file to skip the download and build steps and go directly to [Compiling](#compiling).

### Downloading and building

After obtaining the taxonomy files and `prot.accession2taxid`, run `neoHGT database` to download around 291,000 genome files and build the DIAMOND database (about 90 GB), depending on the categories you choose.

```sh
neoHGT database -c bacteria,archaea,viral -o <FOLDER_NAME>
```

| Option | Description |
| --- | --- |
| `-c`, `--cats` | RefSeq genome categories, comma-separated: `archaea`, `bacteria`, `fungi`, `invertebrate`, `plant`, `protozoa`, `vertebrate_mammalian`, `vertebrate_other`, `viral`, or `all` for all categories, or `microbe` for `archaea`, `bacteria`, `fungi` and `protozoa` (derived from the [folder names of the NCBI RefSeq database](https://ftp.ncbi.nlm.nih.gov/genomes/refseq/)) |
| `-o`, `--output` | Output database directory |

For advanced options such as excluding specific taxIds, refer to HGTector's [Database](https://github.com/qiyunlab/HGTector/blob/master/doc/database.md) documentation.

When the program finishes with:

```text
✅ Done
Combined protein sequences written to db.faa.
```

you can proceed to manual compiling.

### Known issue: invalid RefSeq genome category

Do not panic if you see an error like this:

```text
ValueError: "___" is not a valid refseq genome category
```

It means either that the category name is wrong (for example, `virus` does not exist on the NCBI server; use `viral` instead) or that the NCBI server has temporarily refused the connection. The program itself is fine.

Test your connection with:

```sh
rsync --list-only --no-motd rsync://ftp.ncbi.nlm.nih.gov/genomes/refseq/
```

If you see `rsync: failed to connect to ftp.ncbi.nlm.nih.gov: Connection refused (61)` and `rsync error: error in socket IO (code 10)`, there is a network problem, likely on the NCBI side. If the command returns a list starting with `drwxr-sr-x` followed by entries such as `lrwxrwxrwx`, the connection is restored and you can rerun the program.

## Compiling

Only DIAMOND is used for compiling, because it is optimized and faster.

### If you used Option 1

```sh
cd <DATABASE_DIRECTORY>
mkdir diamond
```

Replace the entries marked `<‼️>` with the files you downloaded and extracted. Keep all files under the root of `<DATABASE_DIRECTORY>`. The command is split over lines here for clarity; in practice keep it on one line.

```sh
diamond makedb --threads 64 --in db.faa --taxonmap <‼️prot.accession2taxid.FULL> --taxonnodes <‼️taxdump>/nodes.dmp --taxonnames <‼️taxdump>/names.dmp --db diamond/db
```

### If you used Option 2

1. Enter the database directory:

   ```sh
   cd <DATABASE_DIRECTORY>
   ```

2. Build the mapping file:

   ```sh
   echo $'accession.version\ttaxid' | cat - <(zcat taxon.map.gz) > prot.accession2taxid.FULL
   ```

   If you see `zcat: can't stat: taxon.map.gz (taxon.map.gz.Z): No such file or directory`, rename `taxon.map.gz` to `taxon.map.gz.Z`.

3. Compile the database:

   ```sh
   mkdir diamond
   diamond makedb --threads 64 --in db.faa --taxonmap prot.accession2taxid.FULL --taxonnodes taxdump/nodes.dmp --taxonnames taxdump/names.dmp --db diamond/db
   ```

## Search

The manual approach is considered safer because you run `diamond` or `blastp` yourself.

1. Activate the environment:

   ```sh
   conda activate neoHGT
   ```

2. Run DIAMOND:

   ```sh
   diamond blastp --query <input_file.faa> --db <diamond_db> --outfmt 6 qseqid sseqid pident evalue bitscore qcovhsp staxids > <output_directory>/result.txt
   ```

3. Convert the hits:

   ```sh
   neoHGT search -i <input_file.faa> -m precomp -s <output_directory>/result.txt -t <taxdump_dir> -o <output_directory>
   ```

Check the `.tsv` file in `<output_directory>`; if it is non-empty, proceed to [Analyze](#analyze).

### BLAST alternative

If `diamond` does not work, use `blastp` (download it [here](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html)). Compile a BLAST database following [this article](https://www.ncbi.nlm.nih.gov/books/NBK569841/).

```sh
makeblastdb -parse_seqids -in db.faa -out <blast_db_path>/<name_of_db> -title <name_of_db> -taxid_map <taxon.map>
```

Obtain `taxon.map` with:

```sh
gunzip -k taxon.map.gz
```

Then run:

```sh
blastp -query <input_file.faa> -db <blast_db_path>/<name_of_db> -outfmt "6 qaccver saccver pident evalue bitscore qcovhsp staxids" > <output_directory>/result_blast.txt
neoHGT search -i <input_file.faa> -m precomp -s <output_directory>/result_blast.txt -t <taxdump_dir> -o <output_directory>
```

Check the `.tsv` file in `<output_directory>`; if it is non-empty, proceed to [Analyze](#analyze).

### One-step search

The one-step search is not recommended because of a known compatibility bug caused by a DIAMOND dependency upgrade:

```sh
neoHGT search -i <input_file.faa.gz> -o . -m diamond -p 32 -d <diamond_db> -t <taxdump_dir>
```

For details, see [HGTector's issue page](https://github.com/qiyunlab/HGTector/issues/114).

## Analyze

Following upstream neoHGT, the graph output format is `.pdf` rather than `.png`, for better resolution and publication.

```sh
neoHGT analyze -i <output.tsv> -t <taxdump_dir> -o <output_dir>
```

This generates several files; the most important is `scatter.pdf`, the main output of the pipeline.

For publication-grade rigour you may want full control of `--self-tax` and `--close-tax`; otherwise the program infers them.

```sh
neoHGT analyze -i <output.tsv> -t <taxdump_dir> -o <output_dir> --self-tax <NCBI Taxonomy ID> --close-tax <NCBI Taxonomy ID>
```

## Documentation

The user documentation is available in both English and Chinese:

| Document | Language | Contents |
| --- | --- | --- |
| [README.md](README.md) | English | This page: installation, GTDB quick start, NCBI route |
| [README.zh-CN.md](README.zh-CN.md) | Chinese | Chinese version of this page |
| [docs/GTDB-数据库.md](docs/GTDB-数据库.md) | Chinese | Complete GTDB guide |
| [docs/en/GTDB-database.md](docs/en/GTDB-database.md) | English | Complete GTDB guide |
| [docs/README.md](docs/README.md) | English | Documentation index |
| [docs/cli-reference.md](docs/cli-reference.md) | English | Complete CLI option reference |
| [docs/config-reference.md](docs/config-reference.md) | English | `config.yml` reference |
| [docs/troubleshooting.md](docs/troubleshooting.md) | English | Common problems and fixes |
| [CHANGELOG.md](CHANGELOG.md) | English | Release notes |
| [CONTRIBUTING.md](CONTRIBUTING.md) | English | Development, tests and documentation maintenance |
| [CITATION.cff](CITATION.cff) | — | Machine-readable citation metadata |

## Citation

### Upstream publication

The upstream project neoHGT (v1) was a result of the author's internship at LOB - Laboratoire d'Optique et Biosciences, where the team published a paper in [Nature Communications](https://www.nature.com/articles/s41467-023-36487-z); neoHGT2GTDB keeps that work as its scientific baseline and citation.

> Filée, J., Becker, H. F., Mellottee, L., Eddine, R. Z., Li, Z., Yin, W., Lambry, J.-C., Liebl, U., & Myllykallio, H. (2023, February 15). Bacterial origins of thymidylate metabolism in Asgard Archaea and Eukarya. Nature Communications. Retrieved February 18, 2023, from https://www.nature.com/articles/s41467-023-36487-z

### Works cited

> Zhu Q, Kosoy M, Dittmar K. HGTector: [an automated method facilitating genome-wide discovery of putative horizontal gene transfers](https://bmcgenomics.biomedcentral.com/articles/10.1186/1471-2164-15-717). *BMC Genomics*. 2014. 15:717.

## License

This repository — the unofficial neoHGT2GTDB adaptation — and its upstream projects are distributed under the [BSD 3-clause](https://opensource.org/licenses/BSD-3-Clause) license; see the full [statement](LICENSE), which carries every upstream copyright notice.

Copyright (c) 2026-, 曾子超 (Zeng Zichao, [ORCID 0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)) and the neoHGT2GTDB contributors.

Copyright (c) 2023-, Zhihui LI.

Copyright (c) 2013-, [Qiyun Zhu](mailto:qiyunzhu@gmail.com) and [Katharina Dittmar](mailto:katharinad@gmail.com) — authors of upstream HGTector and neoHGT, from which this project derives.