[English](README.md)（主）| **简体中文**

# neoHGT2GTDB: 🧬 基于 GTDB 参考框架的水平基因转移

> **这不是官方的 neoHGT / neoHGT2。** neoHGT2GTDB 是 [neoHGT2](https://github.com/cgneo/neoHGT) 的一个独立、非官方适配版本，在本仓库中维护。它未经上游作者或 [Qiyun lab](https://github.com/qiyunlab) 的认可，与其没有任何隶属关系，也不受其支持。官方项目仍位于 [cgneo/neoHGT](https://github.com/cgneo/neoHGT)；此处不使用任何官方 logo 或品牌标识。

**neoHGT2GTDB** 是对 [neoHGT2](https://github.com/cgneo/neoHGT) 的 GTDB 适配。它保留上游的 NCBI 路线、数据库下载器、搜索与分析流水线，并新增 GTDB 路线：从本地只读 [GTDB](https://gtdb.ecogenomic.org/) 发行版构建参考数据库，使用只追加映射清单记录合成 taxId，支持 GTDB 阶元与供体标签，并提供可选的 NCBI+GTDB 混合树。

命令行入口仍为 `neoHGT`，继承自上游，因此既有的 neoHGT/neoHGT2 脚本可以继续使用。GTDB 新增功能位于 `gtdb` 工具子命令和新的 `--source gtdb|hybrid` 数据库选项中。

**命名说明：** *仓库*和 *pip 发行包*名为 **neoHGT2GTDB**；*导入包*和 *命令*仍为 `neoHGT`。这是兼容性选择：文档示例和既有脚本都使用上游拼写。`pip install .` 会安装名为 `neoHGT2GTDB` 的发行包，它提供 `neoHGT` 命令和 `neoHGT` 包。

项目沿革：[HGTector](https://github.com/qiyunlab/HGTector) → neoHGT (v1) → [neoHGT2](https://github.com/cgneo/neoHGT) → **neoHGT2GTDB**（本仓库）。如需复现[上游论文](https://www.nature.com/articles/s41467-023-36487-z)中的结果，前一版本 neoHGT1 仍可在[这里](https://github.com/cgneo/neoHGT-v1)找到。继承自 neoHGT2 的 NCBI 路线问题建议报告到[上游 issue 跟踪器](https://github.com/cgneo/neoHGT/issues)；GTDB 适配中的问题请报告到本仓库的 issue 跟踪器。

## 目录

1. [概述](#概述)
2. [安装](#安装)
3. [GTDB 数据库](#gtdb-数据库)
4. [NCBI 数据库](#ncbi-数据库)
5. [编译](#编译)
6. [搜索](#搜索)
7. [分析](#分析)
8. [文档](#文档)
9. [引用](#引用)
10. [许可证](#许可证)

## 概述

**neoHGT2GTDB** 为感兴趣的物种预测水平/侧向基因转移（HGT）。与上游 [neoHGT](https://github.com/cgneo/neoHGT) 项目一样，它基于 Qiyun lab 开发的 [HGTector](https://github.com/qiyunlab/HGTector)。GTDB 路线在 GTDB 标准化、阶元完备的原核生物分类体系上重建参考框架，并可选择将 NCBI 树的顶端嫁接到 GTDB 树上。

两条路线共用同一套三阶段流程：构建参考数据库、将查询蛋白比对到该数据库、分析命中结果。[GTDB 指南](docs/GTDB-数据库.md)介绍了 GTDB 路线的专有行为、实测资源开销与已知限制。

## 安装

本项目完全使用 Python 3 编写。

1. 创建并激活 conda 环境：

   ```sh
   conda create -n neoHGT -c conda-forge python=3 pyyaml pandas matplotlib scikit-learn
   conda activate neoHGT
   ```

2. 从 bioconda 安装 DIAMOND。GTDB 路线已用 DIAMOND 2.1.10 测试。

   ```sh
   conda install -c bioconda diamond
   diamond version
   ```

3. 在本仓库的克隆目录中安装：

   ```sh
   conda activate neoHGT
   pip install .
   ```

若要安装上游项目，请使用 `pip install git+https://github.com/cgneo/neoHGT.git`。

### 卸载

```sh
conda remove -n neoHGT --all
```

注意：`bioconda` 是 conda *通道*，不是包。如需单独移除 DIAMOND，可运行 `conda remove -n neoHGT diamond`，或像上面那样删除整个环境。

## GTDB 数据库

GTDB 路线直接从**本地只读 GTDB 发行版**构建参考数据库。工具不下载任何内容：分类体系由 GTDB 的 `*_taxonomy_r220.tsv` 和 `*_metadata_r220.tsv` 转换而来，蛋白序列从每个基因组的 `.faa` 文件读取，每个合成 taxId 都记录在只追加映射清单中，以便多次重建之间保持 ID 稳定。

### 环境

未配置工作区时，输出可以放在任意位置；设置 `NEOHGT_ROOT` 后，工具会拒绝写入该根目录之外。无论是否设置工作区，只读的 GTDB 输入都不会被写入。以下示例使用这些变量：

```sh
export GTDB_DIR=/path/to/GTDB_r220
export NEOHGT_ROOT=/path/to/workspace
export NEOHGT_CACHE="$NEOHGT_ROOT/cache"
export NEOHGT_TMP="$NEOHGT_ROOT/tmp"
```

也可以加载项目自带的封装脚本；它会根据脚本自身位置推导代码目录：

```sh
export GTDB_DIR=/path/to/GTDB_r220
. /path/to/neoHGT2GTDB/tools/env.sh
```

该封装脚本还会读取 `tools/env.local`（已被 git 忽略），用于保存本机特定路径。

### 快速开始

```sh
# 0) 只读预检：识别布局并执行数据集自洽核对
#    n_checks 随数据集变化；r220 参考副本为 19
neoHGT gtdb probe --dir "$GTDB_DIR" \
  --out "$NEOHGT_CACHE/logs/layout_probe.json"

# 1) 建库：古菌每科一个代表基因组（约 564 个基因组）
neoHGT database --source gtdb --gtdb-dir "$GTDB_DIR" \
  --rank-sample family --domain archaea --seq-source local \
  --compile diamond --threads 16 \
  -o "$NEOHGT_CACHE/db/ar_family"

# 2) 搜索：DIAMOND 库已内嵌 GTDB taxId，staxids 可直接使用
diamond blastp --query sample.faa \
  --db "$NEOHGT_CACHE/db/ar_family/diamond/db" --threads 16 \
  --outfmt 6 qseqid sseqid pident evalue bitscore qcovhsp staxids \
  --max-target-seqs 25 --sensitive -o hits.tsv
neoHGT search -i sample.faa -m precomp -s hits.tsv \
  -t "$NEOHGT_CACHE/db/ar_family/taxdump" \
  -o "$NEOHGT_CACHE/search/sample"

# 3) 分析：使用 GTDB 阶元与官方供体标签
neoHGT analyze -i "$NEOHGT_CACHE/search/sample/sample.tsv" \
  -t "$NEOHGT_CACHE/db/ar_family/taxdump" \
  -o "$NEOHGT_CACHE/analyze/sample" \
  --self-rank genus --donor-rank genus --donor-label prefixed \
  --donor-ncbi-map yes
```

使用时请注意：

- GTDB ID 仅支持 DIAMOND；`makeblastdb` 不接受超过 50 个字符的序列 ID。
- `neoHGT search` 会以**追加**方式写入 `<output>/<sample>.tsv`，每次运行请使用新的 `-o` 目录。
- GTDB 模式下 `--fetch-enable no` 被强制启用，缺少 `staxids` 列的命中表默认会被拒绝。
- `--keep-faa drop` 会在建库成功后删除 `db.faa`；如需保留序列，请使用 `compress`。
- `--source hybrid` 将 NCBI 树的顶端嫁接到 GTDB 树上，但可搜索的序列仍只有 GTDB 蛋白。

### 延伸阅读

[中文 GTDB 指南](docs/GTDB-数据库.md)与[英文 GTDB 指南](docs/en/GTDB-database.md)涵盖[数据准备](docs/GTDB-数据库.md#数据准备)、[环境与工作区](docs/GTDB-数据库.md#环境与工作区)、[只读预检 probe](docs/GTDB-数据库.md#只读预检-probe)、[建库 database](docs/GTDB-数据库.md#建库-database)、[搜索 search](docs/GTDB-数据库.md#搜索-search)、[分析 analyze](docs/GTDB-数据库.md#分析-analyze)、[混合源 hybrid](docs/GTDB-数据库.md#混合源-hybrid)、[资源预算](docs/GTDB-数据库.md#资源预算)和[故障排查](docs/GTDB-数据库.md#故障排查)。

## NCBI 数据库

与 HGTector 相比，本项目继承的 neoHGT2 下载器修复了 HGTector 的一些已知问题，并使用多进程并行下载。

neoHGT2GTDB 保留上游的 `server.py`，它无需图形界面即可下载并安装 NCBI 数据库。`server.py` **仅支持 NCBI**：它获取预构建的 `hgtdb_20230102` 数据库，对 GTDB 一无所知。GTDB 或混合源数据库需要通过命令行构建，方法见 [GTDB 数据库](#gtdb-数据库)。

推荐手动下载数据库。

### 方式一：手动下载（内容最全面）

首先获取 `taxdump` 与 `prot.accession2taxid` 映射文件。

- 精简版 `taxdump`（解压后约 0.4 GB）：`https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.Z`
- 最新完整版 `taxdump`（解压后约 1.8 GB）：`https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.Z`
- 精简版 `prot.accession2taxid`（约 7 GB）：`https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.gz`
- 最新完整版 `prot.accession2taxid`（约 12 GB）：`https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz`

将链接粘贴到浏览器即可开始下载。

### 方式二：预构建数据库（省时）

[这个 OneDrive 链接](https://arizonastateu-my.sharepoint.com/personal/qzhu44_asurite_asu_edu/_layouts/15/onedrive.aspx?id=%2Fpersonal%2Fqzhu44%5Fasurite%5Fasu%5Fedu%2FDocuments%2FPublic%2FHGTector)提供预构建数据库。下载最新的 `hgtdb___.tar.xz` 文件后，可跳过下载与构建步骤，直接进入[编译](#编译)。

### 下载与构建

获得分类文件与 `prot.accession2taxid` 后，运行 `neoHGT database` 下载约 291,000 个基因组文件并构建 DIAMOND 数据库（约 90 GB），具体取决于所选类别。

```sh
neoHGT database -c bacteria,archaea,viral -o <FOLDER_NAME>
```

| 选项 | 说明 |
| --- | --- |
| `-c`, `--cats` | RefSeq 基因组类别，以逗号分隔：`archaea`、`bacteria`、`fungi`、`invertebrate`、`plant`、`protozoa`、`vertebrate_mammalian`、`vertebrate_other`、`viral`；也可用 `all` 表示全部类别，或用 `microbe` 表示 `archaea`、`bacteria`、`fungi` 与 `protozoa`（类别名源自 [NCBI RefSeq 数据库的文件夹名](https://ftp.ncbi.nlm.nih.gov/genomes/refseq/)） |
| `-o`, `--output` | 输出数据库目录 |

需要排除特定 taxId 等高级选项时，请参考 HGTector 的[数据库文档](https://github.com/qiyunlab/HGTector/blob/master/doc/database.md)。

当程序以下列输出结束时：

```text
✅ Done
Combined protein sequences written to db.faa.
```

即可继续手动编译。

### 已知问题：无效的 RefSeq 基因组类别

如果看到下面的错误，不必惊慌：

```text
ValueError: "___" is not a valid refseq genome category
```

这要么说明类别名称有误（例如 NCBI 服务器上不存在 `virus` 类别，应改用 `viral`），要么说明 NCBI 服务器暂时拒绝了连接。程序本身没有问题。

可用以下命令测试连接：

```sh
rsync --list-only --no-motd rsync://ftp.ncbi.nlm.nih.gov/genomes/refseq/
```

如果看到 `rsync: failed to connect to ftp.ncbi.nlm.nih.gov: Connection refused (61)` 和 `rsync error: error in socket IO (code 10)`，说明网络存在问题，很可能位于 NCBI 一侧。如果命令返回以 `drwxr-sr-x` 开头、后接 `lrwxrwxrwx` 等条目的列表，说明连接已恢复，可重新运行程序。

## 编译

编译只使用 DIAMOND，因为它经过优化且速度更快。

### 如果使用方式一

```sh
cd <DATABASE_DIRECTORY>
mkdir diamond
```

用你下载并解压好的文件替换标记为 `<‼️>` 的条目。确保这些文件都位于 `<DATABASE_DIRECTORY>` 根目录下。下面为便于阅读将命令拆成多行，实际执行时请保持为一行。

```sh
diamond makedb --threads 64 --in db.faa --taxonmap <‼️prot.accession2taxid.FULL> --taxonnodes <‼️taxdump>/nodes.dmp --taxonnames <‼️taxdump>/names.dmp --db diamond/db
```

### 如果使用方式二

1. 进入数据库目录：

   ```sh
   cd <DATABASE_DIRECTORY>
   ```

2. 生成映射文件：

   ```sh
   echo $'accession.version\ttaxid' | cat - <(zcat taxon.map.gz) > prot.accession2taxid.FULL
   ```

   如果看到 `zcat: can't stat: taxon.map.gz (taxon.map.gz.Z): No such file or directory`，请将 `taxon.map.gz` 重命名为 `taxon.map.gz.Z`。

3. 编译数据库：

   ```sh
   mkdir diamond
   diamond makedb --threads 64 --in db.faa --taxonmap prot.accession2taxid.FULL --taxonnodes taxdump/nodes.dmp --taxonnames taxdump/names.dmp --db diamond/db
   ```

## 搜索

推荐手动执行搜索，因为你将亲自运行 `diamond` 或 `blastp`。

1. 激活环境：

   ```sh
   conda activate neoHGT
   ```

2. 运行 DIAMOND：

   ```sh
   diamond blastp --query <input_file.faa> --db <diamond_db> --outfmt 6 qseqid sseqid pident evalue bitscore qcovhsp staxids > <output_directory>/result.txt
   ```

3. 转换命中结果：

   ```sh
   neoHGT search -i <input_file.faa> -m precomp -s <output_directory>/result.txt -t <taxdump_dir> -o <output_directory>
   ```

查看 `<output_directory>` 中的 `.tsv` 文件；若非空，继续[分析](#分析)。

### BLAST 备选方案

如果 `diamond` 无法使用，可改用 `blastp`（可在[这里](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html)下载）。请参照[这篇文章](https://www.ncbi.nlm.nih.gov/books/NBK569841/)构建 BLAST 数据库。

```sh
makeblastdb -parse_seqids -in db.faa -out <blast_db_path>/<name_of_db> -title <name_of_db> -taxid_map <taxon.map>
```

`taxon.map` 文件可通过以下命令获得：

```sh
gunzip -k taxon.map.gz
```

然后运行：

```sh
blastp -query <input_file.faa> -db <blast_db_path>/<name_of_db> -outfmt "6 qaccver saccver pident evalue bitscore qcovhsp staxids" > <output_directory>/result_blast.txt
neoHGT search -i <input_file.faa> -m precomp -s <output_directory>/result_blast.txt -t <taxdump_dir> -o <output_directory>
```

查看 `<output_directory>` 中的 `.tsv` 文件；若非空，继续[分析](#分析)。

### 一站式搜索

由于 DIAMOND 依赖升级存在已知兼容性问题，不建议使用一站式搜索：

```sh
neoHGT search -i <input_file.faa.gz> -o . -m diamond -p 32 -d <diamond_db> -t <taxdump_dir>
```

详情见 [HGTector 的 issue 页面](https://github.com/qiyunlab/HGTector/issues/114)。

## 分析

遵循上游 neoHGT，图形输出格式为 `.pdf` 而非 `.png`，以获得更高分辨率并便于发表。

```sh
neoHGT analyze -i <output.tsv> -t <taxdump_dir> -o <output_dir>
```

该命令会生成若干文件，其中最重要的是 `scatter.pdf`，也是整条流水线的主要输出。

如需满足发表级严谨性，可能需要完全控制 `--self-tax` 与 `--close-tax`；否则程序会自动推断。

```sh
neoHGT analyze -i <output.tsv> -t <taxdump_dir> -o <output_dir> --self-tax <NCBI Taxonomy ID> --close-tax <NCBI Taxonomy ID>
```

## 文档

用户文档提供中英两版：

| 文档 | 语言 | 内容 |
| --- | --- | --- |
| [README.md](README.md) | 英文 | 本页：安装、GTDB 快速开始、NCBI 路线 |
| [README.zh-CN.md](README.zh-CN.md) | 中文 | 本页的中文版本 |
| [docs/GTDB-数据库.md](docs/GTDB-数据库.md) | 中文 | 完整的 GTDB 指南 |
| [docs/en/GTDB-database.md](docs/en/GTDB-database.md) | 英文 | 完整的 GTDB 指南 |
| [docs/README.md](docs/README.md) | 英文 | 文档索引 |
| [docs/cli-reference.md](docs/cli-reference.md) | 英文 | 完整 CLI 选项参考 |
| [docs/config-reference.md](docs/config-reference.md) | 英文 | `config.yml` 参考 |
| [docs/troubleshooting.md](docs/troubleshooting.md) | 英文 | 常见问题与处理 |
| [CHANGELOG.md](CHANGELOG.md) | 英文 | 版本说明 |
| [CONTRIBUTING.md](CONTRIBUTING.md) | 英文 | 开发、测试与文档维护 |
| [CITATION.cff](CITATION.cff) | — | 机器可读的引用元数据 |

## 引用

### 上游论文

上游项目 neoHGT（v1）是作者在 LOB - Laboratoire d'Optique et Biosciences 实习期间的成果，该团队在 [Nature Communications](https://www.nature.com/articles/s41467-023-36487-z) 上发表了一篇论文；neoHGT2GTDB 将这项工作作为其科学基线与引用来源。

> Filée, J., Becker, H. F., Mellottee, L., Eddine, R. Z., Li, Z., Yin, W., Lambry, J.-C., Liebl, U., & Myllykallio, H. (2023, February 15). Bacterial origins of thymidylate metabolism in Asgard Archaea and Eukarya. Nature Communications. Retrieved February 18, 2023, from https://www.nature.com/articles/s41467-023-36487-z

### 参考文献

> Zhu Q, Kosoy M, Dittmar K. HGTector: [an automated method facilitating genome-wide discovery of putative horizontal gene transfers](https://bmcgenomics.biomedcentral.com/articles/10.1186/1471-2164-15-717). *BMC Genomics*. 2014. 15:717.

## 许可证

本仓库——非官方的 neoHGT2GTDB 适配——及其各上游项目均以 [BSD 3-clause](https://opensource.org/licenses/BSD-3-Clause) 许可证分发；完整[声明](LICENSE)载有每一条上游版权声明。

Copyright (c) 2026-, 曾子超 (Zeng Zichao, [ORCID 0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)) 以及 neoHGT2GTDB 的各位贡献者。

Copyright (c) 2023-, Zhihui LI.

Copyright (c) 2013-, [Qiyun Zhu](mailto:qiyunzhu@gmail.com) 和 [Katharina Dittmar](mailto:katharinad@gmail.com)——上游 HGTector 和 neoHGT 的作者，本项目正是从这两个项目衍生而来。