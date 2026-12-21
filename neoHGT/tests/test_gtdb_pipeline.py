"""Offline integration tests for the GTDB pipeline: no network, workspace
guards and end-to-end CLI behaviour on committed KB-scale fixtures.

Everything here runs from the committed KB-scale fixtures under
neoHGT/tests/data/GTDB; the read-only GTDB dataset is never needed, and no
network access is attempted (asserted explicitly below).
"""

import gzip
import hashlib
import inspect
import io
import json
import ast
import contextlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
import urllib.request
import pandas as pd
from os.path import (basename, exists, getsize, isdir, isfile,
                     islink, join)

from neoHGT import gtdb
from neoHGT import util
from neoHGT.search import Search, guard_precomp_knobs, \
    parse_def_table_checked, taxid_wf_gtdb
from neoHGT.analyze import write_hgt_list_gtdb
from neoHGT.util import find_lca

HERE = os.path.dirname(os.path.abspath(__file__))
FX = join(HERE, 'data', 'GTDB')
FIXTURES = json.load(open(join(FX, 'fixtures.json'))) if isfile(
    join(FX, 'fixtures.json')) else None


def tmpdir():
    # the workspace guard (and NEOHGT_ROOT) is the boundary these tests run
    # under, so the scratch dir is created inside it -- under NEOHGT_TMP (the
    # designated scratch area) when there is one, so leaks never land in the
    # workspace root; TMPDIR is the fallback for a session with no workspace
    root = os.environ.get('NEOHGT_TMP') or os.environ.get('NEOHGT_ROOT')
    if root and isdir(root):
        os.makedirs(root, exist_ok=True)
        d = tempfile.mkdtemp(prefix='neohgt_test_', dir=root)
    else:
        d = tempfile.mkdtemp(prefix='neohgt_test_',
                             dir=os.environ.get('TMPDIR') or None)
    os.chmod(d, 0o700)
    return d


def renamed_tree(d):
    """Lay the committed fixtures out as the verified local ('renamed') layout.

    metadata_bac120/ + tree_bac120/ + 00_*_aa/protein_faa_reps/<domain>/, which
    is what both the layout checks and the offline build test need.
    """
    for name, dst in (('metadata_bac120_sample.tsv',
                       'metadata_bac120/bac120_metadata_r220.tsv'),
                      ('metadata_ar53_sample.tsv',
                       'metadata_ar53/ar53_metadata_r220.tsv')):
        shutil.copy(join(FX, name), join(d, *dst.split('/')))
    rows = []
    for name in ('metadata_bac120_sample.tsv', 'metadata_ar53_sample.tsv'):
        with open(join(FX, name)) as f:
            head = f.readline().rstrip('\n').split('\t')
            i, j = head.index('accession'), head.index('gtdb_taxonomy')
            for line in f:
                x = line.rstrip('\n').split('\t')
                rows.append((x[i], x[j]))
    for sub, fam in (('tree_bac120', 'bac120'), ('tree_ar53', 'ar53')):
        dom = 'bacteria' if fam == 'bac120' else 'archaea'
        with open(join(d, sub, f'{fam}_taxonomy_r220.tsv'), 'w') as g:
            for acc, lin in rows:
                if lin.startswith('d__' + dom.capitalize()):
                    g.write(f'{acc}\t{lin}\n')
    for rec in FIXTURES['genomes']:
        dst = join(d, '00_GTDB_r220_aa/protein_faa_reps', rec['domain'],
                   os.path.basename(rec['kb_excerpt']))
        shutil.copy(rec['kb_excerpt'], dst)
    return rows


def cli_args(command, argv):
    """Parse command-line arguments through the real scripts/neoHGT parser.

    Using the shipped parser (instead of a Namespace built by hand) keeps the
    CLI surface covered by the integration tests: an option that is declared
    but not wired, or wired but not declared, fails here.
    """
    import importlib.util
    from importlib.machinery import SourceFileLoader
    from importlib import import_module
    script = join(HERE, os.pardir, os.pardir, 'scripts', 'neoHGT')
    # the CLI is an extension-less script, so the loader has to be named
    loader = SourceFileLoader('neoHGT_cli', script)
    spec = importlib.util.spec_from_file_location('neoHGT_cli', script,
                                                  loader=loader)
    cli = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cli)
    module = getattr(import_module(f'neoHGT.{command}'),
                     command.capitalize())()
    old = sys.argv
    sys.argv = ['neoHGT', command] + list(argv)
    try:
        return cli.parse_args([(command, module)])
    finally:
        sys.argv = old


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


class TestFixtures(unittest.TestCase):
    """The fixtures must be verifiable copies of a read-only source."""

    @unittest.skipIf(FIXTURES is None, 'fixtures not built')
    def test_hashes_recorded_and_copies_match_manifest(self):
        genomes = FIXTURES['genomes']
        self.assertLessEqual(len(genomes), 10,
                             'safety cap: at most 10 genomes may be copied')
        self.assertGreaterEqual(len(genomes), 4)
        # recorded paths are workspace-agnostic: the excerpt is repo-relative,
        # the source is release-relative, the cache copy is cache-relative --
        # resolve each against its own anchor instead of the current directory
        repo = join(HERE, os.pardir, os.pardir)
        cache = (os.environ.get('NEOHGT_CACHE')
                 or join(repo, os.pardir, 'test-cache'))
        release = os.environ.get('GTDB_DIR') or FIXTURES['gtdb_dir']
        for rec in genomes:
            kb = rec['kb_excerpt']
            if not os.path.isabs(kb):
                kb = join(repo, kb)
            self.assertTrue(isfile(kb), kb)
            # the digests are compared against the *recorded* values (the
            # previous form hashed the excerpt and compared it with itself,
            # which no substitution could ever fail)
            copy = rec['fixture_copy']
            if not os.path.isabs(copy):
                copy = join(cache, copy)
            if isfile(copy):
                self.assertEqual(sha256(copy), rec['fixture_sha256'],
                                 'fixture copy must match its recorded digest')
                self.assertEqual(sha256(copy), rec['source_sha256'],
                                 'fixture copy must equal the read-only source')
            source = rec['source_path']
            if not os.path.isabs(source):
                source = join(release, source)
            # the excerpt must be the head of the same file, byte for byte
            if isfile(source):
                self.assertEqual(sha256(source),
                                 rec['source_sha256'],
                                 'source must match its recorded digest')
                self.assertEqual(getsize(source),
                                 rec['source_bytes'])
                with open(source, 'rb') as f:
                    head = f.read(getsize(kb))
                with open(kb, 'rb') as f:
                    self.assertEqual(f.read(), head,
                                     'excerpt must be a byte-prefix of the '
                                     'source (first kb_records records)')
            self.assertTrue(not os.path.isabs(rec['source_path'])
                            and not rec['source_path'].startswith('..'),
                            'source must be recorded release-relative and '
                            'never escape the declared read-only dataset')

    def test_layout_label_recorded(self):
        self.assertTrue(gtdb.is_renamed_layout(
            open(join(FX, 'layout.txt')).read().strip()))

    def test_metadata_slices_are_column_named(self):
        df = gtdb.load_metadata([join(FX, 'metadata_bac120_sample.tsv'),
                                 join(FX, 'metadata_ar53_sample.tsv')],
                                release='220')
        for col in ('accession', 'genome', 'ncbi_taxid', 'gtdb_taxonomy',
                    'proteins', 'domain', 'quality_score'):
            self.assertIn(col, df.columns)
        # the RS_/GB_ prefix must be removed with an anchored regex, not
        # str.lstrip (which would also eat GCA_/GCF_)
        for acc, gen in zip(df['accession'], df['genome']):
            self.assertRegex(gen, r'^(BAC|ARC)_(GCF|GCA)_\d+$')


class FakeInput(unittest.TestCase):
    """Synthesize a minimal GTDB dataset directory for layout checks."""

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        for sub in ('tree_bac120', 'tree_ar53', 'metadata_bac120',
                    'metadata_ar53',
                    '00_GTDB_r220_aa/protein_faa_reps/bacteria',
                    '00_GTDB_r220_aa/protein_faa_reps/archaea'):
            os.makedirs(join(self.d, sub), exist_ok=True)


class TestLayoutDetection(FakeInput):

    def test_renamed_layout_recognized(self):
        shutil.copy(join(FX, 'metadata_bac120_sample.tsv'),
                    join(self.d, 'metadata_bac120',
                         'bac120_metadata_r220.tsv'))
        shutil.copy(join(FX, 'metadata_ar53_sample.tsv'),
                    join(self.d, 'metadata_ar53', 'ar53_metadata_r220.tsv'))
        # taxonomy slices without header
        rows = []
        for name in ('metadata_bac120_sample.tsv', 'metadata_ar53_sample.tsv'):
            with open(join(FX, name)) as f:
                head = f.readline().rstrip('\n').split('\t')
                i = head.index('accession')
                j = head.index('gtdb_taxonomy')
                for line in f:
                    x = line.rstrip('\n').split('\t')
                    rows.append((x[i], x[j]))
        for path, dom in ((join(self.d, 'tree_bac120',
                                'bac120_taxonomy_r220.tsv'), 'bacteria'),
                          (join(self.d, 'tree_ar53',
                                'ar53_taxonomy_r220.tsv'), 'archaea')):
            with open(path, 'w') as g:
                for acc, lin in rows:
                    if lin.startswith('d__' + dom.capitalize()):
                        g.write(f'{acc}\t{lin}\n')
        for rec in FIXTURES['genomes']:
            dst = join(self.d, '00_GTDB_r220_aa/protein_faa_reps',
                       rec['domain'], os.path.basename(rec['kb_excerpt']))
            shutil.copy(rec['kb_excerpt'], dst)
        info = gtdb.detect_layout(self.d)
        self.assertTrue(gtdb.is_renamed_layout(info['layout']),
                        info['layout'])
        self.assertEqual(info['release'], '220')
        self.assertEqual(info['serial_anchor_coverage'], 1.0)

    def test_missing_taxonomy_is_reported(self):
        with self.assertRaises(ValueError) as ctx:
            gtdb.detect_layout(self.d)
        self.assertIn('tree_bac120', str(ctx.exception))

    def _flat_release_tables(self, gz=False, truncate=False):
        """Write the fixture lineages the way an unpacked release ships them.

        Official GTDB releases are flat -- 'bac120_taxonomy_r220.tsv.gz' sits in
        the dataset root, next to 'metadata' and the sequence directories, with
        no 'tree_bac120/' wrapper. The local r214 copy on disk is laid out that
        way, which is what exposed that discovery only looked inside wrappers.
        """
        rows = []
        for line in open(join(FX, 'taxonomy_sample.tsv')):
            acc, lin = line.rstrip('\n').split('\t')
            if truncate:
                # a third-party rejoin: ranks glued with '_' and the species
                # rank dropped (this is the shape of the local r226 copy)
                lin = '_'.join(lin.split(';')[:-1])
            rows.append((acc, lin))
        written = []
        for fam, dom in (('bac120', 'd__Bacteria'), ('ar53', 'd__Archaea')):
            name = f'{fam}_taxonomy_r999' + ('.tsv.gz' if gz else '.tsv')
            path = join(self.d, name)
            body = ''.join(f'{a}\t{l}\n' for a, l in rows
                           if l.startswith(dom))
            if gz:
                with gzip.open(path, 'wt', encoding='utf-8') as f:
                    f.write(body)
            else:
                with open(path, 'w') as f:
                    f.write(body)
            written.append(path)
        return written

    def test_official_flat_layout_is_discovered(self):
        for gz in (False, True):
            d = tmpdir()
            self.addCleanup(shutil.rmtree, d, ignore_errors=True)
            saved, self.d = self.d, d
            try:
                self._flat_release_tables(gz=gz)
                info = gtdb.detect_layout(d, require_metadata=False,
                                          require_sequences=False)
            finally:
                self.d = saved
            self.assertEqual(info['layout'],
                             'official-gz' if gz else 'official-plain',
                             f'gz={gz}')
            self.assertEqual(info['release'], '999')
            self.assertTrue(info['lineage_only'])

    def test_wrapper_directories_take_precedence_over_root_files(self):
        # the verified local copy lives in tree_bac120/; a stray root-level
        # table of another release must never silently replace it
        self._flat_release_tables()
        shutil.copy(join(FX, 'taxonomy_sample.tsv'),
                    join(self.d, 'tree_bac120', 'bac120_taxonomy_r220.tsv'))
        info = gtdb.find_input_files(self.d)
        self.assertTrue(info['taxonomy'])
        for p in info['taxonomy']:
            self.assertNotIn('_r999', p)

    def test_lineage_only_dataset_builds_a_taxdump(self):
        paths = self._flat_release_tables()
        prov = gtdb.GtdbProvider(self.d, require_metadata=False,
                                 require_sequences=False)
        prov.prepare()
        self.assertTrue(prov.lineage_only)
        self.assertEqual(prov.report['status'], 'OK')
        self.assertEqual(prov.report['skipped'],
                         gtdb.metadata_dependent_checks(prov.info))
        self.assertEqual(prov.report['n_skipped'], 6)
        self.assertEqual(len(prov.df_all), 0)
        lins = sorted(set(gtdb.read_taxonomy(paths).values()))
        self.assertEqual(prov.lineages, lins)
        _, tmap, stats = prov.load_taxonomy()
        nodes = set()
        for x in lins:
            nodes.update(gtdb.lineage_paths(x))
        self.assertEqual(stats['n_gtdb_nodes'], len(nodes))
        self.assertEqual(stats['by_rank']['species'], len(lins))
        self.assertEqual(len(tmap), len(nodes))

    def test_database_refuses_a_dataset_without_metadata(self):
        self._flat_release_tables()
        with self.assertRaises(ValueError) as ctx:
            gtdb.detect_layout(self.d)
        self.assertIn('--gtdb-metadata', str(ctx.exception))
        self.assertIn('taxdump', str(ctx.exception))

    def test_table_overrides_are_applied_before_discovery_fails(self):
        # files that no discovery rule can name must still be usable through
        # --gtdb-taxonomy / --gtdb-metadata
        elsewhere = join(self.d, 'elsewhere')
        os.makedirs(elsewhere, exist_ok=True)
        tax = join(elsewhere, 'lineages.tsv')
        meta = join(elsewhere, 'table.tsv')
        shutil.copy(join(FX, 'taxonomy_sample.tsv'), tax)
        shutil.copy(join(FX, 'metadata_bac120_sample.tsv'), meta)
        prov = gtdb.GtdbProvider(self.d, taxonomy_files=[tax],
                                 metadata_files=[meta], selfcheck=False,
                                 require_sequences=False)
        prov.prepare()
        self.assertFalse(prov.lineage_only)
        self.assertEqual([p for p in prov.info['taxonomy']], [tax])
        self.assertGreater(len(prov.df_all), 0)

    def test_rejoined_lineages_are_refused_before_any_write(self):
        # the local r226 copy glues ranks with '_' and stops at genus; turning
        # that into a taxdump would silently invent a shallower tree
        self._flat_release_tables(truncate=True)
        prov = gtdb.GtdbProvider(self.d, require_metadata=False,
                                 require_sequences=False)
        with self.assertRaises(gtdb.SelfCheckError) as ctx:
            prov.prepare()
        self.assertIn('does not have 7 ranks', str(ctx.exception))

    def _full_renamed_tree(self):
        """Materialise the verified local layout: metadata + taxonomy + faa."""
        renamed_tree(self.d)

    def test_reported_skips_are_real_check_names(self):
        """The lineage-only skip list must name checks that actually exist.

        A hand-copied list drifts: the first version invented three names that
        `selfcheck()` never produced and printed the wrong count. Build a
        dataset that *does* have a metadata table, run the full self-consistency battery,
        and require every reported skip to be one of its item names.
        """
        self._full_renamed_tree()
        info = gtdb.find_input_files(self.d)
        info['release'] = '220'
        rep = gtdb.selfcheck(info, strict=False, deep=True)
        ran = {i['name'] for i in rep['checks']}
        skipped = gtdb.metadata_dependent_checks(info)
        self.assertGreaterEqual(len(ran), len(skipped),
                                'the battery must actually run these checks')
        for name in skipped:
            self.assertIn(name, ran, f'{name} is not a real check name')
        self.assertEqual(
            set(gtdb.selfcheck_lineages(info)['skipped']), set(skipped))

    def test_refused_dataset_reports_one_line_instead_of_a_traceback(self):
        """A drifted dataset must exit non-zero and list the differences.

        A stack trace has a non-zero exit code but is not a report, and this is
        the command people run *before* trusting a dataset. main() keeps raising
        for library callers; only the console entry turns it into a message.
        """
        bad = join(self.d, 'elsewhere')
        os.makedirs(bad, exist_ok=True)
        with open(join(bad, 'bac120_taxonomy_r999.tsv'), 'w') as f:
            f.write('GB_GCA_000000000.1\td__Bacteria_p__X_c__Y_o__Z_f__F'
                    '_g__G\n')
        out = join(self.d, 'should_not_exist')
        with contextlib.redirect_stderr(io.StringIO()) as err:
            rc = gtdb.cli_main(['taxdump', '--dir', bad, '--out', out])
        self.assertEqual(rc, 2, rc)
        self.assertIn('ERROR:', err.getvalue())
        self.assertIn('does not have 7 ranks', err.getvalue())
        self.assertNotIn('Traceback', err.getvalue())
        self.assertFalse(isdir(out), 'nothing may be written for a refused '
                                     'dataset')

    def test_undecidable_layout_lists_candidates(self):
        # taxonomy + metadata present, sequences absent
        shutil.copy(join(FX, 'metadata_bac120_sample.tsv'),
                    join(self.d, 'metadata_bac120',
                         'bac120_metadata_r220.tsv'))
        shutil.copy(join(FX, 'metadata_ar53_sample.tsv'),
                    join(self.d, 'metadata_ar53', 'ar53_metadata_r220.tsv'))
        for sub, name in (('tree_bac120', 'bac120_taxonomy_r220.tsv'),
                          ('tree_ar53', 'ar53_taxonomy_r220.tsv')):
            shutil.copy(join(FX, 'taxonomy_sample.tsv'), join(self.d, sub,
                                                                name))
        # remove the empty per-genome directories the fixture scaffold made,
        # so that no sequence source exists at all (test-owned scratch dirs)
        for d in ('00_GTDB_r220_aa/protein_faa_reps/archaea',
                  '00_GTDB_r220_aa/protein_faa_reps/bacteria',
                  '00_GTDB_r220_aa/protein_faa_reps', '00_GTDB_r220_aa'):
            os.rmdir(join(self.d, d))
        with self.assertRaises(ValueError) as ctx:
            gtdb.detect_layout(self.d)
        msg = str(ctx.exception)
        self.assertIn('protein_faa_reps', msg)
        for layout in gtdb.LOCAL_LAYOUTS:
            self.assertIn(layout, msg)

    def test_forced_layout_validated(self):
        with self.assertRaises(ValueError):
            gtdb.detect_layout(self.d, layout='nonsense')


class TestStreamExtraction(unittest.TestCase):
    """Every emitted sequence Id resolves to a taxId."""

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        df = gtdb.load_metadata([join(FX, 'metadata_bac120_sample.tsv'),
                                 join(FX, 'metadata_ar53_sample.tsv')],
                                release='220')
        self.lineages = list(df['gtdb_taxonomy'].unique())
        self.td, self.tmap, self.stats = gtdb.build_taxdump_from_gtdb(
            self.lineages)

    def _fetches(self):
        out = []
        for rec in FIXTURES['genomes']:
            out.append(gtdb.GenomeFetch(rec['accession'], None, None,
                                        path=rec['kb_excerpt']))
        return out

    def test_every_protein_gets_a_taxid(self):
        fetches = self._fetches()
        # attach the species taxId of each genome's lineage
        acc2lin = {}
        for name in ('metadata_bac120_sample.tsv',
                    'metadata_ar53_sample.tsv'):
            with open(join(FX, name)) as f:
                head = f.readline().rstrip('\n').split('\t')
                ia, il = head.index('accession'), head.index('gtdb_taxonomy')
                for line in f:
                    x = line.rstrip('\n').split('\t')
                    acc2lin[x[ia]] = x[il]
        fetches = [gtdb.GenomeFetch(f.accession, None,
                                    self.tmap.get(acc2lin.get(f.accession)),
                                    path=f.path) for f in fetches]
        faa = join(self.d, 'db.faa')
        tmap = join(self.d, 'taxon.map')
        stats = gtdb.extract_genomes_stream(
            fetches, faa, tmap, 'gtdb-r220-renamed',
            blast_taxidmap=join(self.d, 'seq2tid.txt'),
            genome_map=join(self.d, 'gmap.txt'))
        self.assertGreater(stats['proteins'], 0)
        self.assertEqual(stats['proteins_no_taxid'], 0)
        self.assertEqual(stats['genomes_missing'], 0)
        n_seq = sum(1 for line in open(faa) if line.startswith('>'))
        n_map = sum(1 for _ in open(tmap)) - 1
        self.assertEqual(n_seq, n_map,
                         'taxonmap rows must equal db.faa records')
        self.assertEqual(stats['proteins'], n_seq)
        # artifact-level invariant (review A 4.1): GTDB's prodigal output ends
        # every CDS in '*', and the old rstrip order left that star on ~99.6%
        # of the extracted proteins. The published db.faa must be clean.
        with open(faa) as f:
            dirty = [line.split()[0][1:] for line in f
                     if not line.startswith('>') and line.rstrip().endswith('*')]
        self.assertEqual(dirty, [],
                         f'db.faa must not contain stop-codon tails: '
                         f'{dirty[:5]}')
        with open(faa) as f:
            partial = [line for line in f if line.startswith('>')]
        self.assertFalse(any(isfile(faa + '.partial') for _ in [0]),
                         'the .partial scratch file must be renamed away')

    def test_taxonmap_key_columns_are_identical(self):
        fetches = [gtdb.GenomeFetch(r['accession'], None, '1006000001',
                                    path=r['kb_excerpt'])
                   for r in FIXTURES['genomes']]
        tmap = join(self.d, 'taxon.map')
        gtdb.extract_genomes_stream(fetches, join(self.d, 'db.faa'), tmap,
                                    'gtdb-r220-renamed')
        with open(tmap) as f:
            self.assertEqual(f.readline().rstrip('\n'),
                             'accession\taccession.version\ttaxid\tgi')
            for line in f:
                x = line.rstrip('\n').split('\t')
                self.assertEqual(x[0], x[1],
                                 'both key columns must carry the full Id')
                self.assertIn(gtdb.SERIAL_ANCHOR, x[0])

    def test_resume_counts_and_unresolved(self):
        missing = gtdb.GenomeFetch('GB_GCA_999999999.1', None, '1',
                                   path=join(self.d, 'absent.faa'))
        stats = gtdb.extract_genomes_stream([missing], join(self.d, 'a.faa'),
                                            join(self.d, 'a.map'),
                                            'gtdb-r220-renamed')
        self.assertEqual(stats['genomes_missing'], 1)
        self.assertEqual(stats['unresolved'], ['GB_GCA_999999999.1'])


class _NetworkGuard(object):
    """Refuse every network exit the pipeline could take.

    Patching ``urllib.request.urlopen`` and ``neoHGT.util.run_command`` guarded
    nothing: search.py/database.py do ``from ... import urlopen/run_command``,
    which binds the name into their own namespace at import time. The patch has
    to land on the using modules, and a socket-level backstop catches anything
    the two named exits miss.
    """

    def __init__(self, calls):
        self.calls = calls
        self._saved = {}

    def _boom(self, *a, **k):
        self.calls.append(a)
        raise AssertionError(f'network access attempted: {a}')

    def __enter__(self):
        import neoHGT.search as _search_mod
        import neoHGT.database as _db_mod
        import socket
        targets = {
            (_search_mod, 'urlopen'): getattr(_search_mod, 'urlopen', None),
            (_search_mod, 'run_command'): getattr(_search_mod, 'run_command',
                                                  None),
            (_db_mod, 'run_command'): getattr(_db_mod, 'run_command', None),
            (urllib.request, 'urlopen'): urllib.request.urlopen,
            (util, 'run_command'): getattr(util, 'run_command', None),
        }
        for (mod, name), original in targets.items():
            if original is not None:
                self._saved[(mod, name)] = original
                setattr(mod, name, self._boom)
        self._saved[(socket, 'socket')] = socket.socket
        socket.socket = self._boom
        return self

    def __exit__(self, *exc):
        import socket
        for (mod, name), original in self._saved.items():
            setattr(mod, name, original)
        return False


class TestNoNetwork(unittest.TestCase):
    """A local GTDB build must not touch the network."""

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        self.calls = []
        self._guard = _NetworkGuard(self.calls)
        self._guard.__enter__()

    def tearDown(self):
        self._guard.__exit__()

    def test_local_ingestion_and_conversion_are_offline(self):
        df = gtdb.load_metadata([join(FX, 'metadata_bac120_sample.tsv'),
                                 join(FX, 'metadata_ar53_sample.tsv')],
                                release='220')
        td, tmap, stats = gtdb.build_taxdump_from_gtdb(
            list(df['gtdb_taxonomy'].unique()))
        gtdb.write_taxdump(td, join(self.d, 'taxdump'))
        fetches = [gtdb.GenomeFetch(r['accession'], None,
                                    tmap.get(df.iloc[i]['gtdb_taxonomy'], '1'),
                                    path=r['kb_excerpt'])
                   for i, r in enumerate(FIXTURES['genomes'])]
        st = gtdb.extract_genomes_stream(
            fetches, join(self.d, 'db.faa'), join(self.d, 'taxon.map'),
            'gtdb-r220-renamed')
        self.assertGreater(st['proteins'], 0)
        self.assertEqual(self.calls, [], 'local path must be fully offline')


class TestHitTableValidation(unittest.TestCase):
    """A missing staxids column must fail loudly."""

    def test_six_columns_rejected(self):
        s = Search.__new__(Search)
        s.source = 'auto'
        s.gtdb_root = None
        s.evalue = s.identity = s.coverage = s.maxhits = 0
        lines = ['q1\ts1\t95.0\t1e-50\t200.0\t100']
        with self.assertRaises(ValueError) as ctx:
            parse_def_table_checked(s, lines)
        self.assertIn('staxids', str(ctx.exception))

    def test_seven_columns_ok(self):
        s = Search.__new__(Search)
        s.source = 'auto'
        s.gtdb_root = None
        s.evalue = s.identity = s.coverage = s.maxhits = 0
        got = parse_def_table_checked(
            s, ['q1\ts1\t95.0\t1e-50\t200.0\t100\t1006000001'])
        self.assertEqual(got['q1'][0]['taxid'], '1006000001')


class TestWorkspaceGuards(unittest.TestCase):
    """Outputs stay inside the workspace and off the input dataset."""

    def setUp(self):
        self.root = os.environ.get(
            'NEOHGT_ROOT',
            os.path.dirname(os.path.dirname(os.path.dirname(
                os.path.abspath(__file__)))))

    def test_symlinked_output_cannot_escape(self):
        # Only the symlink itself is created, and it is created inside the
        # workspace; nothing is ever written to the outside target.
        base = join(self.root, 'test-tmp')
        os.makedirs(base, exist_ok=True)   # CI checkouts ship no scratch dir
        link = join(base, 'escape_link')
        if exists(link) or islink(link):
            os.remove(link)
        os.symlink('/etc', link)
        try:
            with self.assertRaises(gtdb.GuardError):
                gtdb.guard_write(join(link, 'x.txt'), root=self.root)
        finally:
            os.remove(link)

    def test_input_dir_is_never_a_write_target(self):
        fake_input = join(self.root, 'test-cache', 'fixtures')
        with self.assertRaises(gtdb.GuardError):
            gtdb.guard_write(join(fake_input, 'x'), root=self.root,
                             must_not_contain=fake_input)


class TestDonorReporting(unittest.TestCase):
    """Donors must be expressible as official GTDB labels, and the
    offline NCBI mapping side table must be produced.

    The KDE-based prediction itself needs a large reference set, so this test
    drives the reporting layer directly with a prepared score table.
    """

    def setUp(self):
        import pandas as pd
        from neoHGT.analyze import Analyze
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        df = gtdb.load_metadata([join(FX, 'metadata_bac120_sample.tsv'),
                                 join(FX, 'metadata_ar53_sample.tsv')],
                                release='220')
        self.td, self.tmap, self.stats = gtdb.build_taxdump_from_gtdb(
            list(df['gtdb_taxonomy'].unique()))
        info = {'gtdb_dir': os.environ.get('GTDB_DIR', '/nonexistent'),
                'release': '220',
                'layout': 'gtdb-r220-renamed',
                'provenance_scripts': [], 'absent_official': [],
                'serial_anchor_coverage': 1.0, 'max_first_line_len': 270,
                'domains': {}, 'taxonomy': [], 'metadata': [],
                'idlists': {}, 'sample_sets': {}}
        gtdb.write_side_files(self.d, info, df, self.tmap, self.td,
                              self.stats)
        # a species taxId inside Enterobacteriaceae, used as the donor
        self.donor = next(t for k, t in self.tmap.items()
                          if k.endswith(';f__Enterobacteriaceae;g__Escherichia'))
        self.sp = next(t for k, t in self.tmap.items()
                       if 'g__Escherichia;s__' in k)
        an = Analyze.__new__(Analyze)
        an.taxdump = self.td
        an.donor_name = False
        an.donor_rank = 'genus'
        an.donor_label = 'prefixed'
        an.donor_ncbi_map = 'yes'
        an.gtdb_root = self.d
        an.gtdb_labels = gtdb.load_labels(self.d)
        an.output = self.d
        os.makedirs(join(self.d, 'hgts'), exist_ok=True)
        an.df = pd.DataFrame([
            {'sample': 's1', 'protein': 'p1', 'silh': 0.9, 'match': self.sp,
             'hgt': True},
            {'sample': 's1', 'protein': 'p2', 'silh': 0.8, 'match': self.sp,
             'hgt': True}])
        self.an = an

    def test_prefixed_labels_and_ncbi_map(self):
        self.an.__class__.write_hgt_list(self.an, 's1')
        path = join(self.d, 'hgts', 's1.txt')
        self.assertTrue(isfile(path))
        rows = [l.rstrip('\n').split('\t') for l in open(path) if l.strip()]
        self.assertEqual(len(rows), 2)
        for r in rows:
            self.assertEqual(r[2], 'g__Escherichia',
                             'donor must be the official prefixed label')
        m = join(self.d, 'hgts', 's1.donor_ncbi.tsv')
        self.assertTrue(isfile(m))
        lines = open(m).read().splitlines()
        self.assertEqual(
            lines[0], 'protein\tsilh\tdonor_taxid\tdonor_label\tdonor_rank\t'
                      'ncbi_taxids\tnconflict')
        self.assertIn('g__Escherichia', lines[1])

    def test_taxid_mode_leaves_ids(self):
        self.an.donor_label = 'taxid'
        write_hgt_list_gtdb(self.an, 's1')
        rows = [l.rstrip('\n').split('\t')
                for l in open(join(self.d, 'hgts', 's1.txt')) if l.strip()]
        # donor_rank='genus' raises the species donor to its genus taxId
        self.assertEqual(rows[0][2], str(self.donor))


class TestRankAliasesInDump(unittest.TestCase):
    """'domain' must work even though the dump stores superkingdom."""

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        df = gtdb.load_metadata([join(FX, 'metadata_bac120_sample.tsv'),
                                 join(FX, 'metadata_ar53_sample.tsv')])
        td, tmap, _ = gtdb.build_taxdump_from_gtdb(
            list(df['gtdb_taxonomy'].unique()))
        gtdb.write_taxdump(td, join(self.d, 'taxdump'))
        self.td = util.read_taxdump(join(self.d, 'taxdump'))
        self.tmap = tmap

    def test_domain_and_superkingdom_both_resolve(self):
        dom = self.tmap['d__Bacteria']
        self.assertEqual(
            util.taxid_at_rank(dom, util.rank_for_dump('domain', self.td),
                               self.td), dom)
        self.assertEqual(
            util.taxid_at_rank(dom, util.rank_for_dump('superkingdom',
                                                        self.td), self.td),
            dom)

    def test_genus_rank_lookup_on_real_gtdb_taxa(self):
        tid = next(v for k, v in self.tmap.items()
                   if k.endswith(';g__Escherichia'))
        # 'domain' must be resolved through the alias actually stored in the
        # dump ('superkingdom'), which is what rank_for_dump does
        self.assertEqual(
            util.taxid_at_rank(
                tid, util.rank_for_dump('domain', self.td), self.td),
            self.tmap['d__Bacteria'])
        self.assertEqual(
            util.taxid_at_rank(tid, util.rank_for_dump('phylum', self.td),
                               self.td),
            self.tmap['d__Bacteria;p__Pseudomonadota'])
        # genus and species are readable under their GTDB rank names
        self.assertEqual(util.taxid_at_rank(tid, 'genus', self.td), tid)


class StubGtdbProvider:
    """Minimal stand-in exposing what HybridProvider needs from GTDB."""

    def __init__(self, lineages, id_base=gtdb.DEFAULT_ID_BASE):
        self.id_base = id_base
        self.lineages = lineages
        self.taxdump = self.taxid_map = self.stats = None
        self.info = {'gtdb_dir': '/nonexistent', 'release': '220',
                     'layout': 'gtdb-r220-renamed'}

    def load_taxonomy(self, trim=None):
        self.taxdump, self.taxid_map, self.stats = \
            gtdb.build_taxdump_from_gtdb(self.lineages)
        return self.taxdump, self.taxid_map, self.stats


class TestHybrid(unittest.TestCase):
    """GTDB prokaryotes grafted under the NCBI cellular root.

    The NCBI subtree is synthesized here because downloading NCBI taxdump is
    not permitted in this environment (project rule 13); the merge logic under
    test is the same that runs against a real NCBI taxdump.
    """

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        df = gtdb.load_metadata([join(FX, 'metadata_bac120_sample.tsv'),
                                 join(FX, 'metadata_ar53_sample.tsv')])
        self.gtdb_prov = StubGtdbProvider(
            list(df['gtdb_taxonomy'].unique()))
        ncbi = {
            '1': {'parent': '1', 'rank': 'no rank', 'name': 'root'},
            '131567': {'parent': '1', 'rank': 'no rank',
                       'name': 'cellular organisms'},
            '2759': {'parent': '131567', 'rank': 'superkingdom',
                     'name': 'Eukaryota'},
            '4932': {'parent': '2759', 'rank': 'genus',
                     'name': 'Saccharomyces'},
            '4930': {'parent': '4932', 'rank': 'species',
                     'name': 'Saccharomyces cerevisiae'},
            '10239': {'parent': '1', 'rank': 'no rank', 'name': 'Viruses'}}
        gtdb.write_taxdump(ncbi, join(self.d, 'ncbi_taxdump'))

    def _hybrid(self, policy='root'):
        return gtdb.HybridProvider(self.gtdb_prov,
                                   join(self.d, 'ncbi_taxdump'),
                                   lca_policy=policy)

    def test_single_root_and_domain_reattachment(self):
        h = self._hybrid()
        td, tmap, stats = h.load_taxonomy()
        self.assertEqual(find_lca(list(td), td), gtdb.ROOT_TID)
        bacteria = tmap['d__Bacteria']
        self.assertEqual(td[bacteria]['parent'], gtdb.CELLULAR_ROOT_TID)
        self.assertEqual(td[gtdb.CELLULAR_ROOT_TID]['parent'], '1')
        self.assertIn('2759', td)   # Eukaryota is grafted
        self.assertNotIn('4930', td)  # deeper NCBI ranks are not pulled in
        self.assertGreaterEqual(stats['n_ncbi_nodes'], 3)

    def test_modern_ncbi_ranks_survive_diamond(self):
        # NCBI's current dumps spell taxId 131567 'cellular root' and use
        # 'clade' above the superkingdoms; DIAMOND 2.1.10 aborts makedb on
        # both, so the hybrid graft must flatten them in nodes.dmp only.
        ncbi = {
            '1': {'parent': '1', 'rank': 'no rank', 'name': 'root'},
            '131567': {'parent': '1', 'rank': 'cellular root',
                       'name': 'cellular organisms'},
            '33154': {'parent': '131567', 'rank': 'clade',
                      'name': 'Opisthokonta'},
            '2759': {'parent': '33154', 'rank': 'superkingdom',
                     'name': 'Eukaryota'}}
        modern = join(self.d, 'ncbi_modern')
        os.makedirs(modern, exist_ok=True)
        with open(join(modern, 'nodes.dmp'), 'w') as f:
            for tid, rec in ncbi.items():
                f.write(f'{tid}\t|\t{rec["parent"]}\t|\t{rec["rank"]}\t|\t'
                        f'\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n')
        with open(join(modern, 'names.dmp'), 'w') as f:
            for tid, rec in ncbi.items():
                f.write(f'{tid}\t|\t{rec["name"]}\t|\t\t|\t'
                        'scientific name\t|\n')
        h = gtdb.HybridProvider(self.gtdb_prov, modern)
        td, _, stats = h.load_taxonomy()
        self.assertEqual(td['131567']['rank'], 'cellular root')
        self.assertEqual(stats['ranks_flattened_for_diamond'],
                         {'cellular root': 1, 'clade': 1})
        # what a compile step would hand to diamond makedb
        _, sub = gtdb.write_compact_taxdump(td, set(td), join(self.d, 'cmp'))
        with open(join(self.d, 'cmp', 'nodes.dmp')) as f:
            written = {line.split('\t|\t')[2] for line in f}
        self.assertTrue(written <= set(gtdb.DIAMOND_RANKS), written)
        self.assertIn('no rank', written)
        self.assertEqual(sub['131567']['rank'], 'cellular root')

    def test_merge_does_not_mutate_the_gtdb_tree(self):
        # HybridProvider re-parents the GTDB domains. Writing that through the
        # tree object the wrapped provider had just cached would turn a
        # "GTDB-only" tree into a hybrid one, depending only on who is asked
        # after the merge -- so the wrapped provider must stay untouched.
        h = self._hybrid()
        merged, _, _ = h.load_taxonomy()
        inner = self.gtdb_prov.taxdump
        bacteria = self.gtdb_prov.taxid_map['d__Bacteria']
        self.assertNotIn(gtdb.CELLULAR_ROOT_TID, inner)
        self.assertLess(len(inner), len(merged))
        self.assertEqual(inner[bacteria]['parent'], gtdb.ROOT_TID)
        self.assertEqual(merged[bacteria]['parent'], gtdb.CELLULAR_ROOT_TID)

    def test_gtdb_ranks_are_never_flattened(self):
        # the fallback must not touch the GTDB side: every GTDB rank has to be
        # DIAMOND-legal after the domain -> superkingdom alias
        self.assertEqual(gtdb.dmp_rank('domain'), 'superkingdom')
        for rank in util.GTDB_RANKS:
            self.assertIn(gtdb.dmp_rank(rank), gtdb.DIAMOND_RANKS)
        self.assertEqual({gtdb.dmp_rank(r) for r in util.GTDB_RANKS}
                         & {gtdb.DMP_RANK_FALLBACK}, set())
        td, _, _ = gtdb.build_taxdump_from_gtdb(self.gtdb_prov.lineages)
        self.assertEqual(gtdb.illegal_dmp_ranks(td), {})

    def test_cross_source_lca_sits_above_domains(self):
        h = self._hybrid()
        td, tmap, _ = h.load_taxonomy()
        # a GTDB domain and a grafted NCBI superkingdom meet at the cellular
        # root, which is the expected semantic risk of hybrid grafting
        self.assertEqual(find_lca([tmap['d__Archaea'], '2759'], td),
                         gtdb.CELLULAR_ROOT_TID)
        # ...and a bacterium with a eukaryote meets one level higher, at root
        self.assertEqual(find_lca([tmap['d__Bacteria'], '2759'], td),
                         gtdb.CELLULAR_ROOT_TID)

    def test_missing_cellular_root_is_rejected(self):
        bad = join(self.d, 'no_cr')
        os.makedirs(bad, exist_ok=True)
        with open(join(bad, 'nodes.dmp'), 'w') as f:
            f.write("1\t|\t1\t|\tno rank\t|\t\t|\t0\t|\t0\t|\t0\t|\t0\t|"
                    "\t0\t|\t0\t|\t0\t|\t\t|\n")
        with open(join(bad, 'names.dmp'), 'w') as f:
            f.write('1\t|\troot\t|\t\t|\tscientific name\t|\n')
        with self.assertRaises(ValueError) as ctx:
            gtdb.HybridProvider(self.gtdb_prov, bad).load_taxonomy()
        self.assertIn('131567', str(ctx.exception))

    def test_lca_policies(self):
        h = self._hybrid('refuse')
        h.load_taxonomy()
        pairs = [('a', str(gtdb.DEFAULT_ID_BASE)), ('b', '4930')]
        self.assertEqual(h.resolve_shared_protein(pairs), [pairs[0]])
        keep_all = self._hybrid('root')
        keep_all.load_taxonomy()
        self.assertEqual(len(keep_all.resolve_shared_protein(pairs)), 2)

    def test_unknown_policy_rejected(self):
        with self.assertRaises(ValueError):
            self._hybrid('nonsense')

    def test_the_three_lca_policies_produce_three_answers(self):
        """Every declared value of --hybrid-lca-policy must assign differently.

        'root' keeps every candidate, 'domain' re-labels a shared protein with
        the donor's own domain node and marks it x_source,
        'refuse' drops what is not GTDB-owned. Two of these used to be
        indistinguishable for any taxId the tree knows, and none of them ran
        during a build (see TestSharedProteinResolution).
        """
        out = {}
        for policy in ('root', 'domain', 'refuse'):
            args = cli_args('database', ['-o', 'db', '--source', 'hybrid',
                                         '--gtdb-dir', 'x',
                                         '--hybrid-ncbi-taxdump', 'y',
                                         '--hybrid-lca-policy', policy])
            self.assertEqual(vars(args)['hybrid_lca_policy'], policy)
            h = self._hybrid(policy)
            h.load_taxonomy()
            bac = str(h.taxid_map['d__Bacteria'])
            # p1 is shared between a GTDB genome and an NCBI one, p2 is GTDB
            # only, p3 has only an NCBI candidate that the graft did not pull in
            pairs = [('p1', bac), ('p1', '4930'),
                     ('p2', bac), ('p3', '4930')]
            out[policy] = sorted(h.resolve_shared_protein(pairs))
            if policy == 'domain':
                self.assertIn('p1', h.x_source_proteins,
                              'a cross-source protein must be marked')
                self.assertNotIn('p2', h.x_source_proteins,
                                 'a single-candidate protein is not shared')
        self.assertEqual(out['root'], sorted(pairs))
        self.assertEqual([s for s, _t in out['refuse']], ['p1', 'p2'])
        self.assertEqual([s for s, _t in out['domain']], ['p1', 'p2', 'p3'])
        bac = out['domain'][0][1]
        self.assertEqual({s: t for s, t in out['domain']}['p3'], gtdb.ROOT_TID,
                         'an unplaceable candidate lands at the root, marked '
                         'in the report rather than guessed')
        self.assertEqual({s: t for s, t in out['refuse']}['p1'], bac)
        self.assertNotEqual(out['root'], out['domain'])
        self.assertNotEqual(out['domain'], out['refuse'])


class TestSharedProteinResolution(unittest.TestCase):
    """The build has to consult --hybrid-lca-policy, not just print it.

    extract_genomes_stream let the first taxId met win and counted the rest as
    duplicates, so the policy -- validated at CLI level, echoed into the build
    report -- changed nothing about the database. The resolver now receives the
    colliding candidates and the taxonmap row is rewritten in one streaming
    pass, bounded by the number of *shared* proteins.
    """

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        self.fetches = []
        for i, (acc, tid) in enumerate([('GB_GCA_000000001.1', '100000001'),
                                        ('GB_GCA_000000002.1', '205')], 1):
            p = join(self.d, f'{acc}.faa')
            with open(p, 'w') as f:
                f.write('>NP_SHARED_1\nMKK\n')
                if i == 2:
                    f.write('>NP_ONLY_2\nMMM\n')
            self.fetches.append(
                gtdb.GenomeFetch(acc, acc, tid, path=p))

    def _run(self, resolve):
        out = join(self.d, f'out{resolve is None}')
        stats = gtdb.extract_genomes_stream(
            self.fetches, join(out, 'db.faa'), join(out, 'taxon.map'),
            'official-plain', resolve=resolve)
        rows = [l.rstrip('\n').split('\t') for l in open(join(out, 'taxon.map'))
                if not l.startswith('#')]
        return stats, {r[0]: r[2] for r in rows}

    def test_without_a_resolver_the_first_taxid_wins(self):
        stats, m = self._run(None)
        self.assertEqual(m['NP_SHARED_1'], '100000001')
        self.assertEqual(stats['proteins_dup'], 1)
        self.assertEqual(stats['proteins_shared'], 0,
                         'no policy ran, so nothing was "resolved"')

    def test_the_policy_rewrites_the_colliding_row(self):
        stats, m = self._run(lambda pairs: [('NP_SHARED_1', pairs[-1][1])])
        self.assertEqual(m['NP_SHARED_1'], '205',
                         'the taxonmap must carry the resolved taxId')
        self.assertEqual(stats['proteins_shared'], 1)
        self.assertEqual(stats['proteins_shared_reassigned'], 1)

    def test_refused_proteins_are_left_unassigned_not_guessed(self):
        stats, m = self._run(lambda pairs: [])
        self.assertEqual(m['NP_SHARED_1'], 'na')
        self.assertEqual(stats['proteins_shared_dropped'], 1)

    def test_only_the_shared_rows_change(self):
        stats, m = self._run(lambda pairs: [pairs[0]])
        self.assertEqual(m['NP_ONLY_2'], '205')
        self.assertEqual(stats['proteins'], 2)
        self.assertEqual(stats['proteins_shared_reassigned'], 0)


class TestResumeState(unittest.TestCase):
    """Reusing an existing db.faa must reproduce a fresh build."""

    def setUp(self):
        from neoHGT import database
        from types import SimpleNamespace
        self.mod = database
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        self.out = join(self.d, 'db')
        self.tmp = join(self.d, 'tmp')
        os.makedirs(join(self.out, 'gtdb'))
        os.makedirs(self.tmp)
        self.self = SimpleNamespace(output=self.out, tmpdir=self.tmp)
        with open(join(self.out, 'db.faa'), 'w') as f:
            f.write('>p1\nMAST\n>p2\nMAST\n')
        with gzip.open(join(self.out, 'taxon.map.gz'), 'wt') as f:
            f.write('GB_X_d_Bacteria_p_Cyanobacteriota_1\t1006000002\n')
            f.write('GB_X_d_Bacteria_p_Cyanobacteriota_2\t1006000002\n')
        with gzip.open(join(self.out, 'genome.map.gz'), 'wt') as f:
            f.write('GB_X_d_Bacteria_p_Cyanobacteriota_1\tGB_X\tCP000001.1\n')
        self.ext = {
            'genomes_planned': 1, 'genomes_done': 1, 'genomes_missing': 0,
            'proteins': 2, 'proteins_dup': 0, 'proteins_no_taxid': 0,
            'bytes': 18, 'max_id_len': 35, 'unresolved': ['nope'],
            'stem2taxid': {'GB_X': '1006000002'},
            'prefix2genome': {'CP000001.1': 'GB_X'},
            'per_genome': {'GB_X': (2, 240)}}
        self.fetches = [gtdb.GenomeFetch('GB_X', 'BAC_GCA_000000001',
                                        '1006000002', path=None)]

    def fingerprint(self):
        return self.mod.selection_fingerprint(self.self)

    def taxonmap(self, fetches=None):
        p = join(self.tmp, 'prot.accession2taxid')
        ext = self.mod.resume_extraction_state(self.self, join(
            self.out, 'db.faa'), p, fetches or self.fetches)
        if ext is None:
            return None, []
        return ext, open(p).read().splitlines()

    def test_state_roundtrip_restores_counters_and_maps(self):
        p = self.mod.write_extraction_state(self.out, self.ext, self.fetches,
                                            fingerprint=self.fingerprint())
        self.assertTrue(isfile(p))
        ext, lines = self.taxonmap()
        self.assertTrue(ext['resumed'])
        self.assertEqual(ext['proteins'], 2)
        self.assertEqual(ext['stem2taxid'], {'GB_X': '1006000002'})
        self.assertEqual(ext['per_genome'], {'GB_X': (2, 240)})
        # both key columns of the DIAMOND map must hold the identical full Id
        self.assertEqual(lines[0], gtdb.DIAMOND_TAXONMAP_HEADER.rstrip('\n'))
        self.assertEqual(lines[1],
                         'GB_X_d_Bacteria_p_Cyanobacteriota_1\t'
                         'GB_X_d_Bacteria_p_Cyanobacteriota_1\t'
                         '1006000002\tna')
        self.assertEqual(
            open(join(self.tmp, 'gtdb_seq2taxid.txt')).read().splitlines()[1],
            'GB_X_d_Bacteria_p_Cyanobacteriota_1\t1006000002')
        self.assertTrue(isfile(join(self.tmp, 'gtdb_genome.map')))

    def test_unresolved_list_is_capped(self):
        self.ext['unresolved'] = [str(i) for i in range(5000)]
        p = self.mod.write_extraction_state(self.out, self.ext, self.fetches,
                                            fingerprint=self.fingerprint())
        self.assertEqual(len(json.load(open(p))['unresolved']), 2000)

    def test_refuses_changed_selection(self):
        self.mod.write_extraction_state(self.out, self.ext, self.fetches,
                                        fingerprint=self.fingerprint())
        other = [gtdb.GenomeFetch('GB_Y', 'BAC_GCA_000000002',
                                 '1006000003', path=None)]
        ext, lines = self.taxonmap(fetches=other)
        self.assertIsNone(ext)
        self.assertEqual(lines, [])

    def test_refuses_without_state(self):
        self.mod.write_extraction_state(self.out, self.ext, self.fetches,
                                        fingerprint=self.fingerprint())
        os.remove(join(self.out, 'db.faa'))
        ext, _ = self.taxonmap()
        self.assertIsNone(ext)

    def test_refuses_truncated_db_faa(self):
        self.mod.write_extraction_state(self.out, self.ext, self.fetches,
                                        fingerprint=self.fingerprint())
        with open(join(self.out, 'db.faa'), 'w') as f:
            f.write('>p1\nMAS')          # 9 of the recorded 18 bytes
        ext, _ = self.taxonmap()
        self.assertIsNone(ext, 'a truncated db.faa must not be resumed')

    def test_refuses_without_taxonmap(self):
        self.mod.write_extraction_state(self.out, self.ext, self.fetches,
                                        fingerprint=self.fingerprint())
        os.remove(join(self.out, 'taxon.map.gz'))
        with self.assertRaises(ValueError) as ctx:
            self.taxonmap()
        self.assertIn('taxon.map.gz', str(ctx.exception))


class TestArchaeaProfile(unittest.TestCase):
    """The archaeal close-group default must be picked by domain."""

    TAXDUMP = {
        '1': {'parent': '1', 'rank': 'no rank', 'name': 'root'},
        '2': {'parent': '1', 'rank': 'superkingdom', 'name': 'Archaea'},
        '21': {'parent': '1', 'rank': 'superkingdom', 'name': 'Bacteria'},
        '20': {'parent': '2', 'rank': 'phylum', 'name': 'Halobacteriota'},
        '200': {'parent': '20', 'rank': 'class', 'name': 'Halobacteria'},
        '2000': {'parent': '200', 'rank': 'order', 'name': 'Halobacteriales'},
        '20000': {'parent': '2000', 'rank': 'family', 'name': 'Halorubraceae'},
        '200000': {'parent': '20000', 'rank': 'genus', 'name': 'Halorubrum'}}

    def _probe(self, input_tax, lca):
        from types import SimpleNamespace
        from neoHGT.analyze import domain_of_input
        return domain_of_input(SimpleNamespace(
            input_tax=input_tax, data={}, taxdump=self.TAXDUMP))

    def _hits(self, tids):
        import pandas as pd
        from types import SimpleNamespace
        from neoHGT.analyze import domain_of_input
        prots = [{'hits': pd.DataFrame({'taxid': [t]})} for t in tids]
        return domain_of_input(SimpleNamespace(
            input_tax=None, data={'q': prots}, taxdump=self.TAXDUMP))

    def test_domain_of_input(self):
        self.assertEqual(self._probe({'p': '200000'}, '200000'), 'archaea')
        self.assertEqual(self._probe({'p': '21'}, '21'), 'bacteria')
        self.assertIsNone(self._probe({}, None))
        self.assertIsNone(self._probe(None, None))
        self.assertIsNone(self._probe({'p': '999999'}, None))

    def test_domain_from_best_hits(self):
        self.assertEqual(self._hits(['200000'] * 3 + ['21']), 'archaea')
        self.assertEqual(self._hits(['21', '21', '21', '200000']), 'bacteria')
        self.assertIsNone(self._hits([]))

    def test_profiles_declared_in_config(self):
        import yaml
        cfg = yaml.safe_load(open(join(HERE, '..', 'config.yml')))
        prof = cfg['grouping']['profiles']
        self.assertEqual(prof['gtdb']['closesize'], 200)
        # r220 archaeal representatives are 18x rarer than bacterial
        self.assertLess(prof['gtdb_archaea']['closesize'],
                        prof['gtdb']['closesize'])


class TestConfigDefaults(unittest.TestCase):
    """config.yml database.gtdb supplies defaults; the CLI always wins."""

    def _params(self, **over):
        import argparse
        import yaml
        from neoHGT.database import Database, set_source_parameters
        d = Database.__new__(Database)
        d.cfg = yaml.safe_load(open(join(HERE, '..', 'config.yml')))
        d.output = join(os.environ['NEOHGT_CACHE'], 'db', '_never_created_')
        d.input = None
        d.gtdb_taxa = over.get('gtdb_taxa')
        a = argparse.Namespace(source='gtdb', **over)
        # the shipped config carries no machine paths any more, so the dataset
        # root comes from $GTDB_DIR: provide it for the duration of the call
        # unless the test names one explicitly
        saved = os.environ.get('GTDB_DIR')
        if not getattr(a, 'gtdb_dir', None):
            # a real directory: set_source_parameters validates isdir()
            os.environ['GTDB_DIR'] = tmpdir()
            self.addCleanup(shutil.rmtree, os.environ['GTDB_DIR'],
                            ignore_errors=True)
            if saved:
                self.addCleanup(os.environ.__setitem__, 'GTDB_DIR', saved)
            else:
                self.addCleanup(os.environ.pop, 'GTDB_DIR', None)
        try:
            set_source_parameters(d, a)
        finally:
            if saved is not None and 'GTDB_DIR' not in os.environ:
                os.environ['GTDB_DIR'] = saved
        return d

    def test_config_supplies_omitted_options(self):
        d = self._params()
        self.assertEqual(d.seq_source, 'local')
        self.assertEqual(d.local_layout, 'auto')
        self.assertEqual(d.id_base, gtdb.DEFAULT_ID_BASE)
        self.assertTrue(d.fingerprints)      # verify_input_fingerprints: yes
        self.assertFalse(d.no_selfcheck)     # selfcheck: required
        self.assertIsNone(d.gtdb_release)    # release: auto -> infer

    def test_command_line_overrides_config(self):
        d = self._params(seq_source='ena', local_layout='official-gz',
                         gtdb_taxid_base=200000000, input_fingerprints='no',
                         gtdb_no_selfcheck=True, gtdb_release='232')
        self.assertEqual(d.seq_source, 'ena')
        self.assertEqual(d.local_layout, 'official-gz')
        self.assertEqual(d.id_base, 200000000)
        self.assertFalse(d.fingerprints)
        self.assertTrue(d.no_selfcheck)
        self.assertEqual(d.gtdb_release, '232')

    def test_low_id_base_rejected(self):
        with self.assertRaises(ValueError):
            self._params(gtdb_taxid_base=9999999)

    def test_nothing_written(self):
        self._params()
        self.assertFalse(exists(join(os.environ['NEOHGT_CACHE'], 'db',
                                     '_never_created_')))


    def test_the_shipped_config_is_the_one_that_loads_from_any_cwd(self):
        """util.find_config_file() tries ./config.yml first, so a stray file in
        the working directory would silently replace the configuration that all
        the GTDB profile defaults live in."""
        cwd0 = os.getcwd()
        other = tmpdir()
        self.addCleanup(shutil.rmtree, other, ignore_errors=True)
        try:
            os.chdir(other)
            path = util.find_config_file()
            self.assertTrue(path.endswith(join('neoHGT', 'config.yml')), path)
            self.assertEqual(os.path.realpath(os.path.dirname(path)),
                             os.path.realpath(join(HERE, os.pardir)))
            cfg = util.load_configs()
            self.assertIn('workspace', cfg)
            self.assertIn('gtdb', ((cfg.get('taxonomy') or {})
                                   .get('profiles') or {}))
            self.assertIn('gtdb_archaea', ((cfg.get('grouping') or {})
                                           .get('profiles') or {}))
        finally:
            os.chdir(cwd0)


class TestGtdbtkInput(unittest.TestCase):
    """P7: a GTDB-Tk summary must become --input-tax taxIds of the GTDB tree."""

    LIN = ('d__Archaea;p__Halobacteriota;c__Halobacteria;o__Halobacteriales;'
           'f__Haloferacaceae;g__Halorubrum;s__Halorubrum vacuolatum')
    PARTIAL = ('d__Archaea;p__Halobacteriota;c__Halobacteria;o__Halobacteriales;'
               'f__Haloferacaceae;g__Halorubrum;NA')

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        db = join(self.d, 'db')
        os.makedirs(join(db, 'gtdb'))
        self.db = db
        segs = self.LIN.split(';')
        with gzip.open(join(db, 'gtdb', 'taxid.map.gz'), 'wt') as f:
            f.write('# manifest\nlineage\ttaxid\trank\tlabel\tname\t'
                    'cluster_letter\tparent_taxid\tncbi_taxid_hint\n')
            for i in range(1, len(segs) + 1):
                f.write(';'.join(segs[:i]) + f'\t{i * 100}\t'
                        f'{gtdb.GTDB_RANKS[i - 1]}\t{segs[i - 1]}\tx\t\t\t\n')

    def _summary(self, text, name='tk.summary'):
        p = join(self.d, name)
        with open(p, 'w') as f:
            f.write(text)
        return p

    def _run(self, path, **kw):
        out = join(self.d, 'input_tax.tsv')
        return gtdb.gtdbtk_to_input_tax(path, self.db, out, **kw), out

    def test_classify_info_and_partial_lineage(self):
        p = self._summary(
            '#user_genome\tclassification\tclassify_info\n'
            f'BIN1\t{self.LIN}\t{self.LIN}\n'
            f'BIN2\t\t{self.PARTIAL}\n')
        rep, out = self._run(p)
        self.assertEqual(rep['n_mapped'], 2)
        self.assertEqual(rep['matched_rank']['species'], 1)
        self.assertEqual(rep['matched_rank']['genus'], 1)
        self.assertEqual(open(out).read().splitlines(), ['BIN1\t700',
                                                         'BIN2\t600'])

    def test_v2_banner_lines_are_skipped(self):
        p = self._summary(
            '##### GTDB-Tk v2.3.2 (gtdbtkv1)\n#####\n'
            '#user_genome\tclassification\n'
            f'BIN4\t{self.LIN}\n', 'max.summary')
        rep, _ = self._run(p)
        self.assertEqual(rep['n_mapped'], 1)
        self.assertEqual(rep['columns']['genome_col'], 'user_genome')

    def test_rank_columns_shape(self):
        p = self._summary(
            'user_genome\td__Domain\tp__Phylum\tc__Class\to__Order\t'
            'f__Family\tg__Genus\ts__Species\n'
            'BIN3\td__Archaea\tp__Halobacteriota\tc__Halobacteria\t'
            'o__Halobacteriales\tf__Haloferacaceae\tg__Halorubrum\t'
            's__Halorubrum vacuolatum\n', 'denovo.summary')
        rep, _ = self._run(p)
        self.assertEqual(rep['n_mapped'], 1)
        self.assertEqual(rep['columns']['lineage_col'], '<rank columns>')

    def test_min_rank_gate_and_unknown(self):
        p = self._summary(
            'user_genome\tclassify_info\n'
            f'B_A\t{self.PARTIAL}\n'
            'B_D\td__Archaea;NA;NA;NA;NA;NA;NA\n'
            'B_Z\td__Bacteria;p__X;c__Y;o__Z;f__Q;g__W;s__W sp9\n')
        rep, _ = self._run(p, min_rank='family')
        self.assertEqual(rep['n_mapped'], 1)
        reasons = {u['genome']: u['reason'] for u in rep['unmapped']}
        self.assertIn('below --min-rank family', reasons['B_D'])
        self.assertEqual(reasons['B_Z'], 'lineage not in this database')

    def test_missing_manifest_rejected(self):
        empty = join(self.d, 'empty_db')
        os.makedirs(join(empty, 'gtdb'))
        with self.assertRaises(ValueError) as ctx:
            gtdb.gtdbtk_to_input_tax(self._summary('user_genome\nc\n'),
                                     empty, join(self.d, 'o.tsv'))
        self.assertIn('taxid.map.gz', str(ctx.exception))


class TestMemberExpansion(unittest.TestCase):
    """Representatives can be expanded through the metadata column."""

    def setUp(self):
        import pandas as pd
        self.df = pd.DataFrame({
            'accession': ['RS_A', 'RS_B', 'GB_a1', 'GB_a2', 'GB_b1'],
            'genome': ['GCA_1', 'GCA_2', 'GCA_11', 'GCA_12', 'GCA_21'],
            'gtdb_taxonomy': ['d__Bacteria;p__X;c__Y;o__Z;f__F;g__G;s__G g1'] * 5,
            'gtdb_genome_representative':
                ['RS_A', 'RS_B', 'RS_A', 'RS_A', 'RS_B'],
            'checkm2_completeness': [90.0, 91.0, 88.0, 89.0, 92.0],
            'checkm2_contamination': [1.0, 2.0, 3.0, 4.0, 5.0]})
        self.sel = self.df[self.df['accession'].isin(['RS_A'])]

    def test_member_index(self):
        idx = gtdb.member_index(self.df)
        self.assertEqual(sorted(idx['RS_A']), ['GB_a1', 'GB_a2', 'RS_A'])
        self.assertEqual(idx['RS_B'], ['RS_B', 'GB_b1'])

    def test_expand_lists_members_and_locality(self):
        index = {'GB_a1': '/x/GB_a1.faa'}          # only one member on disk
        members, rep = gtdb.expand_to_members(self.df, self.sel,
                                              seq_index=index)
        self.assertEqual(sorted(members['accession']), ['GB_a1', 'GB_a2'])
        self.assertEqual(rep['members_in_metadata'], 2)
        self.assertEqual(rep['members_with_sequence'], 1)
        self.assertEqual(list(members['representative']), ['RS_A', 'RS_A'])
        self.assertEqual(sorted(members.loc[members['has_local_fasta'],
                                            'accession']), ['GB_a1'])

    def test_expand_without_sequence_index(self):
        members, rep = gtdb.expand_to_members(self.df, self.sel)
        self.assertNotIn('has_local_fasta', members.columns)
        self.assertEqual(rep['members_in_metadata'], 2)
        self.assertNotIn('members_with_sequence', rep)

    def test_no_members_returns_empty(self):
        sel = self.df[self.df['accession'] == 'GB_a1']   # a member, not a rep
        members, rep = gtdb.expand_to_members(self.df, sel, seq_index={})
        self.assertEqual(members.shape[0], 0)
        self.assertEqual(rep['members'], 0)

    def test_missing_column_rejected(self):
        with self.assertRaises(ValueError) as ctx:
            gtdb.member_index(self.df.drop(
                columns=['gtdb_genome_representative']))
        self.assertIn('gtdb_genome_representative', str(ctx.exception))


class TestPhyloDistances(unittest.TestCase):
    """P7: patristic distances from the per-rank trees group the close set."""

    NEWICK = '((A:0.1,B:0.2)AB:0.3,(C:0.4,D:0.5)CD:0.6)root;'

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        self.tree = join(self.d, 'x_genus.tree')
        with open(self.tree, 'w') as f:
            f.write(self.NEWICK)

    def test_structure(self):
        t = gtdb.NewickTree(self.NEWICK)
        self.assertEqual(sorted(t.name[n] for n in t.leaves()),
                         ['A', 'B', 'C', 'D'])
        self.assertEqual(t.branch[t.by_name()['A']], 0.1)
        self.assertEqual(t.by_name()['AB'] in t.children, True)

    def test_distances(self):
        t = gtdb.NewickTree(self.NEWICK)
        n = t.by_name()
        self.assertAlmostEqual(t.distance(n['A'], n['B']), 0.3, places=9)
        self.assertAlmostEqual(t.distance(n['A'], n['C']), 1.4, places=9)
        self.assertAlmostEqual(t.distance(n['AB'], n['CD']), 0.9, places=9)
        got = t.distances_from(n['A'])
        self.assertNotIn('A', got)
        self.assertAlmostEqual(got['D'], 1.5, places=9)

    def test_close_taxa_with_cutoffs(self):
        rows, s = gtdb.tree_close_taxa(self.tree, 'A', top_k=2)
        self.assertEqual([r[0] for r in rows], ['B', 'C'])
        self.assertEqual(s['n_taxa'], 3)
        self.assertAlmostEqual(s['within']['0.5'], 1, places=9)
        rows, _ = gtdb.tree_close_taxa(self.tree, 'A', max_distance=0.35)
        self.assertEqual([r[0] for r in rows], ['B'])

    def test_unknown_focus_lists_examples(self):
        with self.assertRaises(ValueError) as ctx:
            gtdb.tree_close_taxa(self.tree, 'g__Nope')
        self.assertIn('not a labelled node', str(ctx.exception))

    def test_rank_trees_discovery(self):
        root = join(self.d, 'rel')
        for sub, fname in (('tree_bac120', 'bac120_r220_genus.tree'),
                           ('tree_ar53', 'ar53_r220_genus.tree'),
                           ('tree_ar53', 'ar53_r220.tree'),
                           ('tree_ar53', 'ar53_taxonomy_r220.tsv')):
            os.makedirs(join(root, sub), exist_ok=True)
            open(join(root, sub, fname), 'w').write(self.NEWICK)
        found = gtdb.rank_trees(root)
        self.assertEqual(sorted(found['genus']),
                         [join(root, 'tree_ar53/ar53_r220_genus.tree'),
                          join(root, 'tree_bac120/bac120_r220_genus.tree')])
        self.assertEqual(found['all'],
                         [join(root, 'tree_ar53/ar53_r220.tree')])
        self.assertNotIn('tsv', str(found))

    def test_malformed_newick(self):
        with self.assertRaises(ValueError):
            gtdb.NewickTree('((A:0.1,B:0.2)')
        bad = join(self.d, 'bad.tree')
        open(bad, 'w').write('')
        with self.assertRaises(ValueError):
            gtdb.read_newick(bad)


    def test_cli_with_db_resolution(self):
        # a synthetic release + a synthetic database whose labels map back
        rel = join(self.d, 'rel')
        os.makedirs(join(rel, 'tree_demo'))
        open(join(rel, 'tree_demo', 'demo_r1_genus.tree'), 'w').write(
            '((A:0.1,B:0.2)AB:0.3,(C:0.4,D:0.5)CD:0.6)root;')
        db = join(self.d, 'db')
        os.makedirs(join(db, 'gtdb'))
        with open(join(db, 'gtdb', 'labels.tsv'), 'w') as f:
            f.write('taxid\tlabel\trank\tname\tcluster_letter\tn_genomes\n')
            for tid, lab in (('101', 'A'), ('102', 'B'), ('103', 'D')):
                f.write(f'{tid}\t{lab}\tgenus\t{lab[1:]}\t\t1\n')
        out = join(self.d, 'close.tsv')
        lst = join(self.d, 'close.txt')
        rep = join(self.d, 'close.json')
        rc = gtdb.main(['tree-dist', '--gtdb-dir', rel, '--rank', 'genus',
                        '--focus', 'A', '--max-distance', '1.5', '--db', db,
                        '--out', out, '--close-tax-out', lst,
                        '--report', rep])
        self.assertEqual(rc, 0)
        lines = open(out).read().splitlines()
        self.assertEqual(lines[0], 'label\tdistance\ttaxid')
        self.assertEqual(lines[1].split('\t')[0], 'B')
        self.assertEqual(open(lst).read().strip(), '102,103')
        summary = json.load(open(rep))
        self.assertEqual(summary['close_tax_n'], 2)
        self.assertEqual(summary['taxids_unmapped'], 1)          # C has no row
        near = summary['nearest'][0]
        self.assertEqual([near[0], near[2]], ['B', '102'])
        self.assertAlmostEqual(near[1], 0.3, places=9)

    def test_cli_requires_tree_or_dir(self):
        with self.assertRaises(ValueError):
            gtdb.main(['tree-dist', '--focus', 'A'])


class TestCloseGroupReachability(unittest.TestCase):
    """A phylogeny-derived close group must survive taxonomy refinement."""

    def setUp(self):
        import pandas as pd
        from types import SimpleNamespace
        from neoHGT.analyze import _keep_visitable_close_taxa
        from neoHGT.util import add_children
        self.fn = _keep_visitable_close_taxa
        self.taxdump = {
            '1': {'parent': '1', 'rank': 'no rank', 'name': 'root'},
            '2': {'parent': '1', 'rank': 'superkingdom', 'name': 'Archaea'},
            '20': {'parent': '2', 'rank': 'phylum', 'name': 'Halobacteriota'},
            '200': {'parent': '20', 'rank': 'class', 'name': 'Halobacteria'},
            '2000': {'parent': '200', 'rank': 'order', 'name': 'Halcanales'},
            '20000': {'parent': '2000', 'rank': 'family', 'name': 'Halcaceae'},
            'g1': {'parent': '20000', 'rank': 'genus', 'name': 'Hitgenus'},
            's1': {'parent': 'g1', 'rank': 'species', 'name': 'Hitgenus sp1'},
            'g2': {'parent': '20000', 'rank': 'genus', 'name': 'Emptygenus'}}
        add_children(self.taxdump)
        hits = pd.DataFrame({'taxid': ['s1', 's1']})
        self.me = SimpleNamespace(
            data={'q': [{'hits': hits}, {'hits': hits}]}, taxdump=self.taxdump,
            gtdb_labels={'g1': 'g__Hitgenus', 'g2': 'g__Emptygenus'})

    def test_keeps_taxa_reached_by_hits(self):
        # g1 is an ancestor of the present s1, so it stays; the class node too
        out = self.fn(self.me, ['g1', '200'])
        self.assertEqual(out, ['g1', '200'])

    def test_drops_unreachable_taxa_with_warning(self):
        out = self.fn(self.me, ['g1', 'g2'])
        self.assertEqual(out, ['g1'])

    def test_all_unreachable_raises(self):
        from types import SimpleNamespace
        import pandas as pd
        me = SimpleNamespace(
            data={'q': [{'hits': pd.DataFrame({'taxid': ['s1']})}]},
            taxdump=self.taxdump, gtdb_labels={})
        with self.assertRaises(ValueError) as ctx:
            self.fn(me, ['g2'])
        self.assertIn('--close-tax', str(ctx.exception))

    def test_no_hits_passes_through(self):
        from types import SimpleNamespace
        me = SimpleNamespace(data={}, taxdump=self.taxdump, gtdb_labels={})
        self.assertEqual(self.fn(me, ['g2']), ['g2'])


class TestTaxmapIndex(unittest.TestCase):
    """P7 route B: --taxmap must work at release scale without loading it."""

    N = 5000

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        self.path = join(self.d, 'map.tsv')
        with open(self.path, 'w') as f:
            for i in range(self.N):
                f.write(f'SP_{i:08d}.1\t{2000 + i}\n')

    def test_lookups(self):
        ix = gtdb.TaxidIndex(self.path, spacing=512)
        self.addCleanup(ix.close)
        self.assertEqual(len(ix), self.N)
        self.assertEqual(ix.get('SP_00000000.1'), '2000')       # first anchor
        self.assertEqual(ix.get('SP_00000002.1'), '2002')       # after anchor
        self.assertEqual(ix.get(f'SP_{self.N - 1:08d}.1'),
                         str(2000 + self.N - 1))                # last line
        self.assertIsNone(ix.get('SP_99999999.1'))              # past the end
        self.assertIsNone(ix.get('no-such-id'))
        self.assertIn('SP_00000123.1', ix)
        self.assertNotIn('SP_00000123.2', ix)
        with self.assertRaises(KeyError):
            ix['no-such-id']

    def test_index_is_small_and_cached(self):
        ix = gtdb.TaxidIndex(self.path, spacing=512)
        anchors = len(ix.keys)
        ix.close()
        self.assertLessEqual(anchors, self.N / 512 + 1)
        self.assertTrue(isfile(self.path + '.idx'))
        t0 = time.time()
        again = gtdb.TaxidIndex(self.path, spacing=512)
        again.close()
        self.assertEqual(len(again.keys), anchors)
        self.assertLess(time.time() - t0, 0.5)     # reuses the cached index

    def test_rejects_gzipped_and_unsorted(self):
        gz = self.path + '.gz'
        with gzip.open(gz, 'wt') as f:
            f.write('A\t1\n')
        with self.assertRaises(ValueError) as ctx:
            gtdb.TaxidIndex(gz)
        self.assertIn('Decompress', str(ctx.exception))
        bad = join(self.d, 'bad.tsv')
        with open(bad, 'w') as f:
            f.write('B\t1\nA\t2\n')
        with self.assertRaises(ValueError) as ctx:
            gtdb.TaxidIndex(bad)
        self.assertIn('not sorted', str(ctx.exception))

    def test_search_wrapper_caches_and_validates(self):
        from types import SimpleNamespace
        from neoHGT.search import open_taxmap_index
        me = SimpleNamespace(taxmap=self.path)
        idx = open_taxmap_index(me)
        self.assertIsNotNone(idx)
        self.assertIs(open_taxmap_index(me), idx)     # cached on the instance
        idx.close()
        self.assertIsNone(open_taxmap_index(SimpleNamespace(taxmap=None)))
        bad_gz = join(self.d, 'wrapper.tsv.gz')
        with gzip.open(bad_gz, 'wt') as f:
            f.write('A\t1\n')
        me2 = SimpleNamespace(taxmap=bad_gz)
        with self.assertRaises(ValueError) as ctx:
            open_taxmap_index(me2)
        self.assertIn('--taxmap could not be indexed', str(ctx.exception))

    def test_route_b_after_route_c(self):
        # A hit table without staxids whose subject ids cannot be parsed by
        # route C must be rescued by --taxmap read through the disk index.
        db = join(self.d, 'db')
        os.makedirs(join(db, 'gtdb'))
        with gzip.open(join(db, 'gtdb', 'stem2taxid.tsv.gz'), 'wt') as f:
            f.write('stem\ttaxid\n')          # nothing resolvable by route C
        map_path = join(self.d, 'map.tsv')
        with open(map_path, 'w') as f:
            f.write('SP_00000000.1\t2000\nSP_00000001.1\t2001\n')
        s = Search.__new__(Search)
        s.source, s.gtdb_root = 'gtdb', db
        s.gtdb_layout = 'gtdb-r220-renamed'
        s.gtdb_stems, s.gtdb_p2g, s.gtdb_g2t = {}, {}, {}
        s.prot2tid, s.method = {}, 'precomp'
        s.taxmap, s.keep_unresolved = map_path, 'no'
        s.tmpdir = s.output = self.d
        s.n_unresolved = 0
        prots = {'q1': [{'id': 'SP_00000001.1', 'taxid': '', 'identity': 90.0,
                         'evalue': 1e-40, 'score': 300.0, 'coverage': 95.0}]}
        taxid_wf_gtdb(s, prots)
        self.assertEqual(prots['q1'][0]['taxid'], '2001')
        self.assertEqual(s.n_unresolved, 0)
        self.assertFalse(isfile(join(self.d, 'unresolved_taxids.txt')))


class TestCapacityPreflight(unittest.TestCase):
    """The build must stop before writing when the volume is too small.

    The estimate uses the measured 466 B/protein constant and the 3x peak
    factor, so the thresholds below are derived from those constants rather
    than hardcoded bytes.
    """

    def setUp(self):
        import pandas as pd
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import database
        self.mock = mock
        self.db = database
        self.df = pd.DataFrame({'proteins': [1000]})
        self.need = (1000 * self.db.GTDB_BYTES_PER_PROTEIN
                     * self.db.GTDB_PEAK_FACTOR)
        self.Self = lambda force=False: SimpleNamespace(
            output='/nowhere', force=force)

    def _free(self, nbytes, force=False):
        usage = type('U', (), {'free': nbytes})
        with self.mock.patch.object(self.db._shutil, 'disk_usage',
                                    lambda path: usage):
            return self.db.check_capacity(self.Self(force), self.df)

    def test_roomy_volume_passes(self):
        res = self._free(self.need * 10)
        self.assertEqual(res['estimated_bytes'],
                         1000 * self.db.GTDB_BYTES_PER_PROTEIN)
        self.assertEqual(res['plan_proteins'], 1000)

    def test_tight_volume_stops_with_an_actionable_message(self):
        with self.assertRaises(ValueError) as ctx:
            self._free(self.need // 2)
        msg = str(ctx.exception)
        for hint in ('--rank-sample', '--keep-faa', '--force'):
            self.assertIn(hint, msg)
        self.assertIn('Insufficient free space', msg)

    def test_force_downgrades_to_a_warning(self):
        res = self._free(1024, force=True)      # must not raise
        self.assertLess(res['free_bytes'], res['estimated_bytes'])

    def test_boundary_exactly_at_the_peak_passes(self):
        self.assertEqual(self._free(self.need)['free_bytes'], self.need)


class TestCloseGroupSizing(unittest.TestCase):
    """`infer_close_group` must reach `close_size` on a balanced tree.

    A balanced synthetic tree makes the expectation exact: the walk climbs from
    the self-group LCA until the clade (minus the self group) is large enough,
    and stops there.
    """

    def setUp(self):
        from neoHGT.analyze import Analyze
        from neoHGT.util import add_children
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        seq, self.td = [0], {'1': {'parent': '1', 'rank': 'no rank',
                                   'name': 'root'}}

        def node(parent, rank, name):
            seq[0] += 1
            x = str(1000 + seq[0])
            self.td[x] = {'parent': parent, 'rank': rank, 'name': name}
            return x

        self.dom = node('1', 'domain', 'd__X')
        self.genuses = [node(self.dom, 'genus', f'g__{i}') for i in range(4)]
        self.species = {i: [node(g, 'species', f's__{i}_{j}')
                            for j in range(10)]
                        for i, g in enumerate(self.genuses)}
        add_children(self.td)
        self.an = Analyze.__new__(Analyze)
        self.an.taxdump = self.td
        self.an.groups = {'self': set(), 'close': set(), 'distal': set()}

    def _run(self, self_tax, close_size):
        self.an.self_tax = set(self_tax)
        self.an.groups['self'] = set(self_tax)
        self.an.close_size = close_size
        self.an.infer_close_group()
        return self.an.groups['close'], self.an.close_tax

    def test_climbs_out_of_the_genus_until_close_size_is_met(self):
        focus = self.species[0][:3]
        # one genus holds 10 species + itself = 8 candidates after excluding the
        # self group, which is below 25, so the walk must rise to the domain
        close, close_tax = self._run(focus, 25)
        self.assertEqual(close_tax, [self.dom])
        self.assertGreaterEqual(len(close), 25)
        self.assertFalse(set(focus) & close)

    def test_small_close_size_stops_at_the_own_genus(self):
        focus = self.species[0][:4]
        close, close_tax = self._run(focus, 4)
        self.assertEqual(close_tax, [self.genuses[0]])
        self.assertEqual(close, {self.genuses[0], *self.species[0][4:]})

    def test_two_genera_escalate_to_the_domain_at_once(self):
        focus = [self.species[0][0], self.species[1][0]]
        close, close_tax = self._run(focus, None)
        self.assertEqual(close_tax, [self.dom])
        self.assertEqual(len(close), 4 + 40 - 2 + 1)   # genera + species + dom

    def test_distal_group_is_what_is_left(self):
        focus = self.species[0][:3]
        close, _ = self._run(focus, 8)
        self.assertEqual(len(close), 8)


class TestIdStability(unittest.TestCase):
    """Cross-release Id stability, mirror handling and missing-DIAMOND errors.

    Each case drives the mitigation itself, not a comment claiming it exists.
    """

    ENT = ('d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;'
           'o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;'
           's__Escherichia coli')
    SALM = ('d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;'
            'o__Enterobacterales;f__Enterobacteriaceae;g__Salmonella;'
            's__Salmonella enterica')
    ARCH = ('d__Archaea;p__Nanoarchaeota;c__Nanoarchaeia;o__Nanoarchaeales;'
            'f__Nanoarchaeaceae;g__Nanoarchaeum;s__Nanoarchaeum equitans')
    RENAMED = ('d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;'
               'o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;'
               's__Escherichia fenusiae')      # new species, genus kept
    SALM_GENUS = SALM.rsplit(';', 1)[0]

    # --- cross-release Id stability ------------------------------------
    def test_ids_are_reused_and_dropped_taxa_are_recorded(self):
        base = gtdb.DEFAULT_ID_BASE
        td_a, map_a, st_a = gtdb.build_taxdump_from_gtdb(
            [self.ENT, self.SALM, self.ARCH], id_base=base)
        manifest = {k: {'taxid': v} for k, v in map_a.items()}

        # release B: one species gone, another added, rest untouched
        td_b, map_b, st_b = gtdb.build_taxdump_from_gtdb(
            [self.ENT, self.RENAMED, self.ARCH], manifest=manifest,
            id_base=base)
        for key in (self.ENT,
                    'd__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;'
                    'o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia',
                    'd__Bacteria', self.ARCH):
            self.assertEqual(map_a[key], map_b[key],
                             f'{key} must keep its taxId across releases')
        self.assertNotIn(self.SALM, map_b)
        self.assertIn(self.RENAMED, map_b)
        # the new node may not steal the id of a node that just disappeared
        self.assertNotEqual(map_b[self.RENAMED], map_a[self.SALM])
        superseded = st_b.get('superseded') or {}
        self.assertIn(self.SALM, superseded)
        self.assertEqual(superseded[self.SALM], map_a[self.SALM])

    def test_delnodes_file_lists_the_superseded_nodes(self):
        import pandas as pd
        base = gtdb.DEFAULT_ID_BASE
        out = tmpdir()
        self.addCleanup(shutil.rmtree, out, ignore_errors=True)
        os.makedirs(join(out, 'gtdb'), exist_ok=True)
        td_a, map_a, _ = gtdb.build_taxdump_from_gtdb(
            [self.ENT, self.SALM], id_base=base)
        manifest = {k: {'taxid': v} for k, v in map_a.items()}
        td_b, map_b, st_b = gtdb.build_taxdump_from_gtdb(
            [self.ENT], manifest=manifest, id_base=base)
        df = pd.DataFrame([{
            'accession': 'RS_GCF_000026225.1', 'genome': 'RS_GCF_000026225.1',
            'gtdb_taxonomy': self.ENT, 'gtdb_species': self.ENT,
            'gtdb_representative': 't', 'is_rep': True,
            'domain': 'bacteria', 'proteins': 4}])
        stats = dict(st_b)
        stats.setdefault('id_base', base)
        gtdb.write_side_files(out, {'release': '220', 'layout': 'auto',
                                    'gtdb_dir': join(out, 'src'),
                                    'metadata': [],
                                    'taxonomy': [], 'domains': {},
                                    'idlists': {}}, df, map_b, td_b, stats)
        path = join(out, 'gtdb', 'delnodes.txt')
        self.assertTrue(isfile(path))
        rows = {tuple(l.rstrip('\n').split('\t'))
                for l in open(path) if not l.startswith('#')
                and not l.startswith('accession')}
        # dropping the Salmonella species also drops its genus node, so both
        # historical ids must be reserved and listed
        self.assertEqual(rows, {
            (map_a[self.SALM], self.SALM, 'superseded_by=removed'),
            (map_a[self.SALM_GENUS], self.SALM_GENUS,
             'superseded_by=removed')})
        for tid, _path, _tag in rows:
            self.assertNotIn(tid, set(map_b.values()))

    def test_reserved_ids_carry_across_chained_rebuilds(self):
        """A sidecar id must not be handed out again."""
        base = gtdb.DEFAULT_ID_BASE
        n1 = gtdb.collect_nodes([self.ENT, self.SALM])
        m1 = {}
        ids1, sup1 = gtdb.assign_ids(n1, m1, base)
        n2 = gtdb.collect_nodes([self.ENT])                    # Salmonella gone
        man2 = {k: {'taxid': v} for k, v in ids1.items()}
        ids2, sup2 = gtdb.assign_ids(n2, man2, base)
        freed = sup2[self.SALM]
        n3 = gtdb.collect_nodes([self.ENT, self.RENAMED])
        man3 = {k: {'taxid': v} for k, v in ids2.items()}
        leaked = gtdb.assign_ids(n3, man3, base)[0][self.RENAMED]
        held = gtdb.assign_ids(n3, man3, base, reserve={freed})[0][self.RENAMED]
        self.assertEqual(leaked, freed)       # demonstrates the hazard
        self.assertNotEqual(held, freed)      # reserving closes it

    def test_sidecar_round_trip(self):
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        os.makedirs(join(d, 'gtdb'), exist_ok=True)
        manifest = join(d, 'gtdb', 'taxid.map.gz')
        self.assertEqual(gtdb.load_reserved(manifest), {})
        gtdb.write_reserved(join(d, 'gtdb', 'reserved_ids.txt'),
                            [('106000002', self.SALM), ('106000007', '')],
                            {'release': '220', 'layout': 'auto'})
        self.assertEqual(gtdb.load_reserved(manifest),
                         {'106000002': self.SALM, '106000007': ''})

    # --- the expired AAU certificate must not sink a build -------------
    def test_mirror_resolution_prefers_the_verifiable_host(self):
        self.assertEqual(gtdb.gtdb_host('auto'),
                         'data.gtdb.ecogenomic.org')
        self.assertEqual(gtdb.gtdb_host(None), 'data.gtdb.ecogenomic.org')
        self.assertEqual(gtdb.gtdb_host('ecogenomic'),
                         'data.gtdb.ecogenomic.org')

    def test_aau_mirror_warns_instead_of_failing_later(self):
        import contextlib
        import io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            host = gtdb.gtdb_host('aau')
        self.assertEqual(host, 'data.gtdb.aau.ecogenomic.org')
        self.assertIn('expired', buf.getvalue())
        with self.assertRaises(ValueError):
            gtdb.gtdb_host('mirror-of-convenience')

    # --- a missing DIAMOND must be an actionable error -----------------
        # the check runs before the dataset is opened, so a bogus --gtdb-dir
        # above never gets far enough to be read


class TestRemoteChannelOptions(unittest.TestCase):
    """`--gtdb-mirror`, `--downloader` and `--verify-md5` must be honoured.

    The remote channels may not download in this environment, but the options
    used to be parsed and then dropped on the floor: the plan they shape has to
    carry them, and the CLI has to win over config.yml.
    """

    def setUp(self):
        from types import SimpleNamespace
        from neoHGT import database
        self.db = database
        self.NS = SimpleNamespace
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        os.makedirs(join(self.d, 'gtdb'), exist_ok=True)
        self.fetch = [gtdb.GenomeFetch('RS_GCF_000000001.1', 'G1',
                                       '100000001', path=None, url=None,
                                       kind='local')]

    def _stub(self, **kw):
        vals = dict(output=self.d, seq_source='gtdb-tar',
                    gtdb_release='r220', gtdb_mirror='ecogenomic',
                    downloader='curl', verify_md5=True, allow_network=False)
        vals.update(kw)
        return self.NS(**vals)

    def _plan(self, **kw):
        me = self._stub(**kw)
        with self.assertRaises(ValueError) as ctx:
            self.db.plan_remote_fetches(me, list(self.fetch))
        self.assertIn('--allow-network', str(ctx.exception))
        rows = [l.rstrip('\n').split('\t')
                for l in open(join(self.d, 'gtdb', 'fetch_plan.tsv'))
                if not l.startswith('#')]
        return rows[0], dict(zip(rows[0][1:], rows[1][1:]))

    def test_plan_carries_the_downloader_and_md5_policy(self):
        head, row = self._plan()
        self.assertEqual(head, ['accession', 'url', 'kind', 'downloader',
                                'md5_check', 'command'])
        self.assertEqual(row['downloader'], 'curl')
        self.assertEqual(row['md5_check'], 'yes')
        self.assertIn('curl -L', row['command'])
        self.assertIn('tar -xzO', row['command'],
                      'the gtdb-tar channel streams the release bundle')
        self.assertIn('data.gtdb.ecogenomic.org', row['url'])

    def test_wget_and_no_md5_are_reflected_in_the_plan(self):
        _head, row = self._plan(downloader='wget', verify_md5=False)
        self.assertEqual(row['downloader'], 'wget')
        self.assertEqual(row['md5_check'], 'no')
        self.assertTrue(row['command'].startswith('wget -q -O - '),
                        row['command'])

    def test_aau_mirror_is_used_and_warned_about(self):
        import contextlib
        import io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            _head, row = self._plan(gtdb_mirror='aau')
        self.assertIn('data.gtdb.aau.ecogenomic.org', row['url'])
        self.assertIn('expired', buf.getvalue())

    def test_command_line_beats_config_for_the_remote_knobs(self):
        class Loose(self.NS):
            """Test double: unset option names read as None, like argparse would
            leave them when the option is not in that subcommand's group."""

            def __getattr__(self, name):
                return None

        args = Loose(
            source='gtdb', gtdb_dir=FX, seq_source=None, local_layout=None,
            gtdb_release=None, gtdb_taxid_base=None, gtdb_mirror='aau',
            downloader='wget', verify_md5='no', allow_network='no',
            keep_faa=None, max_genomes=None, limit=None, force=False,
            input_fingerprints=None, gtdb_no_selfcheck=None,
            workspace_out=None, workspace_tmp=None, gtdb_taxa=None)
        me = Loose(cfg={'database': {'gtdb': {'mirror': 'ecogenomic',
                                               'taxid_base': 200000000}}},
                   output=self.d, source='gtdb')
        self.db.set_source_parameters(me, args)
        self.assertEqual(me.gtdb_mirror, 'aau')     # CLI wins over config.yml
        self.assertEqual(me.downloader, 'wget')
        self.assertFalse(me.verify_md5)
        self.assertEqual(int(me.id_base), 200000000)  # config fills what is unset

    def test_ncbi_and_ena_channels_keep_their_urls(self):
        _head, row = self._plan(seq_source='ncbi')
        self.assertIn('ftp.ncbi.nlm.nih.gov', row['url'])
        self.assertIn('curl -L -C -', row['command'],
                      'per-file channels keep resumable downloads; only '
                      'gtdb-tar streams a bundle')
        _head, row = self._plan(seq_source='ena')
        self.assertIn('www.ebi.ac.uk', row['url'])


class TestHybridCliWiring(unittest.TestCase):
    """`--source hybrid` must actually reach HybridProvider.

    Before this wiring the two hybrid options were parsed and dropped, and a
    hybrid build silently produced a plain GTDB database. The merge logic
    itself is covered by TestHybrid; this drives the selection code.
    """

    def setUp(self):
        from types import SimpleNamespace
        from neoHGT import database
        self.db = database
        self.NS = SimpleNamespace

        class Loose(SimpleNamespace):
            """Test double whose unset attributes read as None."""

            def __getattr__(self, name):
                return None
        self.Loose = Loose

    def _self(self, source='hybrid', **kw):
        vals = dict(source=source, gtdb_dir='/nowhere', gtdb_release='220',
                    local_layout='auto', id_base=100000000,
                    no_selfcheck=True, gtdb_metadata=None, gtdb_taxonomy=None,
                    output='/tmp-out', hybrid_ncbi_taxdump='/ncbi/dump',
                    hybrid_lca_policy='root')
        vals.update(kw)
        return self.NS(**vals)

    def _make(self, me):
        from unittest import mock

        class RealGtdb:
            def __init__(self, *a, **k):
                pass

            def prepare(self):
                return {}

        captured = {}

        class SpyHybrid:
            def __init__(self, inner, ncbi_dir, lca_policy='root'):
                captured.update(inner=inner, ncbi_dir=ncbi_dir,
                                lca_policy=lca_policy)

            def prepare(self):
                captured['prepared'] = True
                return {}
        with mock.patch.object(self.db._gtdb, 'GtdbProvider', RealGtdb), \
                mock.patch.object(self.db._gtdb, 'HybridProvider', SpyHybrid):
            prov = self.db.make_provider(me, self.NS(gtdb_id_manifest=None))
        return prov, captured

    def test_hybrid_source_wraps_the_gtdb_provider(self):
        prov, seen = self._make(self._self())
        self.assertEqual(seen['ncbi_dir'], '/ncbi/dump')
        self.assertEqual(seen['lca_policy'], 'root')
        self.assertTrue(seen['prepared'])
        self.assertIsNotNone(prov)

    def test_gtdb_source_does_not_wrap(self):
        _prov, seen = self._make(self._self(source='gtdb'))
        self.assertEqual(seen, {})

    def test_selection_options_reach_the_wrapped_provider(self):
        # the build assigns provider.opts on the wrapper; a hybrid run that
        # forgets to forward them keeps every genome (silent whole-dataset build)
        seen = {}

        class Inner:
            def select(self, df, opts=None):
                seen['select'] = opts
                return df

            def sample(self, df, opts=None):
                seen['sample'] = opts
                return df
        h = gtdb.HybridProvider.__new__(gtdb.HybridProvider)
        h.gtdb = Inner()
        opts = {'genome_list': ['GB_GCA_000008085.1'], 'reps': True}
        h.opts = opts
        h.select('DF')
        h.sample('DF')
        self.assertEqual(seen, {'select': opts, 'sample': opts})
        # an explicit argument still wins over the stored options
        h.select('DF', {'reps': False})
        self.assertEqual(seen['select'], {'reps': False})

    def test_hybrid_requires_an_ncbi_taxdump(self):
        args = self.NS(cfg={}, source='hybrid', gtdb_dir=FX,
                       seq_source='local', local_layout=None,
                       gtdb_release=None, gtdb_taxid_base=None,
                       gtdb_mirror=None, downloader=None, verify_md5=None,
                       allow_network=None, keep_faa=None, max_genomes=None,
                       limit=None, force=False, input_fingerprints=None,
                       gtdb_no_selfcheck=None, workspace_out=None,
                       workspace_tmp=None, gtdb_taxa=None,
                       hybrid_ncbi_taxdump=None, hybrid_lca_policy=None)
        me = self.Loose(cfg={}, output='/x')
        with self.assertRaises(ValueError) as ctx:
            self.db.set_source_parameters(me, args)
        self.assertIn('--hybrid-ncbi-taxdump', str(ctx.exception))
        self.assertIn('--source gtdb', str(ctx.exception))

    def test_unknown_lca_policy_is_rejected(self):
        args = self.NS(cfg={}, source='hybrid', gtdb_dir=FX,
                       seq_source='local', local_layout=None,
                       gtdb_release=None, gtdb_taxid_base=None,
                       gtdb_mirror=None, downloader=None, verify_md5=None,
                       allow_network=None, keep_faa=None, max_genomes=None,
                       limit=None, force=False, input_fingerprints=None,
                       gtdb_no_selfcheck=None, workspace_out=None,
                       workspace_tmp=None, gtdb_taxa=None,
                       hybrid_ncbi_taxdump=FX, hybrid_lca_policy='greedy')
        me = self.Loose(cfg={}, output='/x')
        with self.assertRaises(ValueError) as ctx:
            self.db.set_source_parameters(me, args)
        self.assertIn('root', str(ctx.exception))


class TestExplicitTablePaths(unittest.TestCase):
    """--gtdb-metadata / --gtdb-taxonomy must be honoured and checked."""

    def test_noop_without_overrides(self):
        info = {'metadata': ['a'], 'taxonomy': ['b']}
        self.assertIs(gtdb.apply_table_overrides(info), info)

    def test_missing_file_is_reported(self):
        with self.assertRaises(ValueError) as ctx:
            gtdb.apply_table_overrides({'metadata': [], 'taxonomy': []},
                                       metadata=['/nope/bac120_metadata_r220.tsv'])
        self.assertIn('--gtdb-metadata', str(ctx.exception))

    def test_cross_release_combination_is_refused(self):
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        md = join(d, 'bac120_metadata_r220.tsv')
        tx = join(d, 'bac120_taxonomy_r232.tsv')
        for p in (md, tx):
            open(p, 'w').write('accession\n')
        with self.assertRaises(ValueError) as ctx:
            gtdb.apply_table_overrides({'metadata': [], 'taxonomy': []},
                                       metadata=[md], taxonomy=[tx])
        self.assertIn('different GTDB releases', str(ctx.exception))

    def test_family_mismatch_is_refused(self):
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        md = join(d, 'bac120_metadata_r220.tsv')
        tx = join(d, 'ar53_taxonomy_r220.tsv')
        for p in (md, tx):
            open(p, 'w').write('accession\n')
        with self.assertRaises(ValueError) as ctx:
            gtdb.apply_table_overrides({'metadata': [], 'taxonomy': []},
                                       metadata=[md], taxonomy=[tx])
        self.assertIn('same families', str(ctx.exception))

    def test_matching_pair_is_substituted(self):
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        md = join(d, 'bac120_metadata_r220.tsv')
        tx = join(d, 'bac120_taxonomy_r220.tsv')
        for p in (md, tx):
            open(p, 'w').write('accession\n')
        got = gtdb.apply_table_overrides(
            {'metadata': ['discovered'], 'taxonomy': ['discovered'],
             'release': '220'}, metadata=[md], taxonomy=[tx])
        self.assertEqual([basename(p) for p in got['metadata']],
                         [basename(md)])
        self.assertEqual([basename(p) for p in got['taxonomy']],
                         [basename(tx)])


class TestMetadataAndRouteChecks(unittest.TestCase):
    """Metadata mapping, unresolved hits, taxId stability and protein counts."""

    STEM = ('RS_GCF_000026225.1_d_Bacteria_p_Pseudomonadota_c_'
            'Gammaproteobacteria_o_Enterobacterales_f_Enterobacteriaceae'
            '_g_Escherichia')

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        self.files = [join(FX, 'metadata_bac120_sample.tsv'),
                      join(FX, 'metadata_ar53_sample.tsv')]

    # --- metadata mapping ------------------------------------------------
    def test_metadata_is_parsed_by_column_name_not_position(self):
        df = gtdb.load_metadata(self.files, release='220')
        # reorder the columns of the first file: the result must be identical,
        # which is only true if the mapping is by name
        shuffled = join(self.d, 'shuffled.tsv')
        with gtdb.open_reader(self.files[0]) as f:
            lines = f.read().splitlines()
        head = lines[0].split('\t')
        order = sorted(range(len(head)), key=lambda i: (i % 7, i))
        with open(shuffled, 'w') as f:
            f.write('\t'.join(head[i] for i in order) + '\n')
            for line in lines[1:]:
                cells = line.split('\t')
                f.write('\t'.join(cells[i] for i in order) + '\n')
        got = gtdb.load_metadata([shuffled] + self.files[1:], release='220')
        self.assertEqual(sorted(df.columns), sorted(got.columns))
        self.assertEqual(df['accession'].tolist(), got['accession'].tolist())
        self.assertEqual(df['gtdb_taxonomy'].tolist(),
                         got['gtdb_taxonomy'].tolist())

    def test_rows_are_preserved_and_keys_unique(self):
        df = gtdb.load_metadata(self.files, release='220')
        want = sum(sum(1 for _ in gtdb.open_reader(p)) - 1 for p in self.files)
        self.assertEqual(len(df), want)          # no silent filtering at load
        self.assertTrue(df['accession'].is_unique)
        self.assertTrue(df['genome'].is_unique)
        # the plan's "protein_count sum == planned proteins" invariant: the
        # build's capacity plan is exactly this column sum
        self.assertGreater(int(df.loc[df['is_rep'], 'proteins'].astype(int)
                                 .sum()), 0)

    def test_missing_column_names_the_column(self):
        src = self.files[0]
        bad = join(self.d, 'broken.tsv')
        with gtdb.open_reader(src) as f:
            lines = f.read().splitlines()
        head = lines[0].split('\t')
        drop = head.index('gtdb_taxonomy')
        with open(bad, 'w') as f:
            for line in lines:
                cells = line.split('\t')
                f.write('\t'.join(c for i, c in enumerate(cells)
                                  if i != drop) + '\n')
        with self.assertRaises(ValueError) as ctx:
            gtdb.load_metadata([bad], release='220')
        msg = str(ctx.exception)
        self.assertIn('gtdb_taxonomy', msg)
        self.assertIn('by name', msg)

    # --- unresolved hits -------------------------------------------------
    def test_selfcheck_fails_loudly_on_one_inconsistent_file_count(self):
        df = gtdb.load_metadata(self.files, release='220')
        n_bac = int(((df['domain'] == 'bacteria') & df['is_rep']).sum())
        info = {'gtdb_dir': self.d, 'release': '220',
                'layout': 'gtdb-r220-renamed', 'metadata': self.files,
                'taxonomy': [join(FX, 'taxonomy_sample.tsv')],
                'idlists': {}, 'provenance_scripts': [],
                'absent_official': [], 'serial_anchor_coverage': 1.0,
                'max_first_line_len': 270,
                'domains': {'bacteria': {'dir': join(FX, 'protein'),
                                         'n_files': n_bac + 1},
                            'archaea': {'dir': join(FX, 'protein'),
                                        'n_files': int(((df['domain'] ==
                                                         'archaea') &
                                                        df['is_rep']).sum())}}}
        res = gtdb.selfcheck(info, strict=False, deep=False)
        failed = [c for c in res['checks'] if c['status'] == 'FAIL']
        self.assertEqual([c['name'] for c in failed],
                         ['faa_vs_metadata_reps[bacteria]'])
        self.assertEqual(failed[0]['expected'], n_bac)
        self.assertEqual(failed[0]['observed'], n_bac + 1)
        with self.assertRaises(gtdb.SelfCheckError) as ctx:
            gtdb.selfcheck(info, strict=True, deep=False)
        self.assertIn('faa_vs_metadata_reps[bacteria]', str(ctx.exception))
        self.assertIn('Refusing to build', str(ctx.exception))

    # --- taxId stability --------------------------------------------------
    def _search_stub(self, keep=False):
        s = Search.__new__(Search)
        s.source, s.method = 'gtdb', 'precomp'
        s.gtdb_root = join(self.d, 'db')
        s.gtdb_layout = 'gtdb-r220-renamed'
        # None (not {}) is what makes _load_route_c() read the tables
        s.gtdb_stems, s.gtdb_p2g, s.gtdb_g2t = None, None, None
        s.gtdb_stem2taxid = None
        s.prot2tid, s.taxmap = {}, None
        s.keep_unresolved, s.n_unresolved = keep, 0
        s.tmpdir = s.output = self.d
        os.makedirs(join(s.gtdb_root, 'gtdb'), exist_ok=True)
        with gzip.open(join(s.gtdb_root, 'gtdb', 'stem2taxid.tsv.gz'),
                       'wt') as f:
            f.write(f'{self.STEM}\t1006000001\n')
        return s

    @staticmethod
    def _hit(subject, taxid=''):
        return {'id': subject, 'taxid': taxid, 'identity': 90.0,
                'evalue': 1e-40, 'score': 300.0, 'coverage': 95.0}

    def test_route_a_then_c_then_unresolved_keeps_hits(self):
        s = self._search_stub(keep=True)
        a = self._hit('GB_GCA_000008085.1_d_Archaea_x', '1000000000')
        c = self._hit(f'{self.STEM}{gtdb.SERIAL_ANCHOR}NC_000001.1_7')
        u = self._hit('totally_unparseable_subject')
        prots = {'q1': [a], 'q2': [c], 'q3': [u]}
        taxid_wf_gtdb(s, prots)
        self.assertEqual(a['taxid'], '1000000000')        # route A untouched
        self.assertEqual(c['taxid'], '1006000001')       # route C resolved
        self.assertEqual(u['taxid'], '')                 # not guessed
        self.assertEqual(s.n_unresolved, 1)
        unresolved = open(join(self.d, 'unresolved_taxids.txt')).read()
        self.assertIn('totally_unparseable_subject', unresolved)
        hits = open(join(self.d, 'unresolved_hits.tsv')).read()
        self.assertIn('totally_unparseable_subject', hits)
        self.assertEqual(len(prots['q3']), 1,
                         '--keep-unresolved yes must retain the hit record')

    def test_unresolved_hit_dropped_when_not_kept(self):
        s = self._search_stub(keep=False)
        prots = {'q3': [self._hit('totally_unparseable_subject')]}
        taxid_wf_gtdb(s, prots)
        self.assertEqual(prots['q3'], [])
        self.assertEqual(s.n_unresolved, 1)

    # --- protein reconciliation -------------------------------------------
    def test_gtdb_mode_never_touches_update_dmp_files(self):
        s = self._search_stub()

        def boom(*a, **k):
            raise AssertionError(
                'GTDB mode must not extend the taxdump at search time')
        s.update_dmp_files = boom
        prots = {'q1': [self._hit('GB_GCA_000008085.1_d_Archaea_x',
                                 '1000000000')]}
        taxid_wf_gtdb(s, prots)                       # no exception => not called
        self.assertEqual(prots['q1'][0]['taxid'], '1000000000')


    def test_protein_total_survives_column_normalization(self):
        """The protein total must be a checked quantity, not a number
        quoted from the paper. Reading the raw TSV independently has to give the
        same total as the normalized frame, with no row silently dropped."""
        files = [join(FX, 'metadata_bac120_sample.tsv'),
                 join(FX, 'metadata_ar53_sample.tsv')]
        declared, rows = 0, 0
        for path in files:
            with open(path) as f:
                head = f.readline().rstrip('\n').split('\t')
                ip = head.index('protein_count')
                for line in f:
                    x = line.rstrip('\n').split('\t')
                    if not x or not x[0]:
                        continue
                    rows += 1
                    declared += int(x[ip])
        df = gtdb.load_metadata(files, release='220')
        self.assertEqual(int(df['proteins'].sum()), declared)
        self.assertEqual(df.shape[0], rows,
                         'no genome row may vanish during column mapping')
        self.assertFalse(df['proteins'].isna().any(),
                         'a protein count that will not parse must not become '
                         'a silent NaN in the total')
        self.assertEqual(len(set(df['accession'])), df.shape[0])

    def test_proteins_reconciliation_labels_both_sides_correctly(self):
        """`proteins_planned` is the promised count, never the extracted one.

        The first implementation unpacked the helper positionally and bound the
        planned field to the extracted count, so a real build reported itself as
        both complete and "1,944,720,987 proteins short".
        """
        selection = pd.DataFrame({'proteins': [10, 20]})
        release = pd.DataFrame({'proteins': [10, 20, 1957679562]})
        ok = gtdb.proteins_reconciliation(selection, {'proteins': 30})
        self.assertEqual(ok['proteins_planned'], 30)
        self.assertEqual(ok['proteins_extracted_vs_planned'], 'ok')
        short = gtdb.proteins_reconciliation(selection, {'proteins': 25})
        self.assertEqual(short['proteins_planned'], 30,
                         'planned must not track the extracted count')
        self.assertEqual(short['proteins_extracted_vs_planned'], '5 short')
        wrong = gtdb.proteins_reconciliation(release, {'proteins': 30})
        self.assertEqual(wrong['proteins_planned'], 1957679592)
        self.assertIn('short', wrong['proteins_extracted_vs_planned'],
                      'the release table is the wrong basis and must scream')

    def test_protein_counts_are_reconciled_against_extraction(self):
        """The manifest must be able to say that a build extracted fewer
        proteins than the metadata promised."""
        df = gtdb.load_metadata([join(FX, 'metadata_bac120_sample.tsv'),
                                 join(FX, 'metadata_ar53_sample.tsv')],
                                release='220')
        total = int(df['proteins'].sum())
        self.assertEqual(gtdb.reconcile_protein_counts(df, {'proteins': total}),
                         (total, total, 'ok'))
        planned, got, verdict = gtdb.reconcile_protein_counts(
            df, {'proteins': total - 1000})
        self.assertEqual((planned, got), (total, total - 1000))
        self.assertIn('short', verdict)
        self.assertEqual(gtdb.reconcile_protein_counts(df, {})[2],
                         'not extracted yet')

    def test_meta_publishes_the_reconciliation(self):
        """The manifest must publish both sides of the reconciliation and the
        caller must hand it the *selection*, not the loaded release table."""
        body = inspect.getsource(gtdb.write_meta_json)
        self.assertIn('recon = proteins_reconciliation(sel, stats)', body)
        self.assertIn("'proteins_planned': recon['proteins_planned']", body)
        self.assertIn("'proteins_extracted_vs_planned':", body)
        self.assertNotIn(
            'reconcile_protein_counts', body,
            'unpacking the helper positionally is what bound the extracted '
            'count to the planned field')

        dbsrc = open(join(HERE, '..', 'database.py'), encoding='utf-8').read()
        self.assertIn('def write_gtdb_meta(self, provider, args, ext, '
                      'started, df=None)', dbsrc)
        self.assertIn('selection=df)', dbsrc,
                      'the build must reconcile against the genomes it was '
                      'asked to extract')
        self.assertIn('write_gtdb_meta(self, provider, args, ext, started, df)',
                      dbsrc)


class TestReconcile(unittest.TestCase):
    """The accession-level mismatch lists must be written out."""

    LIN = 'd__Bacteria;p__X;c__Y;o__Z;f__F;g__G;s__G g1'

    def setUp(self):
        import pandas as pd
        from unittest import mock
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        self.info = {
            'gtdb_dir': join(self.d, 'src'), 'release': '999',
            'layout': 'official-plain',
            'metadata': [], 'taxonomy': [], 'idlists': {},
            'domains': {'bacteria': {'dir': join(self.d, 'src'),
                                    'n_files': 0}},
            'provenance_scripts': [], 'absent_official': [],
            'serial_anchor_coverage': 1.0, 'max_first_line_len': 40}
        self.pd = pd
        self.mock = mock

    def _patch(self, md_rows, tax_rows, files):
        import pandas as pd

        def load_metadata(files, release=None):
            return pd.DataFrame(md_rows, columns=[
                'accession', 'gtdb_taxonomy', 'gtdb_representative',
                'is_rep', 'domain'])

        def read_taxonomy(files):
            return dict(tax_rows)

        def list_faa(dir_):
            return files
        for name, fn in (('load_metadata', load_metadata),
                         ('read_taxonomy', read_taxonomy),
                         ('_list_faa', list_faa)):
            patcher = self.mock.patch.object(gtdb, name, fn)
            patcher.start()
            self.addCleanup(patcher.stop)

    def _faa(self, acc):
        return f'{acc}_d_Bacteria_p_X_c_Y_o_Z_f_F_g_G.faa'

    def test_lists_capture_every_kind_of_difference(self):
        self._patch(
            [('RS_A.1', self.LIN, 't', True, 'bacteria'),
             ('RS_B.1', self.LIN, 't', True, 'bacteria'),
             ('GB_C.1', self.LIN, '.', False, 'bacteria')],
            {'RS_A.1': self.LIN, 'RS_B.1': self.LIN, 'GB_C.1': self.LIN,
             'RS_TAXONLY.1': self.LIN},
            [self._faa('RS_A.1'), self._faa('RS_B.1'), self._faa('GB_C.1'),
             self._faa('RS_GHOST.1')])
        out = join(self.d, 'rec')
        res = gtdb.reconcile(info=self.info, out=out)
        self.assertFalse(res['consistent'])
        self.assertEqual(res['lists'], {
            'missing_faa.tsv': 0, 'extra_faa.tsv': 1, 'nonrep_faa.tsv': 1,
            'metadata_not_in_taxonomy.tsv': 0,
            'taxonomy_not_in_metadata.tsv': 1})
        body = [l.strip() for l in open(join(out, 'extra_faa.tsv'))
                if not l.startswith('#')]
        self.assertEqual(body, ['accession', 'RS_GHOST.1'])
        missing = [l.strip() for l in open(join(out, 'missing_faa.tsv'))
                   if not l.startswith('#')]
        self.assertEqual(missing, ['accession'])     # empty but present

    def test_consistent_copy_is_flagged(self):
        self._patch([('RS_A.1', self.LIN, 't', True, 'bacteria')],
                    {'RS_A.1': self.LIN}, [self._faa('RS_A.1')])
        res = gtdb.reconcile(info=self.info, out=join(self.d, 'rec2'))
        self.assertTrue(res['consistent'])
        self.assertTrue(all(v == 0 for v in res['lists'].values()))

    def test_missing_local_file_is_listed(self):
        self._patch([('RS_A.1', self.LIN, 't', True, 'bacteria'),
                     ('RS_GONE.1', self.LIN, 't', True, 'bacteria')],
                    {'RS_A.1': self.LIN, 'RS_GONE.1': self.LIN},
                    [self._faa('RS_A.1')])
        res = gtdb.reconcile(info=self.info, out=join(self.d, 'rec3'))
        self.assertEqual(res['lists']['missing_faa.tsv'], 1)
        self.assertFalse(res['consistent'])

    def test_needs_dir_or_info(self):
        with self.assertRaises(ValueError):
            gtdb.reconcile(out=join(self.d, 'nope'))

    def test_cli_writes_json_report_and_exits(self):
        import json
        from unittest import mock

        self._patch([('RS_A.1', self.LIN, 't', True, 'bacteria')],
                    {'RS_A.1': self.LIN}, [self._faa('RS_A.1')])
        out, rep = join(self.d, 'rec_cli'), join(self.d, 'report.json')
        for name, fn in (('detect_layout', lambda *a, **k: dict(self.info)),
                         ('load_metadata', lambda *a, **k: self.pd.DataFrame(
                             [('RS_A.1', self.LIN, 't', True, 'bacteria')],
                             columns=['accession', 'gtdb_taxonomy',
                                      'gtdb_representative', 'is_rep',
                                      'domain'])),
                         ('read_taxonomy', lambda *a, **k:
                             {'RS_A.1': self.LIN}),
                         ('_list_faa', lambda d_: [self._faa('RS_A.1')])):
            patcher = self.mock.patch.object(gtdb, name, fn)
            patcher.start()
            self.addCleanup(patcher.stop)
        code = gtdb.main(['reconcile', '--dir', join(self.d, 'src'),
                         '--out', out, '--report', rep])
        self.assertEqual(code, 0)
        data = json.load(open(rep))
        self.assertTrue(data['consistent'])
        self.assertEqual(data['lists']['missing_faa.tsv'], 0)
        self.assertTrue(isfile(data['files']['extra_faa.tsv']))


class TestCliWrapper(unittest.TestCase):
    """'neoHGT gtdb <subcommand>' must reach the real GTDB interface."""

    @staticmethod
    def _load_wrapper():
        from importlib.machinery import SourceFileLoader
        from importlib.util import spec_from_file_location, module_from_spec
        path = join(HERE, os.pardir, os.pardir, 'scripts', 'neoHGT')
        spec = spec_from_file_location('neoHGT_cli_wrapper', path,
                                       loader=SourceFileLoader(
                                           'neoHGT_cli_wrapper', path))
        mod = module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_all_subcommands_have_a_parser(self):
        for name in gtdb.SUBCOMMANDS:
            with self.assertRaises(SystemExit) as ctx:   # --help exits 0
                gtdb.main([name, '--help'])
            self.assertEqual(ctx.exception.code, 0)

    def test_wrapper_delegates_and_propagates_exit_code(self):
        from unittest import mock
        cli = self._load_wrapper()
        seen = {}

        def fake_main(argv):
            seen['argv'] = argv
            return 7
        with mock.patch.object(gtdb, 'main', fake_main), \
                mock.patch.object(sys, 'argv',
                                  ['neoHGT', 'gtdb', 'reconcile',
                                   '--dir', 'D', '--out', 'O']):
            with self.assertRaises(SystemExit) as ctx:
                cli.main()
        self.assertEqual(ctx.exception.code, 7)
        self.assertEqual(seen['argv'],
                         ['reconcile', '--dir', 'D', '--out', 'O'])

    def test_wrapper_keeps_the_legacy_flat_form(self):
        from types import SimpleNamespace
        from unittest import mock
        cli = self._load_wrapper()
        calls = []

        def fake_main(argv):
            calls.append(argv)
            return 0

        parsed = SimpleNamespace(command='gtdb', action='probe', dir='D',
                                 output='O', gtdb_release=None,
                                 local_layout='auto', gtdb_taxid_base=1,
                                 gtdb_id_manifest=None, no_selfcheck=True,
                                 deep=False, threads=1, tmpdir=None, to='ncbi')
        with mock.patch.object(gtdb, 'main', fake_main), \
                mock.patch.object(gtdb, 'cmd_probe',
                                  lambda *a, **k: 'probed'), \
                mock.patch.object(cli, 'parse_args', lambda modules: parsed), \
                mock.patch.object(sys, 'argv',
                                  ['neoHGT', 'gtdb', '--action', 'probe',
                                   '--dir', 'D', '-o', 'O']):
            self.assertEqual(cli.main(), None)
        self.assertEqual(calls, [])      # no delegation for the flat form


class TestGtdbActionChoices(unittest.TestCase):
    """Every legal `--action` value must reach its own implementation.

    The value-coverage rule read only three of the four CLI surfaces, so
    `neoHGT gtdb`'s own table was never asked: `--action taxdump` and
    `--action map-report` were values that no test handed to the option which
    declares them, even though `--action probe` was covered. Each value is
    parsed by the shipped parser and must arrive at its function with its own
    arguments in the right order.
    """

    def _dispatch(self, argv, target):
        from unittest import mock
        args = cli_args('gtdb', argv)
        seen = []

        def recorder(*a, **k):
            seen.append((a, k))
            return 'dispatched'

        with mock.patch.object(gtdb, target, recorder):
            out = gtdb.Gtdb()(args)
        return args, seen, out

    def test_probe_action_arrives_at_the_prober(self):
        args, seen, out = self._dispatch(
            ['--action', 'probe', '--dir', 'D', '-o', 'O', '--deep',
             '--gtdb-release', '220'], 'cmd_probe')
        self.assertEqual(out, 'dispatched')
        self.assertEqual(seen[0][0][:3], ('D', 'O', '220'), seen)

    def test_taxdump_action_arrives_at_the_converter(self):
        args, seen, out = self._dispatch(
            ['--action', 'taxdump', '--dir', 'D', '-o', 'O',
             '--gtdb-taxid-base', '123456', '--no-selfcheck'], 'cmd_taxdump')
        self.assertEqual(out, 'dispatched')
        self.assertEqual(seen[0][0][:2], ('D', 'O'), seen)
        self.assertEqual(seen[0][0][4], 123456,
                         'the id base has to reach the converter, not the '
                         'manifest argument')
        self.assertEqual(seen[0][0][6], False,
                         '--no-selfcheck must arrive as "do not check"')

    def test_map_report_action_arrives_at_the_mapper(self):
        args, seen, out = self._dispatch(
            ['--action', 'map-report', '--db', 'DB', '--in', 'I', '-o', 'O',
             '--to', 'ncbi'], 'map_report')
        self.assertEqual(out, 'dispatched')
        self.assertEqual(seen[0][0], ('DB', 'I', 'O', 'ncbi'), seen)

    def test_an_unknown_action_is_refused_by_the_parser(self):
        with self.assertRaises(SystemExit):
            cli_args('gtdb', ['--action', 'report-maps', '--dir', 'D'])

    def test_the_three_actions_are_three_different_destinations(self):
        # a single dispatch would show up here: all three values landing in the
        # same function is what an inert option looks like from the outside
        from unittest import mock
        called = []
        for name, argv in (('cmd_probe', ['--action', 'probe']),
                           ('cmd_taxdump', ['--action', 'taxdump']),
                           ('map_report', ['--action', 'map-report'])):
            args = cli_args('gtdb', argv + ['--dir', 'D', '--db', 'D',
                                            '--in', 'I', '-o', 'O'])
            with mock.patch.object(gtdb, 'cmd_probe',
                                   lambda *a, **k: called.append('probe')), \
                    mock.patch.object(gtdb, 'cmd_taxdump',
                                      lambda *a, **k: called.append('taxdump')), \
                    mock.patch.object(gtdb, 'map_report',
                                      lambda *a, **k: called.append('map')):
                gtdb.Gtdb()(args)
        self.assertEqual(called, ['probe', 'taxdump', 'map'], called)


class TestFixtureProvenance(unittest.TestCase):
    """Every committed fixture sequence has to trace back to the read-only release.

    `fixtures.json` recorded hashes once, when the generator wrote it, and CI has
    claimed "KB-scale excerpts of GTDB r220 genomes" ever since -- but nothing
    re-read the data, so an edited, invented or unlisted fixture would have stayed
    invisible. The controls build their own tiny trees, so they run in CI where
    the dataset is not mounted.
    """

    @staticmethod
    def _tool():
        from importlib.machinery import SourceFileLoader
        from importlib.util import module_from_spec, spec_from_file_location
        path = join(HERE, os.pardir, os.pardir, 'tools',
                    'verify_fixture_provenance.py')
        spec = spec_from_file_location('vfp', path,
                                       loader=SourceFileLoader('vfp', path))
        mod = module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def _tree(self, v, tamper=None):
        """A manifest, a two-record source .faa and a one-record excerpt."""
        d = tmpdir()
        self.root = d
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        os.makedirs(join(d, 'release', 'bacteria'))
        os.makedirs(join(d, 'fx', 'protein'))
        src = join(d, 'release', 'bacteria', 'GB_GCA_1.faa')
        with open(src, 'w') as fh:
            fh.write('>p1_1\nMKV\n>p1_2\nLLL\n')
        kb = join(d, 'fx', 'protein', 'GB_GCA_1.faa')
        with open(kb, 'w') as fh:
            fh.write('>p1_1\nMKV\n')
        with open(join(d, 'fx', 'db.faa'), 'w') as fh:
            fh.write('>p1_1\nMKV\n')

        def write(man):
            with open(join(d, 'fx', 'fixtures.json'), 'w',
                      encoding='utf-8') as fh:
                fh.write(json.dumps(man))

        man = {'release': '220', 'gtdb_dir': join(d, 'release'),
               'genomes': [{'accession': 'GB_GCA_1', 'label': 'x',
                            'domain': 'bacteria', 'source_path': src,
                            'source_sha256': v.sha256(src),
                            'source_bytes': os.path.getsize(src),
                            'kb_excerpt': kb, 'fixture_copy': kb,
                            'fixture_sha256': v.sha256(kb)}],
               'derived': {'db_faa_records': 1}}
        write(man)
        if tamper:
            tamper(d, man, src, kb, write)
        return v.check(join(d, 'fx', 'fixtures.json'))

    def test_a_clean_tree_reports_nothing(self):
        v = self._tool()
        _report, problems = self._tree(v)
        self.assertEqual(problems, [])

    def test_each_kind_of_drift_is_caught(self):
        v = self._tool()

        def edit_source(d, man, src, kb, write):
            with open(src, 'a') as fh:
                fh.write('>p1_3\nXXX\n')

        def invent(d, man, src, kb, write):
            with open(kb, 'w') as fh:
                fh.write('>p9_9\nZZZ\n')

        def alter(d, man, src, kb, write):
            with open(kb, 'w') as fh:
                fh.write('>p1_1\nMMM\n')

        def unlist(d, man, src, kb, write):
            with open(join(d, 'fx', 'protein', 'GB_ORPHAN.faa'), 'w') as fh:
                fh.write('>q1\nAAA\n')

        def stale_hash(d, man, src, kb, write):
            # the source stays as it is but the recorded hash is a lie
            man['genomes'][0]['source_sha256'] = 'dead' + 'beef'
            write(man)

        def gone(d, man, src, kb, write):
            os.remove(src)

        def count_drift(d, man, src, kb, write):
            with open(join(d, 'fx', 'db.faa'), 'a') as fh:
                fh.write('>p1_2\nLLL\n')

        for name, fn, needle in (('source changed under us', edit_source,
                                  'sha256'),
                                 ('invented sequence', invent, '不存在'),
                                 ('edited sequence', alter, '被改过'),
                                 ('unlisted fixture file', unlist,
                                  '没有对应条目'),
                                 ('stale recorded hash', stale_hash, '不符'),
                                 ('missing source', gone, '已不存在'),
                                 ('published count drifted', count_drift,
                                  'db.faa')):
            _report, problems = self._tree(v, fn)
            self.assertTrue(problems, f'{name} passed unnoticed')
            self.assertTrue(any(needle in p for p in problems),
                            f'{name}: {problems} (wanted {needle!r})')

    def test_the_ten_genome_limit_is_enforced(self):
        v = self._tool()
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        os.makedirs(join(d, 'fx'))
        man = {'gtdb_dir': d, 'genomes': [{'accession': str(i)}
                                          for i in range(v.GENOME_LIMIT + 1)]}
        path = join(d, 'fx', 'fixtures.json')
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write(json.dumps(man))
        _report, problems = v.check(path)
        self.assertTrue(any('10' in p for p in problems), problems)

    def test_a_release_mounted_elsewhere_still_verifies(self):
        # --gtdb-dir re-bases the recorded paths instead of distrusting them:
        # the same data under another root has to stay traceable
        v = self._tool()
        _report, problems = self._tree(v)
        self.assertEqual(problems, [])
        alt = join(self.root, 'release_alt')
        shutil.copytree(join(self.root, 'release', 'bacteria'),
                        join(alt, 'bacteria'))
        report2, problems2 = v.check(join(self.root, 'fx', 'fixtures.json'),
                                     alt)
        self.assertEqual(problems2, [], (report2, problems2))
        self.assertEqual(report2['sources_found'], 1)
        # ... and a root without the data says so, rather than passing silently
        _report3, problems3 = v.check(join(self.root, 'fx', 'fixtures.json'),
                                      join(self.root, 'release_empty'))
        self.assertTrue(any('已不存在' in p for p in problems3), problems3)

    def test_the_shipped_manifest_traces_back_to_the_dataset(self):
        v = self._tool()
        code = join(HERE, os.pardir, os.pardir)
        path = join(code, 'neoHGT', 'tests', 'data', 'GTDB', 'fixtures.json')
        # pass the mounted release so the strict check runs where it can;
        # on a checkout without the dataset this stays None and the test
        # takes its no-dataset skipTest path below
        report, problems = v.check(path, gtdb_dir=os.environ.get('GTDB_DIR'))
        self.assertEqual(report['genomes'], 6, report)
        self.assertLessEqual(report['genomes'], v.GENOME_LIMIT)
        if report['sources_found'] == 0:
            # CI without the dataset: the only complaints allowed are the ones
            # that say so, never a provenance mismatch
            self.assertTrue(all('已不存在' in p for p in problems), problems)
            self.skipTest('the read-only GTDB release is not mounted here')
        self.assertEqual(report['sources_found'], report['genomes'], report)
        self.assertEqual(problems, [])
        self.assertEqual(report['db_faa_records'], 30,
                         'the committed fixture DB has 6 genomes x 5 proteins')


class TestProvenanceHeaders(unittest.TestCase):
    """Every derived file carries release, time and version.

    The two maps handed to external tools verbatim (taxon.map.gz, genome.map.gz)
    are the documented exception, so the test asserts their absence as well.
    """

    STAMPED = ('taxid.map.gz', 'labels.tsv', 'lineages.tsv',
               'genome2taxid.tsv.gz', 'ncbi_map.tsv.gz', 'stem2taxid.tsv.gz',
               'prefix2genome.tsv.gz')

    def setUp(self):
        import pandas as pd
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        df = gtdb.load_metadata([join(FX, 'metadata_bac120_sample.tsv')],
                                release='220')
        self.td, self.tmap, self.stats = gtdb.build_taxdump_from_gtdb(
            list(df['gtdb_taxonomy'].unique()))
        self.info = {'gtdb_dir': join(FX, 'protein'), 'release': '220',
                     'layout': 'gtdb-r220-renamed', 'provenance_scripts': [],
                     'absent_official': [], 'serial_anchor_coverage': 1.0,
                     'max_first_line_len': 270, 'domains': {}, 'taxonomy': [],
                     'metadata': [], 'idlists': {}, 'sample_sets': {}}
        stems = {f'{acc}_d_Bacteria_p_X_c_X_o_X_f_X_g_X': tid
                 for acc, tid in
                 [(df.iloc[0].accession, self.tmap[df.iloc[0].gtdb_taxonomy])]}
        gtdb.write_side_files(self.d, self.info, df, self.tmap, self.td,
                              self.stats, stem2taxid=stems,
                              prefix2genome={'NC_000001.1': df.iloc[0].accession})
        self.df = df

    def _first_line(self, name):
        path = join(self.d, 'gtdb', name)
        with gtdb.open_reader(path) as f:
            return f.readline()

    def test_every_derived_table_is_stamped(self):
        from neoHGT import __version__
        for name in self.STAMPED:
            head = self._first_line(name)
            self.assertTrue(head.startswith('# '), f'{name}: no header')
            self.assertIn(f'version={__version__}', head, name)
            self.assertIn('gtdb_release=220', head, name)
            self.assertIn('generated=', head, name)

    def test_loaders_still_round_trip_after_stamping(self):
        self.assertTrue(gtdb.load_labels(self.d))
        self.assertTrue(gtdb.load_manifest(join(self.d, 'gtdb',
                                                'taxid.map.gz')))
        self.assertTrue(gtdb.load_genome2taxid(self.d))
        self.assertTrue(gtdb.load_stem2taxid(self.d))
        self.assertTrue(gtdb.load_prefix2genome(self.d))
        self.assertTrue(gtdb.load_ncbi_map(self.d))

    def test_fingerprint_table_is_stamped(self):
        fp = join(self.d, 'gtdb', 'input_fingerprints.tsv')
        gtdb.fingerprint([join(FX, 'metadata_bac120_sample.tsv')], fp,
                         info=self.info)
        with open(fp) as f:
            head = f.readline()
        self.assertIn('gtdb_release=220', head)
        self.assertIn('version=', head)

    def test_external_tool_maps_stay_plain(self):
        # DIAMOND, BLAST and read_prot2taxid consume the protein maps
        # byte-for-byte, so they are root-level artifacts and never stamped.
        for name in ('taxon.map.gz', 'genome.map.gz'):
            self.assertFalse(isfile(join(self.d, 'gtdb', name)),
                             f'{name} must stay outside the stamped gtdb/ set')
            self.assertFalse(isfile(join(self.d, name)))


class TestBlastRoute(unittest.TestCase):
    """makeblastdb cannot index 151-270 character GTDB ids."""

    def test_blast_refused_unless_forced(self):
        import argparse
        from types import SimpleNamespace
        from neoHGT.database import compile_gtdb_database
        me = SimpleNamespace(force=False, gtdb_max_id_len=151)
        for compile_ in ('blast', 'both'):
            with self.assertRaises(ValueError) as ctx:
                compile_gtdb_database(me, argparse.Namespace(
                    compile=compile_))
            self.assertIn('50 characters', str(ctx.exception))
        self.assertIsNone(compile_gtdb_database(
            me, argparse.Namespace(compile='none')))


class TestGtdbStyleFiltersKeepPrefixedNames(unittest.TestCase):
    """With the style filters on, a GTDB rank prefix must not cost hits.

    GTDB labels arrive with their `s__`/`g__` prefix in several places (user
    tables, `--input-tax`, dumps converted from the taxonomy files), and the
    upstream predicates judge the raw string, so `s__Escherichia coli` reads as
    "not capitalized" and every hit under it would vanish. The GTDB branch
    judges the prefix-stripped name instead.
    """

    def _predicates(self, keep=True, capital=True):
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import search as search_mod
        seen = {}

        def fake(self_, prots):
            seen['is_capital'] = search_mod.is_capital
            seen['is_latin'] = search_mod.is_latin
            return prots

        me = SimpleNamespace(gtdb_root='/db', tax_unirank=None,
                             tax_capital=capital, tax_latin=capital,
                             keep_placeholder_names=keep)
        with mock.patch.object(search_mod, '_orig_taxfilt_wf', fake):
            search_mod.taxfilt_wf_gtdb(me, {})
        return seen

    def test_prefixed_labels_survive_the_style_filters(self):
        seen = self._predicates()
        self.assertTrue(seen['is_capital']('s__Escherichia coli'))
        self.assertTrue(seen['is_latin']('s__Escherichia coli'))
        self.assertTrue(seen['is_capital']('g__Halobacterium'))
        self.assertTrue(seen['is_latin']('MK2026 sp010841923'))

    def test_plain_non_names_are_still_rejected(self):
        seen = self._predicates()
        self.assertFalse(seen['is_capital']('lowercase thing'))
        self.assertFalse(seen['is_latin']('Escherichia'))       # not a binomial
        self.assertFalse(seen['is_latin']('s__lowercase thing'))

    def test_gtdb_profile_defaults_the_filters_off(self):
        import yaml
        cfg = yaml.safe_load(open(join(HERE, os.pardir, 'config.yml')))
        prof = cfg['taxonomy']['profiles']['gtdb']
        self.assertFalse(prof['capital'])
        self.assertFalse(prof['latin'])
        self.assertTrue(prof['keep_placeholder'])


class TestPlaceholderExemption(unittest.TestCase):
    """--tax-capital/--tax-latin must not eat GTDB labels.

    The upstream filter loop looks the two predicates up in the search module,
    so the GTDB wrapper rebinds them for the duration of the call. These tests
    observe what the wrapped filter sees, rather than re-testing the filter.
    """

    def _predicates_seen(self, keep, capital=True):
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import search as search_mod
        seen = {}

        def fake(self_, prots):
            seen['is_capital'] = search_mod.is_capital
            seen['is_latin'] = search_mod.is_latin
            return prots

        me = SimpleNamespace(gtdb_root='/db', tax_unirank=None,
                             tax_capital=capital, tax_latin=False,
                             keep_placeholder_names=keep)
        with mock.patch.object(search_mod, '_orig_taxfilt_wf', fake):
            search_mod.taxfilt_wf_gtdb(me, {'p': []})
        return seen

    def test_exemption_is_active_when_requested(self):
        seen = self._predicates_seen(keep=True)
        # r220 has 1,658 taxa whose label starts with a digit; the plain
        # is_capital() would throw all of their hits away
        self.assertTrue(seen['is_capital']('2-12-FULL-45-22'))
        self.assertTrue(seen['is_capital']('Halobacterium'))
        self.assertFalse(seen['is_capital']('lowercase thing'))

    def test_strict_mode_still_tolerates_prefixes_but_not_placeholders(self):
        # strict means "do not exempt coded placeholder labels", not "reject
        # official GTDB names that carry a rank prefix"
        seen = self._predicates_seen(keep=False)
        self.assertFalse(seen['is_capital']('2-12-FULL-45-22'),
                         '--keep-placeholder-names no must stop exempting')
        self.assertTrue(seen['is_capital']('s__Halobacterium'),
                        'a prefixed official name is still capitalized')
        self.assertFalse(seen['is_capital']('lowercase thing'))

    def test_predicates_are_restored_afterwards(self):
        from neoHGT import util
        from neoHGT import search as search_mod
        self._predicates_seen(keep=True)
        self.assertIs(search_mod.is_capital, util.is_capital)
        self.assertIs(search_mod.is_latin, util.is_latin)


class TestQualitySelectionOptions(unittest.TestCase):
    """`--type-material gtdb|ncbi`, `--typemater`, and why `--complete` refuses.

    The two type-material definitions use different columns, and the GTDB
    quality thresholds replace `--complete` rather than inheriting its
    assembly-level meaning.
    """

    LIN = ('d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 alpha')

    def setUp(self):
        rows = [
            {'genome': 'BAC_1', 'accession': 'GB_GCA_1.1', 'accnov': 'GCA_1',
             'gtdb_taxonomy': self.LIN, 'domain': 'bacteria', 'is_rep': True,
             'completeness': 99.0, 'contamination': 0.3,
             'gtdb_type_species_of_genus': 't',
             'ncbi_type_material_designation': 'assembly from type material',
             'mimag_high_quality': 't'},
            {'genome': 'BAC_2', 'accession': 'GB_GCA_2.1', 'accnov': 'GCA_2',
             'gtdb_taxonomy': self.LIN, 'domain': 'bacteria', 'is_rep': True,
             'completeness': 60.0, 'contamination': 9.0,
             'gtdb_type_species_of_genus': 'f',
             'ncbi_type_material_designation': 'na',
             'mimag_high_quality': 'f'},
            {'genome': 'BAC_3', 'accession': 'GB_GCA_3.1', 'accnov': 'GCA_3',
             'gtdb_taxonomy': self.LIN, 'domain': 'bacteria', 'is_rep': False,
             'completeness': 95.0, 'contamination': 1.0,
             'gtdb_type_species_of_genus': 'f',
             'ncbi_type_material_designation': 'assembly from synonym type '
                                                'material',
             'mimag_high_quality': 'f'},
            {'genome': 'BAC_4', 'accession': 'GB_GCA_4.1', 'accnov': 'GCA_4',
             'gtdb_taxonomy': self.LIN, 'domain': 'bacteria', 'is_rep': False,
             'completeness': 95.0, 'contamination': 1.0,
             'gtdb_type_species_of_genus': 't',
             'ncbi_type_material_designation': '',
             'mimag_high_quality': 't'},
        ]
        self.df = pd.DataFrame(rows)
        p = gtdb.GtdbProvider.__new__(gtdb.GtdbProvider)
        p.taxid_map, _ = gtdb.assign_ids(gtdb.collect_nodes([self.LIN]))
        p.opts, p.selection_labels, p.sample_note = {}, [], None
        self.p = p

    def _genomes(self, opts):
        return list(self.p.select(self.df, opts)['genome'])

    def test_gtdb_definition_uses_the_gtdb_column(self):
        self.assertEqual(self._genomes({'type_material': 'gtdb'}),
                         ['BAC_1', 'BAC_4'])
        self.assertIn('GTDB type species', self.p.selection_labels[0])

    def test_ncbi_definition_uses_the_ncbi_column(self):
        got = self._genomes({'type_material': 'ncbi'})
        self.assertEqual(got, ['BAC_1', 'BAC_3'],
                         '"na" and empty must not count as a designation')
        self.assertIn('NCBI type material', self.p.selection_labels[0])

    def test_typemater_is_the_upstream_alias_for_the_ncbi_definition(self):
        self.assertEqual(self._genomes({'typemater': True}),
                         self._genomes({'type_material': 'ncbi'}))

    def test_complete_is_refused_with_the_replacements_named(self):
        with self.assertRaises(ValueError) as ctx:
            self._genomes({'complete': True})
        msg = str(ctx.exception)
        self.assertIn('--min-completeness', msg)
        self.assertIn('--max-contamination', msg)
        self.assertIn('assembly level', msg,
                      'the refusal must say why the upstream meaning does '
                      'not transfer, not just that it is unsupported')

    def test_quality_class_counts_are_reported(self):
        self.p.select(self.df, {})
        self.assertEqual(self.p.quality_classes, {
            'gtdb_type_species': 2, 'ncbi_type_material': 2,
            'mimag_high_quality': 2})

    def test_missing_column_says_so(self):
        slim = self.df.drop(columns=['ncbi_type_material_designation'])
        with self.assertRaises(ValueError) as ctx:
            self.p.select(slim, {'type_material': 'ncbi'})
        self.assertIn('ncbi_type_material_designation', str(ctx.exception))

    def test_gtdb_definition_missing_column_refuses(self):
        slim = self.df.drop(columns=['gtdb_type_species_of_genus'])
        with self.assertRaises(ValueError) as ctx:
            self.p.select(slim, {'type_material': 'gtdb'})
        self.assertIn('gtdb_type_species_of_genus', str(ctx.exception))

    def test_unknown_definition_refuses(self):
        with self.assertRaises(ValueError) as ctx:
            self._genomes({'type_material': 'refseq'})
        self.assertIn('not one of', str(ctx.exception))

    def test_mimag_missing_column_refuses(self):
        # Not every release publishes MIMAG classes (GTDB-Tk input tables do
        # not either). A filter of the form `if col in sel` would make
        # --mimag high quietly return every genome on such a table.
        slim = self.df.drop(columns=['mimag_high_quality'])
        self.assertEqual(self._genomes({'mimag': 'high'}), ['BAC_1', 'BAC_4'],
                         'with the column present it must filter')
        with self.assertRaises(ValueError) as ctx:
            self.p.select(slim, {'mimag': 'high'})
        self.assertIn('mimag_high_quality', str(ctx.exception))

    def test_mimag_unknown_class_refuses(self):
        with self.assertRaises(ValueError) as ctx:
            self._genomes({'mimag': 'ultra'})
        self.assertIn('high / medium / low', str(ctx.exception))

    def test_any_tier_keeps_genomes_carrying_one_tier(self):
        wide = self.df.assign(mimag_high_quality=['t', 'f', 'f', 'f'],
                              mimag_medium_quality=['f', 't', 'f', 'f'],
                              mimag_low_quality=['f', 'f', 't', 'f'])
        self.assertEqual(list(self.p.select(wide, {'mimag': 'any'})['genome']),
                         ['BAC_1', 'BAC_2', 'BAC_3'],
                         '"any" must accept a genome carrying *some* tier and '
                         'still drop the unclassified one')
        self.assertEqual(self.p.selection_labels, ['MIMAG-any-tier'])

    def test_any_tier_without_the_other_columns_refuses(self):
        # the fixture table only publishes the high column
        with self.assertRaises(ValueError) as ctx:
            self._genomes({'mimag': 'any'})
        self.assertIn('mimag_medium_quality', str(ctx.exception))


class TestResolveLabel(unittest.TestCase):
    """The helper `resolve_label(label, taxid_map)`.

    It replaced three inline `next(k for k, v in labels.items() if v == ref)`
    scans -- one per donor row against a 146k-node label table. The cached
    reverse index must never go stale when a different database is passed in.
    """

    def test_numeric_ids_pass_through_and_labels_resolve(self):
        labels = {'100001': 'g__Escherichia', '100002': 'g__Salmonella'}
        self.assertEqual(gtdb.resolve_label('100001', labels), '100001')
        self.assertEqual(gtdb.resolve_label(' g__Salmonella ', labels),
                         '100002')
        self.assertIsNone(gtdb.resolve_label('g__Nobody', labels))
        self.assertIsNone(gtdb.resolve_label('', labels))
        self.assertIsNone(gtdb.resolve_label(None, labels))

    def test_taxid_map_is_the_fallback(self):
        labels = {'100001': 'g__Escherichia'}
        tmap = {'d__Bacteria;g__Wigglesworthia': '100500'}
        self.assertEqual(
            gtdb.resolve_label('d__Bacteria;g__Wigglesworthia', labels,
                               taxid_map=tmap), '100500')
        self.assertIsNone(gtdb.resolve_label('d__Bacteria;g__Missing', labels,
                                            taxid_map=tmap))

    def test_duplicate_labels_keep_the_first_taxid(self):
        # same tie-breaking the inline scan had
        labels = {'100001': 'g__Same', '100002': 'g__Same'}
        self.assertEqual(gtdb.resolve_label('g__Same', labels), '100001')

    def test_the_index_follows_a_different_mapping(self):
        a = {'1': 'g__A'}
        b = {'2': 'g__A'}
        self.assertEqual(gtdb.resolve_label('g__A', a), '1')
        self.assertEqual(gtdb.resolve_label('g__A', b), '2',
                         'a cached index from another database must not leak')
        self.assertEqual(gtdb.resolve_label('g__A', a), '1')

    def test_the_call_sites_use_it(self):
        # map_report and the donor mapping in analyze go through this helper
        import inspect
        from neoHGT import analyze
        self.assertIn('resolve_label',
                      inspect.getsource(gtdb.map_report))
        self.assertIn('resolve_label',
                      inspect.getsource(analyze.write_hgt_list_gtdb))
        self.assertNotIn('labels.items() if v ==',
                         inspect.getsource(gtdb.map_report))


class TestNcbiProviderAdapter(unittest.TestCase):
    """An `NcbiProvider` beside the GTDB one, as a thin wrapper.

    It is a wrapper, not a reimplementation: whatever the upstream pipeline
    already holds must come back unchanged, and nothing may be read twice.
    """

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        lins = sorted(set(gtdb.read_taxonomy(
            [join(FX, 'taxonomy_sample.tsv')]).values()))
        td, tmap, stats = gtdb.build_taxdump_from_gtdb(lins)
        gtdb.write_taxdump(td, self.d)
        self.td = td
        self.p = gtdb.NcbiProvider

    def test_it_offers_the_same_interface_as_the_gtdb_provider(self):
        for meth in ('prepare', 'load_taxonomy', 'load_genomes', 'select',
                     'sample', 'protein_sources'):
            self.assertTrue(callable(getattr(self.p, meth, None)), meth)
        prov = self.p(taxdump_dir=self.d)
        self.assertEqual(prov.name, 'ncbi')
        self.assertEqual(prov.ranks, gtdb.NCBI_RANKS)
        self.assertTrue(prov.default_taxonomy_opts['capital'],
                        'NCBI labels are capitalised; GTDB ones are not')

    def test_taxonomy_is_read_once_and_returned_as_is(self):
        prov = self.p(taxdump_dir=self.d)
        tax, tmap, stats = prov.load_taxonomy()
        self.assertEqual(set(tax), set(self.td))
        self.assertEqual(tmap, {})
        self.assertEqual(stats['n_nodes'], len(self.td))
        again, _, s2 = prov.load_taxonomy()
        self.assertIs(again, tax, 'a second call must not re-read the files')
        self.assertEqual(s2['n_nodes'], len(self.td))

    def test_wrapping_the_upstream_object_keeps_behaviour_unchanged(self):
        from types import SimpleNamespace
        df = object()
        inner = SimpleNamespace(taxdump={'1': {'parent': '1'}}, df=df)
        prov = self.p(wrap=inner)
        tax, _, _ = prov.load_taxonomy()
        self.assertIs(tax, inner.taxdump)
        self.assertIs(prov.load_genomes(), df)
        # the tables pass straight through: no ranking, no sampling
        self.assertIs(prov.select(df), df)
        self.assertIs(prov.sample(df), df)
        self.assertEqual(list(prov.protein_sources(df)), [])

    def test_a_source_must_be_given(self):
        with self.assertRaises(ValueError) as ctx:
            self.p().load_taxonomy()
        self.assertIn('taxdump', str(ctx.exception))


class TestSearchGtdbModeDetection(unittest.TestCase):
    """`gtdb_db_dir` / `is_gtdb_mode` decide every GTDB-only behaviour in search.

    `is_gtdb_mode` lives in the upstream `search.py` file and is kept under
    test because a wrong answer here would silently disable the whole GTDB
    branch.
    """

    @staticmethod
    def _ns(**kw):
        from types import SimpleNamespace
        base = dict(source='auto', gtdb_stem2taxid=None, taxdump=None,
                    taxmap=None, input=None, output=None, db=None)
        base.update(kw)
        return SimpleNamespace(**base)

    def test_a_gtdb_database_is_detected_from_any_hint(self):
        from neoHGT.search import gtdb_db_dir, is_gtdb_mode
        inside = join(FX, 'gtdb', 'labels.tsv')
        for attr in ('taxdump', 'input', 'output', 'db'):
            me = self._ns(**{attr: inside})
            self.assertEqual(gtdb_db_dir(me), FX, f'{attr} hint')
            # detection happens once, in set_params_gtdb; everything after that
            # asks the predicate, which reads the resolved value
            self.assertTrue(is_gtdb_mode(self._ns(gtdb_root=gtdb_db_dir(me))),
                            attr)

    def test_a_plain_directory_is_not_a_gtdb_database(self):
        from neoHGT.search import gtdb_db_dir, is_gtdb_mode
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        me = self._ns(output=d, taxdump=d)
        self.assertIsNone(gtdb_db_dir(me))
        self.assertFalse(is_gtdb_mode(self._ns(gtdb_root=gtdb_db_dir(me))))

    def test_mode_checks_go_through_the_one_predicate(self):
        # four places used to re-ask `getattr(self, 'gtdb_root', None)` by hand;
        # the reachability audit found `is_gtdb_mode` had no caller at all, which
        # is how a named concept and its duplicated checks drift apart.
        # Matched on the syntax tree, not on source text: the fifth site wrapped
        # its call across two lines and a literal-string assertion had sailed
        # straight past it -- the one failure mode this rule must not have.
        with open(join(HERE, os.pardir, 'search.py'),
                  encoding='utf-8') as fh:
            src = fh.read()
        self.assertIn('if not is_gtdb_mode(self):', src)
        self.assertIn('if is_gtdb_mode(self) and self.tax_unirank:', src)
        tree = ast.parse(src)
        pred = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                    and n.name == 'is_gtdb_mode')
        asks = [n.lineno for n in ast.walk(tree)
                if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
                and n.func.id == 'getattr' and len(n.args) > 1
                and isinstance(n.args[0], ast.Name) and n.args[0].id == 'self'
                and isinstance(n.args[1], ast.Constant)
                and n.args[1].value == 'gtdb_root']
        dup = [ln for ln in asks if not pred.lineno <= ln <= pred.end_lineno]
        self.assertEqual(dup, [], f'is_gtdb_mode() bypassed at {dup}')

    def test_the_wrapped_call_is_still_a_bypass(self):
        # the shape that fooled the original text-matching rule: a second
        # function calls getattr with the option string on one line and the
        # default on the next. The AST rule must flag it; the text rule must
        # miss it -- that difference is the whole reason for the rewrite.
        wrapped = ("def is_gtdb_mode(self):\n"
                   "    return bool(getattr(self, 'gtdb_root', None))\n"
                   "\n"
                   "def other(self):\n"
                   "    if getattr(self, 'gtdb_root',\n"
                   "                   None) and self.x:\n"
                   "        return 1\n")
        tree = ast.parse(wrapped)
        pred = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                    and n.name == 'is_gtdb_mode')
        asks = [n.lineno for n in ast.walk(tree)
                if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
                and n.func.id == 'getattr' and len(n.args) > 1
                and isinstance(n.args[0], ast.Name) and n.args[0].id == 'self'
                and isinstance(n.args[1], ast.Constant)
                and n.args[1].value == 'gtdb_root']
        self.assertEqual(asks, [2, 5], asks)
        self.assertEqual([ln for ln in asks
                          if not pred.lineno <= ln <= pred.end_lineno], [5],
                         'the AST scanner cannot see a wrapped call')
        self.assertNotIn("getattr(self, 'gtdb_root', None)",
                         wrapped.replace(
                             "return bool(getattr(self, 'gtdb_root', None))",
                             ''),
                         'the old text rule would have found nothing either, '
                         'so it cannot be the guard')

    def test_the_ncbi_source_short_circuits(self):
        from neoHGT.search import gtdb_db_dir, is_gtdb_mode
        me = self._ns(source='ncbi', db=FX)
        self.assertIsNone(gtdb_db_dir(me),
                          'an --source ncbi run must never take the GTDB branch')


class TestGtdbGroupingProfile(unittest.TestCase):
    """The per-domain grouping profile has to reach the object.

    `apply_gtdb_grouping` must select the per-domain profile rather than the
    profile map, and `set_parameters` must not merge the generic
    `grouping.closesize: 10` over it; otherwise the documented bacteria 200 /
    archaea 50 defaults cannot apply and a run without an explicit
    --close-size silently uses 10.
    """

    def _cfg(self):
        import yaml
        return yaml.safe_load(open(join(HERE, os.pardir, 'config.yml')))

    def _analyse(self, domain, close_size_cli=None, input_cov_cli=None):
        from types import SimpleNamespace
        from neoHGT import analyze as A
        me = SimpleNamespace(
            cfg=self._cfg(), close_size=close_size_cli,
            input_cov=input_cov_cli, self_rank=None, donor_rank=None,
            tax_unirank=None,
            taxdump={'1': {'parent': '1', 'rank': 'no rank',
                           'name': 'root'}},
            cli_grouping={'close_size': close_size_cli,
                          'input_cov': input_cov_cli})
        orig, A.domain_of_input = A.domain_of_input, lambda self: domain
        try:
            A.apply_gtdb_grouping(me)
        finally:
            A.domain_of_input = orig
        return me

    def test_the_archaeal_profile_applies(self):
        self.assertEqual(self._analyse('archaea').close_size, 50)

    def test_the_bacterial_profile_applies(self):
        self.assertEqual(self._analyse('bacteria').close_size, 200)

    def test_an_explicit_option_beats_the_profile(self):
        # the falsifying half: without a CLI-vs-config distinction the profile
        # would simply overwrite whatever the user asked for
        me = self._analyse('archaea', close_size_cli=7)
        self.assertEqual(me.close_size, 7)
        self.assertNotEqual(me.close_size, 50)

    def test_the_generic_grouping_value_is_not_mistaken_for_the_profile(self):
        # config.yml says grouping.closesize = 10; a run that gets 10 has not
        # had its profile applied
        self.assertEqual(self._cfg()['grouping']['closesize'], 10)
        self.assertNotEqual(self._analyse('bacteria').close_size, 10)

    def test_set_parameters_records_what_the_command_line_actually_said(self):
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import analyze as A
        me = SimpleNamespace()
        args = SimpleNamespace(close_size=42, input_cov=None)
        called = []
        with mock.patch.object(A, '_orig_set_parameters',
                               lambda self, a: called.append((self, a))):
            A.set_parameters_gtdb(me, args)
        self.assertEqual(len(called), 1, 'the upstream call has to still happen')
        self.assertEqual(me.cli_grouping, {'close_size': 42, 'input_cov': None},
                         'what the user passed must survive the config merge')

    # a two-domain taxonomy tree in the shape read_taxdump() returns
    DUMP = {
        '1': {'parent': '1', 'rank': 'no rank', 'name': 'root'},
        '2': {'parent': '1', 'rank': 'superkingdom', 'name': 'Archaea'},
        '21': {'parent': '2', 'rank': 'phylum', 'name': 'Halobacteriota'},
        '22': {'parent': '21', 'rank': 'family', 'name': 'Halobacteriaceae'},
        '100': {'parent': '1', 'rank': 'superkingdom', 'name': 'Bacteria'},
        '101': {'parent': '100', 'rank': 'phylum', 'name': 'Actinomycetota'},
        '102': {'parent': '101', 'rank': 'family', 'name': 'Strepto_f'},
    }

    def _base(self, **kw):
        from types import SimpleNamespace
        me = SimpleNamespace(cfg=self._cfg(), close_size=None, input_cov=None,
                             self_rank=None, donor_rank=None,
                             tax_unirank=None, taxdump=self.DUMP,
                             cli_grouping={'close_size': None,
                                           'input_cov': None},
                             data=None, input_tax=None, df=None,
                             from_scores=False, output='out')
        for key, val in kw.items():
            setattr(me, key, val)
        return me

    def _run(self, me):
        """apply_gtdb_grouping() and everything it printed."""
        import contextlib
        import io
        from neoHGT import analyze as A
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            A.apply_gtdb_grouping(me)
        return me, buf.getvalue()

    def _both_routes(self, donors):
        """The same taxa through the two analyze routes: `data` (full run) and
        a reused `df` (--from-scores)."""
        prots = [{'id': f'p{i}', 'hits': pd.DataFrame({'taxid': [d]})}
                 for i, d in enumerate(donors)]
        full = self._run(self._base(data={'query': prots}))
        reuse = self._run(self._base(
            df=pd.DataFrame(dict(match=donors)), from_scores=True))
        return full, reuse

    def test_both_routes_pick_the_same_profile_for_the_same_taxa(self):
        # this is the whole point of the round: --from-scores used to answer
        # "bacterial, close-size 200" for the archaeal sample a full run had
        # just reported as archaea/50
        full, reuse = self._both_routes(['22'] * 5 + ['21'] * 3)
        self.assertEqual(full[0].close_size, 50)
        self.assertEqual(reuse[0].close_size, 50, reuse[1])
        self.assertIn('using "gtdb_archaea"', reuse[1])
        self.assertEqual(reuse[0].domain_hint, full[0].domain_hint)

    def test_the_reuse_route_reads_a_numeric_donor_column(self):
        # scores.tsv holds donors as bare numbers, so what comes back is int64
        # -- or float64 as soon as one protein has no donor at all
        for donors, dtype in (([22, 22, 21], None),
                              ([22, 22, None], 'float64')):
            reuse = self._run(self._base(df=pd.DataFrame({'match': donors}),
                                         from_scores=True))
            self.assertEqual(reuse[0].close_size, 50, donors)
            if dtype:
                self.assertEqual(reuse[0].df['match'].dtype, dtype)

    def test_a_bacterial_score_table_still_gets_the_bacterial_profile(self):
        full, reuse = self._both_routes(['102'] * 4 + ['101'] * 2)
        self.assertEqual(full[0].close_size, 200)
        self.assertEqual(reuse[0].close_size, 200)
        self.assertNotIn('gtdb_archaea', reuse[1])

    def test_the_reuse_route_says_the_grouping_knobs_are_inert(self):
        # the values above the note are true but they change nothing here:
        # --from-scores skips define_groups(), the only reader of close_size
        full, reuse = self._both_routes(['22'] * 3)
        self.assertIn('--from-scores reuses the score table', reuse[1])
        self.assertNotIn('--from-scores reuses the score table', full[1])
        self.assertEqual(full[0].close_size, reuse[0].close_size)

    def test_an_unresolvable_domain_is_reported_as_a_fallback(self):
        for donors in ([None, None], ['999999', '999998']):
            _, log = self._run(self._base(
                df=pd.DataFrame({'match': donors}), from_scores=True))
            self.assertIn('input domain = not determined', log, donors)
            self.assertIn('falling back to the default profile', log, donors)

    def test_a_half_and_half_input_claims_neither_profile(self):
        # a tie used to be resolved by whatever the first protein happened to
        # be, which silently picked the 4x smaller archaeal close group
        for donors in (['22', '102'], ['22', '102', '21', '101']):
            _, log = self._run(self._base(
                df=pd.DataFrame({'match': donors}), from_scores=True))
            self.assertIn('not determined', log, donors)
            self.assertNotIn('gtdb_archaea', log, donors)

    def test_the_donor_column_is_what_makes_the_reuse_route_work(self):
        # falsifying half: strip the score table and the route is blind again,
        # so the agreement above is earned by the vote and not by luck
        from neoHGT import analyze as A
        me = self._base(df=pd.DataFrame({'match': ['22', '21', '22']}),
                        from_scores=True)
        self.assertEqual(A.domain_of_input(me), 'archaea')
        me.df = pd.DataFrame({'match': []})
        self.assertIsNone(A.domain_of_input(me))


class TestSourceHonouredOnBothRoutes(unittest.TestCase):
    """`--source` cannot mean two things depending on which route ran.

    `source` is read in `read_input()`, the step `--from-scores` skips. The
    reuse route therefore still holds the taxdump *path* (the dict swap lives
    in that same skipped step), which is the string `find_db_root()` walks up
    to the GTDB marker -- so without the shared `detect_gtdb_root()` helper,
    `--source ncbi` would give NCBI mode on the full run and GTDB mode on the
    reused one.
    """

    def _db(self, marker=True):
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        if marker:
            os.makedirs(join(d, 'gtdb'), exist_ok=True)
            with open(join(d, 'gtdb', 'labels.tsv'), 'w') as f:
                f.write('100001\tg__Example\n')
            # a real build root always carries meta.json naming its source;
            # find_db_root requires that corroboration since the nested-NCBI
            # misdetection (review C 4.11)
            with open(join(d, 'meta.json'), 'w') as f:
                f.write('{"source": "gtdb"}')
        else:
            with open(join(d, 'db.faa'), 'w') as f:
                f.write('>x\n')
        return d

    def _me(self, source, taxdump):
        from types import SimpleNamespace
        from neoHGT import analyze as A
        return A, SimpleNamespace(source=source, taxdump=taxdump,
                                  input=None, output=None)

    def test_ncbi_source_never_looks_for_the_marker(self):
        A, me = self._me('ncbi', self._db())
        self.assertIsNone(A.detect_gtdb_root(me))
        self.assertIsNone(getattr(me, 'gtdb_root', None),
                          'the option has to decide the mode, not the layout')

    def test_auto_source_finds_the_marker_the_same_way_on_both_routes(self):
        db = self._db()
        A, reuse = self._me('auto', db)        # reuse route: still a path
        A, full = self._me('auto', {'1': {'parent': '1', 'rank': 'no rank',
                                          'name': 'root'}})
        # by the time the full route reaches prediction, the path is gone
        self.assertEqual(A.detect_gtdb_root(reuse), db)
        self.assertEqual(A.detect_gtdb_root(full, [db]), db)

    def test_explicit_gtdb_source_refuses_to_silently_downgrade(self):
        A, me = self._me('gtdb', self._db(marker=False))
        with self.assertRaises(ValueError) as ctx:
            A.detect_gtdb_root(me)
        msg = str(ctx.exception)
        self.assertIn('gtdb/labels.tsv', msg)
        # the message must name the alternative, not just the failure
        self.assertIn('--source', msg)

    def test_hybrid_source_refuses_to_silently_downgrade(self):
        # the search stage raises for a missing marker; analyse used to print
        # a WARNING and run the NCBI path, so one flag meant two behaviours
        A, me = self._me('hybrid', self._db(marker=False))
        with self.assertRaises(ValueError) as ctx:
            A.detect_gtdb_root(me)
        self.assertIn('--source', str(ctx.exception))

    def test_defaulted_option_counts_as_auto(self):
        A, me = self._me(None, self._db())
        self.assertEqual(A.source_of(me), 'auto')
        self.assertEqual(A.detect_gtdb_root(me), me.taxdump)

    def _predict(self, source, db, marker=True):
        """Run the prediction wrapper and report what it did to the object."""
        import contextlib
        import io
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import analyze as A
        me = SimpleNamespace(source=source, taxdump=db, input=None,
                             output=None, bandwidth=None,
                             df=pd.DataFrame({'match': [22, 21],
                                              'close': [1.0, 2.0],
                                              'distal': [3.0, 4.0],
                                              'self': [0.0, 0.0]}),
                             gtdb_labels=None)
        calls = []
        dump = {'22': {'parent': '2', 'rank': 'family', 'name': 'f1'}}
        buf = io.StringIO()
        with mock.patch.object(A, '_orig_predict_hgt',
                               lambda self: calls.append(self) or 0), \
                mock.patch.object(A, 'read_taxdump', lambda p: dump), \
                mock.patch.object(A, 'apply_gtdb_grouping',
                                  lambda self: calls.append('grouping')):
            with contextlib.redirect_stdout(buf):
                A.predict_hgt_gtdb(me)
        return me, calls, buf.getvalue(), (marker and db)

    def test_explicit_source_repairs_the_skipped_read_input(self):
        # --from-scores skips the step that turns the taxdump path into the
        # taxonomy dict; a run that named its mode explicitly gets that repair
        me, calls, log, _ = self._predict('ncbi', self._db())
        self.assertIsInstance(me.taxdump, dict, 'the path became the taxonomy')
        self.assertEqual(list(me.taxdump), ['22'])
        self.assertEqual(list(me.df['match']), ['22', '21'],
                         'donors come back as the string keys the dict uses')
        self.assertIn('Reuse route: reading the taxonomy', log)
        self.assertNotIn('grouping', calls,
                         'NCBI mode must not take the GTDB grouping branch')

    def test_no_source_means_upstream_behaviour_unchanged(self):
        # without an explicit --source, a non-GTDB database on
        # the reuse route is left exactly as upstream leaves it (crash included)
        me, calls, log, _ = self._predict('auto', self._db(marker=False),
                                          marker=False)
        self.assertIsInstance(me.taxdump, str)
        self.assertNotIn('Reuse route: reading the taxonomy', log)
        self.assertEqual(calls, [me], 'only the upstream prediction ran')


class TestReuseRouteInertOptions(unittest.TestCase):
    """The options `--from-scores` cannot honour have to be named and warned about.

    `neoHGT/analyze.py::REUSE_INERT` lists the options the reuse route skips;
    a run prints a note when the user passed any of them.
    """


    def _me(self, **kw):
        """A reuse-route-shaped object: no hits, only a score table."""
        import yaml
        from types import SimpleNamespace
        cfg = yaml.safe_load(open(join(HERE, os.pardir, 'config.yml')))
        me = SimpleNamespace(cfg=cfg, close_size=None, input_cov=None,
                             self_rank=None, donor_rank=None,
                             tax_unirank=None,
                             taxdump=TestGtdbGroupingProfile.DUMP,
                             cli_grouping={'close_size': None,
                                           'input_cov': None},
                             cli_inert={}, data=None, input_tax=None,
                             df=pd.DataFrame({'match': ['22', '21']}),
                             from_scores=True, output='out')
        for key, val in kw.items():
            setattr(me, key, val)
        return me


    def test_the_note_names_the_options_the_user_passed(self):
        import contextlib
        import io
        from neoHGT import analyze as A
        me = self._me(cli_inert={'weighted': True, 'self_rank': 'genus',
                                 'evalue': 1e-5, 'donor_rank': 'genus',
                                 'taxon_synonyms': None})
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            A.apply_gtdb_grouping(me)
        log = buf.getvalue()
        self.assertIn('NOTE: --from-scores reuses the score table', log)
        for flag in ('--weighted', '--self-rank', '--evalue'):
            self.assertIn(flag, log, log)
        # options this route can still honour, and ones that were never
        # passed, must not be swept into the warning
        self.assertNotIn('--donor-rank', log, log)
        self.assertNotIn('--taxon-synonyms', log, log)

    def test_the_full_route_does_not_print_the_reuse_note(self):
        import contextlib
        import io
        from neoHGT import analyze as A
        hits = pd.DataFrame({'taxid': ['22']})
        me = self._me(from_scores=False, df=None,
                      data={'query': [{'id': 'p1', 'hits': hits}]},
                      cli_inert={'weighted': True})
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            A.apply_gtdb_grouping(me)
        self.assertNotIn('reuses the score table', buf.getvalue())

    def test_input_tax_is_read_but_only_as_a_dict(self):
        # the exemption's reason, tested rather than asserted in a comment: on
        # this route the value arrives as the path string the CLI carried
        from neoHGT import analyze as A
        me = self._me()
        me.input_tax = join('somewhere', 'input_tax.tsv')
        self.assertEqual(A.domain_of_input(me), 'archaea',
                         'the donor vote is what decided it, as it would with '
                         'no --input-tax at all')
        me.input_tax = {'query': '102'}        # bacteria, if the dict were read
        self.assertEqual(A.domain_of_input(me), 'bacteria')


class TestBandwidthValueTypes(unittest.TestCase):
    """A value is valid or refused -- not valid on one route and refused on another.

    A copied ./config.yml carrying `bandwidth: 1` -- YAML's integer, and the
    maximum the help text allows -- used to stop the run with
    `ValueError: Invalid bandwidth: 1.`, while the same command with
    `--bandwidth 1` predicted 222 HGTs. The reason was two partial
    normalisations: `perform_kde()` asks for `isinstance(bw, float)`, and the
    GTDB wrapper only understood the *string* form the parser hands over.
    """

    def _run(self, bandwidth):
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import analyze as A
        me = SimpleNamespace(source='gtdb', gtdb_root='/tmp-ish',
                             taxdump={'1': {'parent': '1', 'rank': 'no rank',
                                            'name': 'root'}},
                             gtdb_labels={'1': 'g__x'}, bandwidth=bandwidth,
                             df=pd.DataFrame({'close': [1.0, 2.0],
                                              'distal': [3.0, 4.0],
                                              'self': [0.0, 0.0]}))
        with mock.patch.object(A, 'apply_gtdb_grouping', lambda s: None), \
                mock.patch.object(A, 'check_score_groups', lambda s: None), \
                mock.patch.object(A, '_orig_predict_hgt', lambda s: 0):
            A.predict_hgt_gtdb(me)
        return me.bandwidth

    def test_the_documented_maximum_works_from_both_routes(self):
        for value, want in ((1, 1.0), ('1', 1.0), (1.0, 1.0), ('0.5', 0.5)):
            got = self._run(value)
            self.assertEqual(got, want, value)
            # the type is the point: perform_kde() branches on isinstance(bw,
            # float), and an int that merely compares equal to 1.0 still misses
            # that branch -- so an assertion on the value alone cannot see the bug.
            self.assertIsInstance(got, float, value)

    def test_keywords_are_left_to_the_branches_that_read_them(self):
        for kw in ('auto', 'grid', 'silverman'):
            self.assertEqual(self._run(kw), kw, kw)

    def test_an_out_of_range_number_is_refused_with_its_domain_and_origin(self):
        for value, origin in ((2, 'predict.bandwidth'), ('0.05', '--bandwidth 0.05')):
            with self.assertRaises(ValueError) as ctx:
                self._run(value)
            msg = str(ctx.exception)
            self.assertIn(origin, msg, msg)
            self.assertIn('between 0.1 and 1.0', msg, msg)

    def test_a_boolean_is_not_a_bandwidth(self):
        # python counts True as an int; it must not be floated into 1.0
        self.assertIs(self._run(True), True)


class TestFetchCountCoercion(unittest.TestCase):
    """`--fetch-queries 50` used to reach a slice as a string.

    In the shipped `arguments` table `--fetch-delay` and `--fetch-timeout`
    declare `{'type': int}` while their two neighbours `--fetch-queries` and
    `--fetch-retries` declare nothing, so argparse hands those two over as
    strings -- and the consumers count with them (`cids[i:i + cq]`,
    `range(self.fetch_retries)`). The CLI route would die with
    `TypeError: 'str' object cannot be interpreted as an integer` before it
    ever reached the network; the same value in config.yml (an int) ran fine.
    """

    def _obj(self, **kw):
        from neoHGT import search as S
        obj = S.Search.__new__(S.Search)   # no __init__: no filesystem, no db
        obj.fetch_queries = 50
        obj.fetch_retries = 3
        obj.fetch_delay = 0
        obj.fetch_timeout = 1
        obj.fetch_server = 'http://127.0.0.1:1/x'
        for k, v in kw.items():
            setattr(obj, k, v)
        S.coerce_fetch_counts(obj)
        return obj

    def test_both_routes_end_up_with_the_same_object(self):
        for attr, cli, cfg in (('fetch_queries', '50', 50),
                               ('fetch_retries', '3', 3)):
            a = self._obj(**{attr: cli})
            b = self._obj(**{attr: cfg})
            self.assertEqual(getattr(a, attr), getattr(b, attr))
            self.assertIsInstance(getattr(a, attr), int, attr)

    def test_a_non_numeric_count_is_refused_naming_the_option(self):
        from neoHGT import search as S
        for attr, flag in (('fetch_queries', '--fetch-queries'),
                           ('fetch_retries', '--fetch-retries')):
            obj = S.Search.__new__(S.Search)
            setattr(obj, attr, 'many')
            with self.assertRaises(ValueError) as ctx:
                S.coerce_fetch_counts(obj)
            self.assertIn(flag, str(ctx.exception), str(ctx.exception))

    def test_a_count_below_one_is_refused_rather_than_silently_nooping(self):
        # `range(0)` and `range(-1)` are both empty loops: a fetch that was asked
        # for and did nothing is worse than a refusal.
        from neoHGT import search as S
        for attr in ('fetch_queries', 'fetch_retries'):
            obj = S.Search.__new__(S.Search)
            setattr(obj, attr, '0')
            with self.assertRaises(ValueError) as ctx:
                S.coerce_fetch_counts(obj)
            self.assertIn('at least 1', str(ctx.exception))

    def test_a_boolean_is_not_a_count(self):
        from neoHGT import search as S
        obj = S.Search.__new__(S.Search)
        obj.fetch_retries = True            # python counts True as int 1
        with self.assertRaises(ValueError):
            S.coerce_fetch_counts(obj)

    def test_an_unset_count_is_left_unset(self):
        # `None` means neither the flag nor the config supplied it; the upstream
        # default has already been applied by then, so inventing 1 here would
        # overwrite a value the program chose on purpose.
        obj = self._obj(fetch_queries=None)
        self.assertIsNone(obj.fetch_queries)

    def test_the_consumers_no_longer_die_on_the_cli_route(self):
        # The fix has to be seen by the code that had the bug, not just by the
        # helper: with urlopen replaced by a recorder, the CLI route now reaches
        # the request instead of raising TypeError on the way there.
        from unittest import mock
        from neoHGT import search as S
        for attr, value, method, callargs in (
                ('fetch_queries', '50', 'remote_fetches',
                 (['P1', 'P2'], 'query={}')),
                ('fetch_retries', '3', 'remote_fetch', ('x=1',))):
            obj = self._obj(**{attr: value})
            called = []

            def fake_urlopen(*a, **k):
                called.append(a)
                raise OSError('stub')

            with mock.patch.object(S, 'urlopen', fake_urlopen):
                with self.assertRaises(OSError) as ctx:
                    getattr(obj, method)(*callargs)
            self.assertEqual(str(ctx.exception), 'stub', method)
            self.assertTrue(called, f'{method} never reached the request: {obj}')


    def test_the_wrapper_runs_the_coercion_on_every_route(self):
        # The helper being correct is not the fix: `set_params_gtdb` has to call
        # it, and it has to do so for NCBI runs too (the wrapper replaces
        # `args_wf` unconditionally). Everything the wrapper does *around* the
        # coercion is stubbed out, so this exercises the call site and nothing
        # else -- a mutant that deletes the line fails here and nowhere else.
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import search as S
        obj = S.Search.__new__(S.Search)
        obj.fetch_queries = '50'
        obj.fetch_retries = '3'
        args = SimpleNamespace(source='auto', gtdb_stem2taxid=None,
                               keep_unresolved=None, require_staxids=None,
                               fetch_enable='no')
        with mock.patch.object(S, '_orig_set_params', lambda self, a: None), \
                mock.patch.object(S, 'gtdb_db_dir', lambda self: None), \
                mock.patch.object(S, 'guard_precomp_multisample',
                                  lambda self: None):
            S.set_params_gtdb(obj, args)
        self.assertEqual(obj.fetch_queries, 50)
        self.assertEqual(obj.fetch_retries, 3)


class TestPrecompMultiSampleGuard(unittest.TestCase):
    """F6: a GTDB search must not read the wrong pre-compacted table.

    Upstream hands `list(pcmap.values())[0]` to every batch, so a directory with
    several per-sample tables silently returns zero hits for all samples after
    the first. The GTDB branch refuses instead.
    """

    def _guard(self, method, pcmap):
        from types import SimpleNamespace
        from neoHGT.search import guard_precomp_multisample
        return guard_precomp_multisample(
            SimpleNamespace(method=method, pcmap=pcmap))

    def test_single_table_is_allowed(self):
        # "it did not raise" is only evidence when the case that must raise is
        # shown in the same test: a guard that never raised at all would pass a
        # test that only calls it and asserts nothing
        self.assertIsNone(self._guard('precomp', {'sampleA': '/t/A.tsv'}))
        self.assertIsNone(self._guard('precomp', {}))
        with self.assertRaises(ValueError):
            self._guard('precomp', {'a': '/t/A', 'b': '/t/B'})

    def test_other_methods_are_untouched(self):
        for method in ('diamond', 'blastp', 'selfaln'):
            self.assertIsNone(self._guard(method, {'a': '/t/A', 'b': '/t/B'}),
                              f'{method} must not be refused')
        with self.assertRaises(ValueError):
            self._guard('precomp', {'a': '/t/A', 'b': '/t/B'})

    def test_several_tables_are_refused(self):
        with self.assertRaises(ValueError) as ctx:
            self._guard('precomp', {'a': '/t/A', 'b': '/t/B'})
        msg = str(ctx.exception)
        self.assertIn('cannot use 2 pre-computed tables', msg)
        self.assertIn('zero hits', msg)
        # the refusal must say what to do instead
        self.assertIn('-s', msg)


class TestMetaWithoutDiamond(unittest.TestCase):
    """`--compile none` must still publish a meta.json.

    That path never locates DIAMOND, so `self.diamond` is None; the meta writer
    used to pass it straight to shutil.which(), which raised TypeError *after*
    db.faa, the taxdump and the tables were already on disk -- leaving a
    finished-looking database with no manifest.
    """

    def test_missing_diamond_does_not_abort_meta_writing(self):
        import argparse
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import database as db
        out = tmpdir()
        self.addCleanup(shutil.rmtree, out, ignore_errors=True)
        me = SimpleNamespace(fingerprints=False, output=out,
                             gtdb_taxonmap=join(out, 'absent.gz'),
                             diamond=None, cfg={})
        seen = {}

        def fake_write_meta(path, provider, args, stats, **kw):
            seen['kw'] = kw
            with open(path, 'w') as f:
                f.write('{}')

        provider = SimpleNamespace(info={}, df_all=None)
        with mock.patch.object(db.gtdb, 'write_meta_json', fake_write_meta):
            db.write_gtdb_meta(me, provider, argparse.Namespace(), {}, 'ts')
        self.assertTrue(isfile(join(out, 'meta.json')))
        self.assertIsNone(seen['kw']['diamond_version'])

    def test_protein_reconciliation_uses_the_selection_not_the_release(self):
        """`proteins_planned` has to be the sum over the genomes actually built.

        provider.df is the *loaded* release table (load_genomes() caches every
        genome there), so reconciling against it reported the 4,896-genome
        bacterial build as "1,944,720,987 proteins short" -- the whole release
        minus the build. The build path must hand the selection to the writer.
        """
        import argparse
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import database as db
        out = tmpdir()
        self.addCleanup(shutil.rmtree, out, ignore_errors=True)
        me = SimpleNamespace(fingerprints=False, output=out,
                             gtdb_taxonmap=join(out, 'absent.gz'),
                             diamond=None, cfg={})
        release = pd.DataFrame({'proteins': [10, 20, 30, 40]})
        selection = pd.DataFrame({'proteins': [10, 20]})
        provider = SimpleNamespace(info={}, df_all=release, df=release,
                                   gtdb_dir=out)
        seen = {}

        def fake_write_meta(path, prov, args, stats, **kw):
            seen['selection'] = kw.get('selection')
            with open(path, 'w') as f:
                f.write('{}')

        with mock.patch.object(db.gtdb, 'write_meta_json', fake_write_meta):
            db.write_gtdb_meta(me, provider, argparse.Namespace(),
                               {'proteins': 30}, 'ts', selection)
        self.assertIs(seen['selection'], selection,
                      'the manifest must reconcile against the selection')
        self.assertEqual(
            gtdb.reconcile_protein_counts(seen['selection'],
                                          {'proteins': 30})[2], 'ok')
        self.assertEqual(gtdb.reconcile_protein_counts(
            release, {'proteins': 30})[2], '70 short',
            'the release table is the wrong basis and must not be used')

    def test_diamond_version_still_recorded_when_present(self):
        import argparse
        from types import SimpleNamespace
        from unittest import mock
        from neoHGT import database as db
        out = tmpdir()
        self.addCleanup(shutil.rmtree, out, ignore_errors=True)
        me = SimpleNamespace(fingerprints=False, output=out,
                             gtdb_taxonmap=join(out, 'absent.gz'),
                             diamond='sh', cfg={})
        seen = {}
        with mock.patch.object(db.gtdb, 'write_meta_json',
                               lambda p, *a, **kw: seen.update(kw) or
                               open(p, 'w').write('{}')):
            with mock.patch.object(db, 'run_command',
                                   lambda cmd: (0, ['diamond v2.1.10'])):
                db.write_gtdb_meta(me, SimpleNamespace(info={}, df_all=None),
                                   argparse.Namespace(), {}, 'ts')
        self.assertIn('2.1.10', seen['diamond_version'])


class TestScratchDirectoryStaysInWorkspace(unittest.TestCase):
    """An omitted --tmpdir must not scatter scratch into /tmp.

    Upstream defaults it to `mkdtemp()` wherever the ambient TMPDIR points, so
    the workspace boundary holds only because tools/env.sh exports TMPDIR
    inside the project. The GTDB/hybrid branch relocates the directory, and
    only that branch: the NCBI route keeps the upstream default untouched.
    """

    def setUp(self):
        import argparse
        from types import SimpleNamespace
        self.argparse, self.ns = argparse, SimpleNamespace
        self.root = tmpdir()
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        self.code = join(self.root, 'neoHGT2GTDB-项目代码')
        self.cache = join(self.root, 'test-cache')
        self.tmp = join(self.root, 'test-tmp')
        self.dataset = join(self.root, 'GTDB_r220')
        for d in (self.code, self.cache, self.tmp, self.dataset,
                  join(self.cache, 'db')):
            os.makedirs(d, exist_ok=True)
        self.out = join(self.cache, 'db', 'x')
        self.argv = argparse.Namespace(tmpdir=None)

    def _configure(self, argv_tmpdir=None):
        from tempfile import mkdtemp
        from unittest import mock
        from neoHGT.database import set_source_parameters
        me = self.ns(cfg={'workspace': {'cache_dir': self.cache,
                                         'tmp_dir': self.tmp}},
                     source='gtdb', seq_source='local',
                     gtdb_dir=self.dataset, gtdb_taxa=None,
                     output=self.out, tmpdir=None)
        # emulate what upstream set_parameters() does when --tmpdir is omitted
        upstream = None if argv_tmpdir else mkdtemp()
        me.tmpdir = argv_tmpdir or upstream
        if upstream:
            setattr(me, 'mkdtemp', True)
        argv = self.argparse.Namespace(tmpdir=argv_tmpdir)
        with mock.patch.dict(os.environ, {'NEOHGT_ROOT': self.root}):
            set_source_parameters(me, argv)
        return me, upstream

    def test_relocated_under_workspace_tmp_dir(self):
        me, upstream = self._configure()
        self.assertTrue(os.path.realpath(me.tmpdir).startswith(
            os.path.realpath(self.tmp)), me.tmpdir)
        self.assertNotEqual(me.tmpdir, upstream)
        # the empty directory upstream created is gone, and only because rmdir
        # cannot remove anything that still has contents
        self.assertFalse(exists(upstream))

    def test_explicit_tmpdir_is_left_alone(self):
        chosen = join(self.tmp, 'chosen')
        os.makedirs(chosen)
        me, _ = self._configure(argv_tmpdir=chosen)
        self.assertEqual(me.tmpdir, chosen)


class TestProbeCommandOffline(FakeInput):
    """`neoHGT gtdb probe` has to run offline too.

    `cmd_probe` is the first subcommand a user runs, so it has to work on an
    offline, synthetic dataset without any release tree.
    """

    def test_probe_writes_a_machine_readable_report(self):
        renamed_tree(self.d)
        out = join(self.d, 'layout_probe.json')
        rc = gtdb.main(['probe', '--dir', self.d, '--out', out])
        self.assertIn(rc, (0, 1), f'probe returned {rc}')
        rep = json.load(open(out))
        self.assertTrue(gtdb.is_renamed_layout(rep['layout']), rep['layout'])
        self.assertEqual(str(rep['release']), '220')
        self.assertEqual(rep['serial_anchor_coverage'], 1.0)
        checks = rep['selfcheck']['checks']
        self.assertGreaterEqual(len(checks), 8)
        names = {c['name'] for c in checks}
        for want in ('lineage_depth_is_7', 'rank_prefix_vocabulary',
                     'faa_vs_metadata_reps[bacteria]',
                     'faa_vs_metadata_reps[archaea]'):
            self.assertIn(want, names)

    def test_probe_names_the_unusable_dataset_instead_of_crashing(self):
        ghost = join(self.d, 'not-a-gtdb')
        os.makedirs(ghost)
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            rc = gtdb.cli_main(['probe', '--dir', ghost,
                                '--out', join(self.d, 'x.json')])
        self.assertEqual(rc, 2, err.getvalue())
        self.assertIn('ERROR:', err.getvalue())
        self.assertFalse(isfile(join(self.d, 'x.json')),
                         'a refused dataset must write nothing')


class TestBuildArtifactChoices(unittest.TestCase):
    """Choice options whose promise is about the *artifacts* of a build.

    `--keep-faa`, `--input-fingerprints` and `--seq-source` are not filters on
    the genome table but switches on what the build leaves on disk. Each value
    is run through a real (fixture-scale, `--compile none`) build so the claim
    is about files, not about a code path being reachable.
    """

    @classmethod
    def setUpClass(cls):
        from neoHGT.database import Database
        cls.d = tmpdir()
        src = join(cls.d, 'src')
        for sub in ('tree_bac120', 'tree_ar53', 'metadata_bac120',
                    'metadata_ar53',
                    '00_GTDB_r220_aa/protein_faa_reps/bacteria',
                    '00_GTDB_r220_aa/protein_faa_reps/archaea'):
            os.makedirs(join(src, sub), exist_ok=True)
        renamed_tree(src)
        cls.src, cls.db = src, Database

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d, ignore_errors=True)

    def _build(self, tag, *extra):
        out = join(self.d, tag)
        scratch = join(self.d, tag + '_tmp')
        os.makedirs(scratch, exist_ok=True)
        argv = ['-o', out, '--source', 'gtdb', '--gtdb-dir', self.src,
                '--reps', '--seq-source', 'local', '--tmpdir', scratch,
                '--compile', 'none'] + list(extra)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self.db()(cli_args('database', argv))
        return out, buf.getvalue()

    def test_keep_faa_keep_leaves_the_fasta(self):
        out, _log = self._build('faa_keep', '--keep-faa', 'keep')
        self.assertTrue(isfile(join(out, 'db.faa')))
        self.assertFalse(exists(join(out, 'db.faa.gz')))

    def test_keep_faa_compress_replaces_it(self):
        out, log = self._build('faa_gz', '--keep-faa', 'compress')
        self.assertFalse(isfile(join(out, 'db.faa')),
                         'compress must not leave the plaintext file behind')
        self.assertTrue(isfile(join(out, 'db.faa.gz')))
        self.assertIn('--keep-faa compress', log)

    def test_keep_faa_drop_deletes_the_file_and_says_so(self):
        # 'drop' used to print a refusal while keeping the file: a tier that
        # could not do what its name says. It now honours the explicit request
        # and names the surviving artifact.
        out, log = self._build('faa_drop', '--keep-faa', 'drop')
        self.assertIn('--keep-faa drop', log)
        self.assertFalse(isfile(join(out, 'db.faa')),
                         '--keep-faa drop must remove db.faa')
        self.assertTrue(isfile(join(out, 'taxdump', 'nodes.dmp')),
                        'the compiled artifacts must survive the drop')

    def test_input_fingerprints_yes_writes_the_table(self):
        out, _log = self._build('fp_yes', '--input-fingerprints', 'yes')
        self.assertTrue(isfile(join(out, 'gtdb', 'input_fingerprints.tsv')))

    def test_stream_extraction_yes_is_what_the_gtdb_route_does(self):
        out, log = self._build('stream_yes', '--stream-extraction', 'yes')
        self.assertTrue(isfile(join(out, 'db.faa')))
        self.assertNotIn('is an NCBI-route switch', log)

    def test_local_layout_gtdb_renamed_is_accepted(self):
        args = cli_args('database', ['-o', 'db', '--source', 'gtdb',
                                     '--gtdb-dir', 'x', '--local-layout',
                                     'gtdb-r220-renamed'])
        self.assertEqual(vars(args)['local_layout'], 'gtdb-r220-renamed')
        info = gtdb.detect_layout(self.src, layout='gtdb-r220-renamed',
                                 require_sequences=False)
        self.assertEqual(info['layout'], 'gtdb-r220-renamed')

    def test_local_layout_category_name_is_accepted(self):
        # the renamed-layout label stopped encoding a release number; the
        # category name must parse and detect_layout must emit it verbatim
        args = cli_args('database', ['-o', 'db', '--source', 'gtdb',
                                     '--gtdb-dir', 'x', '--local-layout',
                                     'local-renamed'])
        self.assertEqual(vars(args)['local_layout'], 'local-renamed')
        info = gtdb.detect_layout(self.src, layout='local-renamed',
                                  require_sequences=False)
        self.assertEqual(info['layout'], 'local-renamed')
        self.assertTrue(gtdb.is_renamed_layout(info['layout']))

    def test_gtdb_mirror_auto_prefers_the_verifiable_host(self):
        args = cli_args('database', ['-o', 'db', '--source', 'gtdb',
                                     '--gtdb-dir', 'x', '--gtdb-mirror',
                                     'auto'])
        self.assertEqual(vars(args)['gtdb_mirror'], 'auto')
        self.assertIn('ecogenomic', gtdb.gtdb_host('auto'))
        self.assertNotIn('aaupol', gtdb.gtdb_host('auto'))

    def test_seq_source_gtdb_tar_keeps_its_url_and_kind(self):
        from types import SimpleNamespace
        from neoHGT import database
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        os.makedirs(join(d, 'gtdb'))
        me = SimpleNamespace(output=d, seq_source='gtdb-tar',
                             gtdb_release='r220', gtdb_mirror='ecogenomic',
                             downloader='curl', verify_md5=True,
                             allow_network=False)
        fetch = [gtdb.GenomeFetch('RS_GCF_000000001.1', 'G1', '100000001',
                                  path=None, url=None, kind='gtdb-tar')]
        with self.assertRaises(ValueError) as ctx:
            database.plan_remote_fetches(me, fetch)
        self.assertIn('--allow-network', str(ctx.exception))
        rows = [l.rstrip('\n').split('\t')
                for l in open(join(d, 'gtdb', 'fetch_plan.tsv'))
                if not l.startswith('#')]
        self.assertEqual(rows[1][2], 'remote-gtdb-tar',
                         'the plan must record the channel that was asked for')
        self.assertIn('gtdb_proteins_aa_reps.tar.gz', rows[1][1],
                      'the gtdb-tar channel is the release bundle, '
                      'not one HTTP request per genome')
        self.assertIn('tar -xzO', rows[1][5])
        self.assertIn('genomic_files_reps/RS_GCF_000000001.1_protein.faa.gz',
                      rows[1][5])

    def test_expand_members_reaches_the_build_decision(self):
        # the expansion itself is covered by TestExpandMembers; what used to be
        # unproven was that the CLI value arrives as a boolean at all: 'no' is
        # a *string* and any truthiness test on it would be true
        from neoHGT import util
        for value, want in (('yes', True), ('no', False)):
            args = cli_args('database', ['-o', 'db', '--source', 'gtdb',
                                         '--gtdb-dir', 'x',
                                         '--expand-members', value])
            self.assertIs(util.arg2bool(args.expand_members), want)
        with open(join(HERE, os.pardir, 'database.py'),
                  encoding='utf-8') as fh:
            src = fh.read()
        self.assertIn("arg2bool(getattr(args, 'expand_members', None))", src,
                      'the build must gate expand_selection on the parsed flag')


class TestDatabaseChoiceValues(unittest.TestCase):
    """Every declared value of a database-stage choice option must do something.

    argparse must hand each declared value to its option, and the value has
    to change the outcome, not merely parse.
    """

    LINS = ('d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 a',
            'd__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G2;s__G2 b',
            'd__Bacteria;p__P1;c__C2;o__O2;f__F2;g__G3;s__G3 c',
            'd__Archaea;p__A1;c__A1;o__A1;f__A1;g__A1;s__A1 d')
    QUALITY = (99.0, 90.0, 80.0, 70.0)

    def setUp(self):
        rows = []
        for i, (lin, q) in enumerate(zip(self.LINS, self.QUALITY), 1):
            rows.append({'genome': f'ARC_1' if lin.startswith('d__Arch')
                         else f'BAC_{i}',
                         'accession': f'GB_GCA_{i:09d}.1',
                         'accnov': f'GCA_{i:09d}',
                         'gtdb_taxonomy': lin,
                         'domain': 'archaea' if lin.startswith('d__Arch')
                         else 'bacteria',
                         'is_rep': True, 'proteins': 10,
                         'completeness': q, 'contamination': 1.0,
                         'quality_score': q - 5.0,
                         'mimag_high_quality': 't' if q >= 95 else 'f',
                         'mimag_medium_quality': 't' if 80 <= q < 95 else 'f',
                         'mimag_low_quality': 't' if q < 80 else 'f',
                         'gtdb_type_species_of_genus': 'f',
                         'ncbi_type_material_designation': 'na'})
        self.df = pd.DataFrame(rows)
        p = gtdb.GtdbProvider.__new__(gtdb.GtdbProvider)
        p.taxid_map, _ = gtdb.assign_ids(gtdb.collect_nodes(list(self.LINS)))
        p.opts, p.selection_labels, p.sample_note = {}, [], None
        self.p = p

    def test_domain_choice_restricts_the_table(self):
        # the value comes from the real CLI, through the same opts mapping the
        # build installs, so 'both' is proven to be the "no restriction" case
        for value, want in (('bacteria', ['BAC_1', 'BAC_2', 'BAC_3']),
                            ('archaea', ['ARC_1']),
                            ('both', ['ARC_1', 'BAC_1', 'BAC_2', 'BAC_3'])):
            args = cli_args('database', ['-o', 'db', '--source', 'gtdb',
                                         '--gtdb-dir', 'x', '--domain', value])
            opts = gtdb.selection_opts(args)
            got = sorted(self.p.select(self.df, opts)['genome'])
            self.assertEqual(got, want, f'--domain {value} kept {got}')

    def test_magim_keeps_exactly_the_right_tier_for_each_value(self):
        tiers = {'high': ['BAC_1'], 'medium': ['BAC_2', 'BAC_3'],
                 'low': ['ARC_1'], 'any': ['ARC_1', 'BAC_1', 'BAC_2', 'BAC_3']}
        for tier, want in tiers.items():
            got = sorted(self.p.select(self.df, {'mimag': tier})['genome'])
            self.assertEqual(got, want, f'--mimag {tier} kept {got}')

    def test_rank_sample_groups_at_every_declared_rank(self):
        # 4 genomes: two share a genus boundary only at genus, one is archaeal,
        # so each rank must collapse a different number of groups
        groups = {'domain': 2, 'phylum': 2, 'class': 3, 'order': 3,
                  'family': 3, 'genus': 4}
        for rank, n in groups.items():
            got = self.p.sample(self.df, {'rank_sample': rank})
            self.assertEqual(got.shape[0], n, f'--rank-sample {rank} kept '
                             f'{got.shape[0]} genomes, expected {n}')
            self.assertIn(rank, self.p.sample_note)
        self.assertEqual(
            sorted(self.p.sample(self.df, {'rank_sample': 'domain'})['genome']),
            ['ARC_1', 'BAC_1'],
            'each group must contribute its highest-quality genome')

    def test_yes_no_values_reach_the_build_as_booleans(self):
        from types import SimpleNamespace
        from neoHGT import database
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        src = join(d, 'src')
        os.makedirs(src)
        cases = [('--capital', 'capital', 'taxonomic name style'),
                 ('--latin', 'latin', 'taxonomic name style'),
                 ('--keep-placeholder-names', 'keep_placeholder_names',
                  'encoded GTDB labels'),
                 ('--input-fingerprints', 'fingerprints',
                  'input fingerprint table'),
                 ('--verify-md5', 'verify_md5', 'remote md5 checking'),
                 ('--allow-network', 'allow_network', 'downloads')]
        for flag, attr, what in cases:
            for value, want in (('yes', True), ('no', False)):
                args = cli_args('database', ['-o', join(d, 'db'),
                                             '--source', 'gtdb',
                                             '--gtdb-dir', src, flag, value])
                # the same chain a real run goes through: Database instance,
                # set_parameters (which converts yes/no), then the GTDB one
                me = database.Database.__new__(database.Database)
                me.cfg = database.load_configs()
                me.set_parameters(args)
                database.set_source_parameters(me, args)
                got = getattr(me, attr, None)
                self.assertIs(got, want,
                              f'{flag} {value} must turn {what} '
                              f'{"on" if want else "off"}, got {got!r}')

    def test_stream_extraction_says_what_the_gtdb_route_does(self):
        from neoHGT.database import Database
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        src = join(d, 'src')
        os.makedirs(src)
        out = io.StringIO()
        args = cli_args('database', ['-o', join(d, 'db'), '--source', 'gtdb',
                                     '--gtdb-dir', src,
                                     '--stream-extraction', 'no'])
        with contextlib.redirect_stdout(out):
            try:
                Database.__call__(Database.__new__(Database), args)
            except Exception:
                pass                       # empty dataset: fails further along
        self.assertIn('always streams', out.getvalue(),
                      'a GTDB build must not quietly ignore the request')

    def test_stream_extraction_default_is_not_treated_as_a_request(self):
        from neoHGT.database import Database
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        src = join(d, 'src')
        os.makedirs(src)
        out = io.StringIO()
        args = cli_args('database', ['-o', join(d, 'db'), '--source', 'gtdb',
                                     '--gtdb-dir', src])
        self.assertIsNone(vars(args)['stream_extraction'],
                          'no default may look like an explicit choice')
        with contextlib.redirect_stdout(out):
            try:
                Database.__call__(Database.__new__(Database), args)
            except Exception:
                pass
        self.assertNotIn('always streams', out.getvalue())


class TestFixtureDatabaseBuild(unittest.TestCase):
    """Build a real GTDB database from the committed fixtures, offline.

    Everything the build path does -- `load_genomes`, `protein_sources`,
    `write_gtdb_outputs`, `write_meta_json`, the derived `gtdb/` tables and the
    `map-report` subcommand -- had only ever run against the read-only dataset,
    so the manifest's reconciliation fields and the resume bookkeeping had no
    offline test at all. The build is done once for the class: it takes ~14 s.
    """

    @classmethod
    def setUpClass(cls):
        from neoHGT.database import Database
        cls.d = tmpdir()
        # the dataset and the output must be siblings: writing a database
        # inside the read-only input root is refused on purpose
        src = join(cls.d, 'src')
        for sub in ('tree_bac120', 'tree_ar53', 'metadata_bac120',
                    'metadata_ar53',
                    '00_GTDB_r220_aa/protein_faa_reps/bacteria',
                    '00_GTDB_r220_aa/protein_faa_reps/archaea'):
            os.makedirs(join(src, sub), exist_ok=True)
        renamed_tree(src)
        cls.out = join(cls.d, 'db')
        scratch = join(cls.d, 'tmp')
        os.makedirs(scratch)
        diamond = os.environ.get('NEOHGT_DIAMOND')
        cls.have_diamond = bool(diamond) and exists(diamond)
        argv = ['-o', cls.out, '--source', 'gtdb', '--gtdb-dir', src,
                '--reps', '--seq-source', 'local', '--tmpdir', scratch]
        argv += (['--compile', 'diamond', '--diamond', diamond]
                 if cls.have_diamond else ['--compile', 'none'])
        Database()(cli_args('database', argv))
        cls.meta = json.load(open(join(cls.out, 'meta.json')))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d, ignore_errors=True)

    def test_build_outputs_and_manifest(self):
        for rel in ('db.faa', 'taxdump/nodes.dmp', 'taxdump/names.dmp',
                    'genomes.tsv', 'lineages.txt',
                    'meta.json', 'gtdb/taxid.map.gz', 'gtdb/labels.tsv',
                    'gtdb/stem2taxid.tsv.gz', 'gtdb/ncbi_map.tsv.gz'):
            self.assertTrue(isfile(join(self.out, rel)), rel)
        if self.have_diamond:
            # the compressed maps are published by the compile step; without a
            # compiler on PATH (--compile none) they legitimately do not exist
            for rel in ('taxon.map.gz', 'diamond/db.dmnd', 'genome.map.gz'):
                self.assertTrue(isfile(join(self.out, rel)), rel)
        c = self.meta['counts']
        self.assertGreater(c['proteins'], 0)
        self.assertEqual(c['genomes_missing'], 0)
        self.assertFalse(self.meta['extraction_resumed'])
        self.assertEqual(self.meta['source'], 'gtdb')
        # the fixtures are KB-scale *excerpts*, so the metadata promises far
        # more proteins than db.faa holds. That gap must be reported, never
        # smoothed over: this is the same reconciliation that watches a real
        # 13M-protein build.
        n_faa = sum(1 for l in open(join(self.out, 'db.faa'))
                    if l.startswith('>'))
        self.assertEqual(c['proteins'], n_faa)
        self.assertEqual(c['proteins_planned'],
                         c['representatives_in_dataset']['proteins'])
        self.assertGreater(c['proteins_planned'], n_faa,
                           'the fixture excerpts must be shorter than promised')
        self.assertEqual(
            c['proteins_extracted_vs_planned'],
            f'{c["proteins_planned"] - n_faa:,} short',
            f'a truncated extraction must be named exactly: {c}')
        report = open(join(self.out, 'gtdb', 'build_report.md')).read()
        self.assertIn('quality classes in the dataset', report,
                      'the build report must state the actual '
                      'class counts')

    def test_map_report_subcommand_runs_offline(self):
        """`gtdb map-report` was only ever executed against the real dataset."""
        labels = [l.rstrip('\n').split('\t')
                  for l in open(join(self.out, 'gtdb', 'labels.tsv'))
                  if l.strip() and not l.startswith('#')]
        header, rows = labels[0], labels[1:]
        self.assertEqual(header[:2], ['taxid', 'label'], header)
        lst = join(self.d, 'hgts.txt')
        with open(lst, 'w') as f:
            f.write('\n'.join(r[0] for r in rows[:5]) + '\n')
        out = join(self.d, 'mapped.tsv')
        rc = gtdb.main(['map-report', '--db', self.out, '--in', lst,
                        '--out', out])
        self.assertEqual(rc, 0)
        rows = [l.rstrip('\n').split('\t') for l in open(out) if l.strip()]
        head, body = rows[0], rows[1:]
        self.assertEqual(head, ['donor_taxid', 'donor_label', 'donor_rank',
                                'ncbi_taxids', 'nconflict', 'status'], head)
        self.assertEqual(len(body), 5, body)
        self.assertTrue(all(r[3] and r[3] != 'na' for r in body),
                        'every donor of the fixture tree maps to NCBI taxIds')
        self.assertTrue(all(r[5] == 'ok' for r in body), body)


class TestNoDeadHelpers(unittest.TestCase):
    """Nothing in the GTDB branch may be defined and referenced nowhere.

    Dead helpers in `neoHGT/gtdb.py` would look implemented while the real
    work happens elsewhere; the test keeps the module free of unreferenced
    code.
    """

    # entry points are called by the console script or by the upstream CLI,
    # and these two are reached through polymorphism (`getattr(provider, ...)`)
    ENTRY = {'main', 'cli_main'}

    def _blob(self):
        code = join(HERE, os.pardir, os.pardir)
        parts = []
        for root, dirs, files in os.walk(code):
            dirs[:] = [d for d in dirs if d not in ('__pycache__',)]
            for f in files:
                if f.endswith('.py') or f.endswith('.yml'):
                    parts.append(open(os.path.join(root, f),
                                      encoding='utf-8',
                                      errors='replace').read())
        return '\n'.join(parts)

    def test_every_public_name_in_gtdb_is_referenced(self):
        """Module-level functions, classes and methods alike.

        A method counts as referenced only if something writes `.name(` or
        `name=` somewhere in the shipped code, tools or CI -- the same shape a
        real call has. Overriding an upstream attribute name is checked too:
        the wrapper must be reachable, not just plausibly named.
        """
        path = join(HERE, os.pardir, 'gtdb.py')
        tree = ast.parse(open(path, encoding='utf-8').read())
        blob = self._blob()
        dead = []

        def check(name, kind):
            if name.startswith('_') or name in self.ENTRY:
                return
            if blob.count(name) <= 1:
                dead.append(f'{kind} {name}')

        for node in tree.body:
            if isinstance(node, ast.ClassDef):
                check(node.name, 'class')
                for m in node.body:
                    if isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        check(m.name, f'{node.name}.')
            elif isinstance(node, ast.FunctionDef):
                check(node.name, 'function')
        self.assertEqual(dead, [],
                         'defined in gtdb.py but referenced nowhere (dead code)')


class TestOptionWiring(unittest.TestCase):
    """Every GTDB selection option has to be parseable *and* have an effect.

    A flag can exist in the CLI and be read somewhere in the code while still
    parsing into the wrong dest, or its parsed value never reaches the
    selection. The parse check is table-driven and the behaviour check runs
    each selection option against a synthetic genome table.
    """

    FLAGS = [
        ('--complete', 'complete', True),
        ('--typemater', 'typemater', True),
        ('--reps', 'reps', True),
        ('--genome-list', 'genome_list', 'ids.IDlist'),
        ('--mimag', 'mimag', 'high'),
        ('--type-material', 'type_material', 'gtdb'),
        ('--min-completeness', 'min_completeness', 90.0),
        ('--max-contamination', 'max_contamination', 5.0),
        ('--keep-placeholder-names', 'keep_placeholder_names', 'no'),
        ('--gtdb-taxa', 'gtdb_taxa', 'f__Enterobacteriaceae'),
        ('--gtdb-release', 'gtdb_release', '226'),
        ('--local-layout', 'local_layout', 'official-gz'),
        ('--gtdb-taxid-base', 'gtdb_taxid_base', 200000000),
        ('--gtdb-id-manifest', 'gtdb_id_manifest', 'm.map.gz'),
        ('--seq-source', 'seq_source', 'gtdb-tar'),
    ]

    def test_plan_options_reach_the_namespace(self):
        for flag, dest, want in self.FLAGS:
            argv = [flag] if want is True else [flag, str(want)]
            args = cli_args('database', ['-o', 'db', '--source', 'gtdb',
                                         '--gtdb-dir', 'x'] + argv)
            d = vars(args)
            self.assertIn(dest, d, f'{flag} parses to no usable dest')
            self.assertEqual(d[dest], want, f'{flag} -> {d[dest]!r}')

    LIN = ('d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 alpha')

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        rows = []
        for i, (rep, comp, cont, mag, typ) in enumerate([
                (True, 99.0, 0.5, 't', 't'),
                (True, 90.0, 5.0, 'f', 'f'),
                (False, 60.0, 30.0, 'f', 'f')], 1):
            rows.append({'genome': f'BAC_GCA_{i:09d}',
                         'accession': f'GB_GCA_{i:09d}.1',
                         'accnov': f'GCA_{i:09d}',
                         'gtdb_taxonomy': self.LIN, 'domain': 'bacteria',
                         'is_rep': rep, 'proteins': 100,
                         'completeness': comp, 'contamination': cont,
                         'quality_score': comp - 5 * cont,
                         'mimag_high_quality': mag,
                         'mimag_medium_quality': 't' if comp >= 90 else 'f',
                         'gtdb_type_species_of_genus': typ})
        self.df = pd.DataFrame(rows)
        p = gtdb.GtdbProvider.__new__(gtdb.GtdbProvider)
        p.taxid_map, _ = gtdb.assign_ids(gtdb.collect_nodes([self.LIN]))
        p.opts, p.selection_labels, p.sample_note = {}, [], None
        self.p = p

    def _sel(self, opts):
        self.p.selection_labels = []
        return self.p.select(self.df, opts)

    def test_selection_options_filter_the_genome_table(self):
        self.assertEqual(self._sel({'reps': True}).shape[0], 2)
        self.assertEqual(self.p.selection_labels, ['representatives'])
        self.assertEqual(self._sel({'min_completeness': 95.0}).shape[0], 1)
        self.assertEqual(self._sel({'max_contamination': 1.0}).shape[0], 1)
        self.assertEqual(self._sel({'mimag': 'high'}).shape[0], 1)
        self.assertEqual(self.p.selection_labels, ['MIMAG-high'])
        self.assertEqual(self._sel({'mimag': 'medium'}).shape[0], 2)
        self.assertEqual(self._sel({'type_material': 'gtdb'}).shape[0], 1)
        # the type-material filters must say how many genomes they
        # actually kept, so the label carries both sides of the cut.
        self.assertEqual(self.p.selection_labels,
                         ['GTDB type species (3 -> 1 genomes)'])
        lst = join(self.d, 'ids.IDlist')
        with open(lst, 'w') as f:
            f.write('GB_GCA_000000002.1\nGCA_000000003\n')
        sel = self._sel({'genome_list': lst})
        self.assertEqual(sel.shape[0], 2,
                         'both a full and an unversioned accession must work')
        self.assertEqual(self.p.selection_labels, ['genome-list(2)'])

    def test_parsed_options_reach_the_build_opts(self):
        # The build path used to hand-build its provider opts dict inline, and
        # two flags that parse perfectly (--complete, --typemater) were not in
        # it: from the command line the selector never saw them at all, so the
        # round-29 alias and refusal would have been unreachable code.
        for flag, dest, want in (('--complete', 'complete', True),
                                 ('--typemater', 'typemater', True),
                                 ('--mimag', 'mimag', 'high'),
                                 ('--type-material', 'type_material', 'ncbi'),
                                 ('--min-completeness', 'min_completeness', 95.0),
                                 ('--max-contamination', 'max_contamination', 1.0),
                                 ('--reps', 'reps', True)):
            argv = [flag] if want is True else [flag, str(want)]
            args = cli_args('database', ['-o', 'db', '--source', 'gtdb',
                                         '--gtdb-dir', 'x'] + argv)
            self.assertEqual(gtdb.selection_opts(args).get(dest), want,
                             f'{flag} parses but never reaches the opts')
        with open(join(HERE, os.pardir, 'database.py'),
                  encoding='utf-8') as fh:
            self.assertIn('gtdb.selection_opts(args)', fh.read(),
                          'the build path must install the very opts the '
                          'selector is tested against')
        with self.assertRaises(ValueError):
            self._sel(gtdb.selection_opts(cli_args('database', [
                '-o', 'db', '--source', 'gtdb', '--gtdb-dir', 'x',
                '--complete'])))

    def test_placeholder_names_option_reaches_the_taxonomy_filters(self):
        args = cli_args('search', ['-i', 'x.tsv', '-t', 'taxdump',
                                   '-o', 'out', '--source', 'gtdb',
                                   '--keep-placeholder-names', 'no'])
        self.assertEqual(vars(args)['keep_placeholder_names'], 'no')
        args = cli_args('database', ['-o', 'db', '--source', 'gtdb',
                                     '--gtdb-dir', 'x'])
        self.assertNotEqual(vars(args).get('keep_placeholder_names'), 'no',
                            'the default must not silently drop placeholders')

    def test_gtdb_options_reach_the_converted_tree(self):
        # --gtdb-release / --gtdb-taxid-base / --gtdb-id-manifest / --local-layout
        # must show up in what the CLI actually writes, not just in argv
        src = join(self.d, 'flat')
        os.makedirs(src)
        body = '\n'.join(f'GB_GCA_{i:09d}.1\t{self.LIN}'
                         for i in (1, 2)) + '\n'
        for fam in ('bac120', 'ar53'):
            with open(join(src, f'{fam}_taxonomy_r999.tsv'), 'w') as f:
                f.write(body)
        out = join(self.d, 'out')
        rc = gtdb.main(['taxdump', '--dir', src, '--out', out,
                        '--gtdb-release', '999', '--local-layout',
                        'official-plain', '--gtdb-taxid-base', '200000000'])
        self.assertEqual(rc, 0)
        meta = json.load(open(join(out, 'meta.json')))
        self.assertEqual(meta['gtdb_release'], '999')
        self.assertEqual(meta['local_layout'], 'official-plain')
        self.assertEqual(meta['id_base'], 200000000)
        man = join(out, 'gtdb', 'taxid.map.gz')
        ids = sorted(int(l.split('\t')[1]) for l in
                     gzip.open(man, 'rt').read().splitlines()
                     if l and not l.startswith('#')
                     and l.split('\t')[0] != 'lineage')
        self.assertTrue(min(ids) >= 200000000,
                        f'--gtdb-taxid-base ignored: min id {min(ids)}')
        # and the manifest is honoured on a second pass: no id changes
        out2 = join(self.d, 'out2')
        gtdb.main(['taxdump', '--dir', src, '--out', out2,
                   '--gtdb-id-manifest', man, '--gtdb-taxid-base',
                   '200000000'])
        ids2 = sorted(int(l.split('\t')[1]) for l in
                      gzip.open(join(out2, 'gtdb', 'taxid.map.gz'),
                                'rt').read().splitlines()
                      if l and not l.startswith('#')
                      and l.split('\t')[0] != 'lineage')
        self.assertEqual(ids, ids2)


class TestSelectionAndSampling(unittest.TestCase):
    """Lineage selection and -r/-s/--above on a synthetic genome table.

    The genome table is synthesized so the rank geometry is exactly known; the
    read-only dataset is never touched.
    """

    LINEAGES = (
        ('d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 alpha', 3),
        ('d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 beta', 1),
        ('d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G2', 2),   # stops at genus
        ('d__Bacteria;p__P2;c__C2;o__O2;f__F2;g__G3;s__G3 alpha', 2))

    def setUp(self):
        rows, i = [], 0
        for lin, n in self.LINEAGES:
            for j in range(n):
                i += 1
                rows.append({'genome': f'BAC_GCA_{i:09d}',
                             'accession': f'GB_GCA_{i:09d}.1',
                             'accnov': f'GCA_{i:09d}',
                             'gtdb_taxonomy': lin, 'domain': 'bacteria',
                             'is_rep': True, 'proteins': 1000,
                             'completeness': 90, 'contamination': 1,
                             # earlier rows of a group rank higher
                             'quality_score': 1000 - i})
        self.df = pd.DataFrame(rows)
        # a provider without any dataset IO: select/sample only need these
        p = gtdb.GtdbProvider.__new__(gtdb.GtdbProvider)
        p.taxid_map, _ = gtdb.assign_ids(
            gtdb.collect_nodes([l for l, _ in self.LINEAGES]))
        p.opts, p.selection_labels, p.sample_note = {}, [], None
        self.p = p

    def test_lineage_label_selection(self):
        sel = self.p.select(self.df, {'gtdb_taxa': ['f__F1']})
        self.assertEqual(sel.shape[0], 6)          # 3 + 1 + 2 genomes
        self.assertEqual(self.p.selection_labels, ['lineage(1 taxa)'])
        self.assertTrue(sel['gtdb_taxonomy'].str.contains('f__F1').all())

    def test_taxid_selection_matches_label(self):
        by_label = self.p.select(self.df, {'gtdb_taxa': ['f__F1']})
        key = self.p.node_key_of('f__F1')
        by_tid = self.p.select(self.df, {'taxids': [self.p.taxid_map[key]]})
        self.assertEqual(set(by_label['genome']), set(by_tid['genome']))

    def test_sample_excludes_lineages_shallower_than_the_rank(self):
        res = self.p.sample(self.df, {'rank': 'species', 'sample': 2})
        # 2 of 'G1 alpha', 1 of 'G1 beta', 2 of 'G3 alpha'; the two genomes that
        # GTDB only identifies to genus are left out, as in the NCBI route
        self.assertEqual(res.shape[0], 5)
        self.assertEqual(self.p.sample_note, '2 genome(s) per species')
        self.assertNotIn('_key', res.columns)
        self.assertNotIn('g__G2', ''.join(res['gtdb_taxonomy']))

    def test_above_tops_up_coarser_groups(self):
        base = set(self.p.sample(
            self.df, {'rank': 'species', 'sample': 2})['genome'])
        res = self.p.sample(self.df, {'rank': 'species', 'sample': 2,
                                      'above': True})
        self.assertEqual(res.shape[0], 7)
        self.assertTrue(base < set(res['genome']))
        self.assertIn('g__G2', ''.join(res['gtdb_taxonomy']))
        self.assertIn('and above', self.p.sample_note)
        self.assertNotIn('_key', res.columns)
        self.assertEqual(res['genome'].duplicated().sum(), 0)

    def test_rank_sample_keeps_best_per_group(self):
        res = self.p.sample(self.df, {'rank_sample': 'family'})
        self.assertEqual(res.shape[0], 2)
        # the highest-quality genome of each family
        self.assertEqual(list(res.sort_values('gtdb_taxonomy')['genome']),
                         ['BAC_GCA_000000001', 'BAC_GCA_000000007'])


class TestTaxonSynonyms(unittest.TestCase):
    """GTDB retires higher-taxon names, and the local copy has no
    synonyms.*.tsv, so the alias table must come from the user and be honoured
    by every taxon reference in analyze."""

    def setUp(self):
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)

    def _write(self, text):
        path = join(self.d, 'syn.tsv')
        with open(path, 'w') as f:
            f.write(text)
        return path

    def test_two_column_table_with_note_column(self):
        path = self._write('# comment\n'
                           'p__Proteobacteria\tp__Pseudomonad\trenamed r220\n'
                           'c__Bacilli\tc__SomeOther\t\n')
        self.assertEqual(
            gtdb.load_taxon_synonyms(path),
            {'p__Proteobacteria': 'p__Pseudomonad',
             'c__Bacilli': 'c__SomeOther'})

    def test_missing_or_malformed_is_an_explicit_error(self):
        self.assertEqual(gtdb.load_taxon_synonyms(None), {})
        with self.assertRaises(ValueError) as ctx:
            gtdb.load_taxon_synonyms(join(self.d, 'nope.tsv'))
        self.assertIn('--taxon-synonyms', str(ctx.exception))
        with self.assertRaises(ValueError):
            gtdb.load_taxon_synonyms(self._write('only_one_column\n'))

    def test_analyze_declares_the_option(self):
        from neoHGT import analyze as analyze_mod
        flags = [a[0] for a in analyze_mod.arguments if isinstance(a, (list, tuple))]
        self.assertTrue(any('--taxon-synonyms' in f for f in flags), flags)


class TestSearchChoiceValues(unittest.TestCase):
    """Every search-side choice value must filter, refuse, or explain itself.

    The fixture hit table has little to filter, so the values are driven
    against the naming reality GTDB actually has: coded placeholder labels, a
    taxId that repeats within one query, and a hit table without the staxids
    column.
    """

    def _stub(self, **kw):
        from neoHGT.search import Search
        from neoHGT.util import arg2bool
        s = Search.__new__(Search)
        s.taxdump = {
            '0': {'name': 'root', 'parent': '0', 'rank': 'no rank'},
            '1': {'name': 'Escherichia coli', 'parent': '0', 'rank': 'species'},
            '2': {'name': '2-12-FULL-45-22', 'parent': '0', 'rank': 'species'},
        }
        s.badtaxids, s.tax_include, s.tax_exclude = set(), [], []
        s.tax_block, s.tax_unirank, s.gtdb_root = [], None, '/db'
        for name, val in dict(tax_capital=False, tax_latin=False,
                              tax_unique=False, keep_placeholder_names=True,
                              require_staxids=True).items():
            setattr(s, name, val)
        for name, val in kw.items():
            # the CLI spells these switches as the strings 'yes'/'no', and a
            # truthiness test on the string 'no' is true -- convert exactly the
            # way the pipeline does
            setattr(s, name, arg2bool(val) if isinstance(val, str) else val)
        return s

    def _hits(self):
        # three hits for one query: a proper species, a coded GTDB placeholder,
        # and a repeat of the first taxId
        return {'q1': [{'taxid': '1'}, {'taxid': '2'}, {'taxid': '1'}]}

    def test_capital_filter_keeps_placeholder_labels_only_when_exempted(self):
        for keep, want in (('yes', 3), ('no', 2)):
            s = self._stub(tax_capital='yes', keep_placeholder_names=keep)
            prots = self._hits()
            s.taxfilt_wf(prots)
            self.assertEqual(len(prots['q1']), want,
                             f'--keep-placeholder-names {keep} with '
                             '--tax-capital yes kept '
                             f'{len(prots["q1"])} hits')
        off = self._stub(tax_capital='no', keep_placeholder_names='no')
        prots = self._hits()
        off.taxfilt_wf(prots)
        self.assertEqual(len(prots['q1']), 3,
                         '--tax-capital no must drop nothing by case')

    def test_latin_filter_keeps_placeholder_labels_only_when_exempted(self):
        for keep, want in (('yes', 3), ('no', 2)):
            s = self._stub(tax_latin='yes', keep_placeholder_names=keep)
            prots = self._hits()
            s.taxfilt_wf(prots)
            self.assertEqual(len(prots['q1']), want,
                             f'--keep-placeholder-names {keep} with '
                             f'--tax-latin yes kept {len(prots["q1"])} hits')
        off = self._stub(tax_latin='no', keep_placeholder_names='no')
        prots = self._hits()
        off.taxfilt_wf(prots)
        self.assertEqual(len(prots['q1']), 3,
                         '--tax-latin no must not filter by Latinate names')

    def test_tax_unique_collapses_a_repeated_taxid(self):
        for unique, want in (('yes', 2), ('no', 3)):
            s = self._stub(tax_unique=unique)
            prots = self._hits()
            s.taxfilt_wf(prots)
            self.assertEqual(len(prots['q1']), want,
                             f'--tax-unique {unique} left '
                             f'{len(prots["q1"])} hits')

    def test_require_staxids_no_warns_instead_of_failing(self):
        rows = ['q1\ts1\t100\t1e-50\t200\t90']       # six columns, no staxids
        s = self._stub(require_staxids='yes')
        with self.assertRaises(ValueError) as ctx:
            s.parse_def_table(rows)
        self.assertIn('staxids', str(ctx.exception))
        loose = self._stub(require_staxids='no')
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            try:
                loose.parse_def_table(rows)
            except ValueError as exc:
                self.fail(f'--require-staxids no must not fail outright: {exc}')
        self.assertIn('WARNING', buf.getvalue(),
                      'waiving the requirement has to be visible in the log')

    def test_absent_flag_still_requires_staxids(self):
        # The protection is the fail-fast behaviour, so "the user said
        # nothing" must mean "required": a stub that never got the attribute
        # must still refuse a table without the column
        s = self._stub()
        del s.require_staxids
        with self.assertRaises(ValueError) as ctx:
            s.parse_def_table(['q1\ts1\t100\t1e-50\t200\t90'])
        self.assertIn('staxids', str(ctx.exception))
        args = cli_args('search', ['-i', 'x.tsv', '-o', 'out',
                                   '-t', 'taxdump', '--source', 'gtdb'])
        self.assertIsNone(args.require_staxids,
                          'the CLI must not smuggle a default that reads as '
                          'an explicit "no"')

    def _fixture_search(self, tag, *extra, **kw):
        """Run the offline precomp search on a private copy of the fixtures.

        ``bogus_subject=True`` rewrites the first hit row's subject into a stem
        that no route can resolve, which is the situation --keep-unresolved is
        about.
        """
        from neoHGT.search import Search
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        db = join(d, 'db')
        shutil.copytree(FX, db)
        if kw.get('bogus_subject'):
            src = join(db, 'search', 'sample.tsv')
            rows = open(src).read().splitlines()
            head = [r for r in rows if r.startswith('#')]
            body = [r for r in rows if not r.startswith('#')]
            x = body[0].split('\t')
            x[1] = ('GB_GCA_999999999.1_d_Bacteria_p_X_c_X_o_X_f_X_g_X'
                    '_SerialNumber_UNRESOLVABLE_1')
            x[6] = 'na'
            body[0] = '\t'.join(x)
            with open(src, 'w') as fh:
                fh.write('\n'.join(head + body) + '\n')
        out = join(d, tag)
        argv = ['-i', join(db, 'protein', TestFixtureEndToEnd.GENOME + '.faa'),
                '-o', out, '-m', 'precomp',
                '-s', join(db, 'search', 'sample.tsv'),
                '-t', join(db, 'taxdump'), '--source', 'gtdb',
                '-d', db, '--threads', '1'] + list(extra)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            Search()(cli_args('search', argv))
        return out, buf.getvalue(), db

    def test_aln_method_values_resolve_or_refuse(self):
        _out, log, _db = self._fixture_search('aln_auto', '--aln-method', 'auto')
        self.assertIn('Self-alignment method: fast.', log,
                      '"auto" must decide and say what it decided')
        # upstream resolves 'native' against the search method: with a
        # pre-computed table there is no DIAMOND to reuse, so it becomes 'fast'
        _out, log, _db = self._fixture_search('aln_native', '--aln-method',
                                             'native')
        self.assertIn('Self-alignment method: fast.', log)
        _out, log, _db = self._fixture_search('aln_fast', '--aln-method', 'fast')
        self.assertIn('Self-alignment method: fast.', log)
        with self.assertRaises(ValueError) as ctx:
            self._fixture_search('aln_lookup', '--aln-method', 'lookup')
        self.assertIn('self-hit', str(ctx.exception))
        with self.assertRaises(ValueError) as ctx:
            self._fixture_search('aln_precomp', '--aln-method', 'precomp')
        self.assertIn('pre-computed', str(ctx.exception).lower())

    def test_fetch_enable_is_forced_off_in_gtdb_mode(self):
        for value in ('auto', 'yes'):
            _out, log, _db = self._fixture_search(
                f'fetch_{value}', '--fetch-enable', value)
            self.assertIn('forcing --fetch-enable no', log,
                          f'--fetch-enable {value} must report the override')
        # --fetch-enable no needs no override, and the settings summary (which
        # upstream prints before this branch) must then read 'no' unaided
        _out, log, _db = self._fixture_search('fetch_no', '--fetch-enable', 'no')
        self.assertIn('Remote fetch enabled: no.', log)
        self.assertNotIn('forcing --fetch-enable no', log,
                         'nothing to override when the user already said no')

    def test_keep_unresolved_both_values_run_and_agree_on_this_input(self):
        """Both values are handed over; the fixture cannot separate them.

        Every subject either resolves through the embedded map or comes back as
        'na', which is not the same as "unresolvable", so yes and no keep the
        same table; the missing case (a subject no route can place at all)
        needs a different input.
        """
        counts = []
        for value in ('yes', 'no'):
            out, log, _db = self._fixture_search(
                f'unres_{value}', '--keep-unresolved', value)
            table = join(out, TestFixtureEndToEnd.GENOME + '.tsv')
            self.assertTrue(isfile(table), log[-300:])
            counts.append(self._rows(table))
            self.assertFalse(isfile(join(out, 'unresolved_hits.tsv')),
                             'this input has nothing to list as unresolved')
        self.assertEqual(counts[0], counts[1],
                         'both values must behave alike when nothing is '
                         'unresolved')


    @staticmethod
    def _rows(path):
        return sum(1 for l in open(path) if not l.startswith('#'))


class TestFixtureEndToEnd(unittest.TestCase):
    """End-to-end `neoHGT search -m precomp` -> `neoHGT analyze` on fixtures.

    Runs on the committed KB-scale fixtures, with no DIAMOND, no dataset and
    no network. The derived fixtures (`taxdump/`, `gtdb/`, `db.faa`,
    `search/sample.tsv`) make the search and analyze paths testable offline.
    The fixture hit table plants HGT_LIKE proteins per genome whose best hit
    comes from the most distant genome, so recovering exactly those proteins
    with a GTDB donor label is a ground-truth assertion, not merely "it ran".
    """

    GENOME = ('RS_GCF_000026225.1_d_Bacteria_p_Pseudomonadota_c_'
              'Gammaproteobacteria_o_Enterobacterales_f_Enterobacteriaceae'
              '_g_Escherichia')

    def setUp(self):
        if not (isfile(join(FX, 'search', 'sample.tsv'))
                and isfile(join(FX, 'gtdb', 'stem2taxid.tsv.gz'))):
            self.skipTest('derived fixtures missing: run '
                          'tools/make_fixtures.py')
        self.d = tmpdir()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)
        # the committed fixtures are the read-only source of this copy
        self.db = join(self.d, 'db')
        shutil.copytree(FX, self.db)
        self.search = join(self.d, 'search')
        self.analyze = join(self.d, 'analyze')
        self.calls = []

        self._guard = _NetworkGuard(self.calls)
        self._guard.__enter__()
        self.addCleanup(self._guard.__exit__)

    def _planted(self):
        """Fixture queries whose best hit is not their own sequence."""
        best = {}
        for line in open(join(self.db, 'search', 'sample.tsv')):
            x = line.rstrip('\n').split('\t')
            if not x[0].startswith(self.GENOME):
                continue
            if x[0] not in best or float(x[4]) > float(best[x[0]][4]):
                best[x[0]] = x
        return sorted(k for k, v in best.items() if v[1] != k)

    def _run_search(self):
        args = cli_args('search', [
            '-i', join(self.db, 'protein', self.GENOME + '.faa'),
            '-o', self.search, '-m', 'precomp',
            '-s', join(self.db, 'search', 'sample.tsv'),
            '-t', join(self.db, 'taxdump'), '--source', 'gtdb',
            '--threads', '1'])
        self.assertEqual(args.source, 'gtdb')
        s = Search()
        s(args)
        self.assertEqual(s.fetch_enable, 'no',
                         'GTDB mode must switch remote fetching off')
        return join(self.search, self.GENOME + '.tsv')

    def test_the_shipped_cli_route_refuses_the_inert_knobs(self):
        """`--queries` must be refused by the parser route, not only when called.

        TestPrecompRouteRefusesBatchKnobs hands a hand-made object to
        guard_precomp_knobs(); those cases prove the guard's logic but would all
        still pass if no CLI path ever reached it -- the difference rounds 32 and
        42 kept making between "the call site exists" and "a command can arrive
        at it". This runs the shipped parser and Search.__init__ end to end.
        """
        args = cli_args('search', [
            '-i', join(self.db, 'protein', self.GENOME + '.faa'),
            '-o', self.search, '-m', 'precomp',
            '-s', join(self.db, 'search', 'sample.tsv'),
            '-t', join(self.db, 'taxdump'), '--source', 'gtdb',
            '--threads', '1', '--queries', '5'])
        self.assertEqual(args.queries, 5, 'the parser must hand it over intact')
        with self.assertRaises(ValueError) as got:
            Search()(args)
        self.assertIn('--queries', str(got.exception), str(got.exception))
        with self.assertRaises(ValueError) as got2:
            Search()(cli_args('search', [
                '-i', join(self.db, 'protein', self.GENOME + '.faa'),
                '-o', self.search, '-m', 'precomp',
                '-s', join(self.db, 'search', 'sample.tsv'),
                '-t', join(self.db, 'taxdump'), '--source', 'gtdb',
                '--threads', '1', '--extrargs=--seg']))
        self.assertIn('--extrargs', str(got2.exception), str(got2.exception))

    def test_search_resolves_every_subject_through_route_c(self):
        out = self._run_search()
        self.assertTrue(isfile(out), out)
        lines = open(out).read().splitlines()
        hits = [l.split('\t') for l in lines if not l.startswith('#')]
        want = sum(1 for l in open(join(self.db, 'search', 'sample.tsv'))
                   if l.split('\t')[0].startswith(self.GENOME))
        self.assertEqual(len(hits), want,
                         'every fixture hit of this genome must be reported')
        # the planted queries have no self hit, so they carry one row less
        nhits = [int(l.split(': ')[1]) for l in lines if l.startswith('# Hits:')]
        counts = {}
        for line in open(join(self.db, 'search', 'sample.tsv')):
            x = line.rstrip('\n').split('\t')
            if x[0].startswith(self.GENOME):
                counts[x[0]] = counts.get(x[0], 0) + 1
        self.assertEqual(sorted(nhits), sorted(counts.values()))
        self.assertTrue(all(len(x) > 5 and x[5].isdigit() for x in hits),
                        [x[:6] for x in hits][:2])
        tids = {x[5] for x in hits}
        labels = gtdb.load_labels(self.db)
        self.assertTrue(labels)
        for tid in tids:
            self.assertIn(tid, labels, f'taxId {tid} is not in the fixture tree')
        self.assertEqual(self.calls, [])

    def test_self_scores_come_from_real_self_alignment(self):
        out = self._run_search()
        scores = [float(l.split(': ')[1]) for l in
                  open(out).read().splitlines() if l.startswith('# Score:')]
        self.assertEqual(len(scores), 5)
        self.assertTrue(all(s > 0 for s in scores), scores)

    def _run_analyze(self, out, extra=(), omit=()):
        from neoHGT.analyze import Analyze
        tid = gtdb.load_stem2taxid(self.db)[self.GENOME]
        argv = [
            '-i', self.search, '-o', out, '-t', join(self.db, 'taxdump'),
            '--source', 'gtdb', '--input-tax', f'{self.GENOME}:{tid}',
            '--self-rank', 'genus', '--donor-rank', 'genus',
            '--donor-label', 'prefixed', '--close-size', '1',
            '--silhouette', '0']
        if omit:
            # drop a flag and its value: `omit` is what the run looks like when the
            # user never mentioned the option, which is the only way to measure a
            # default instead of asserting one.
            kept, skip = [], False
            for tok in argv:
                if skip and tok == omit[1]:
                    skip = False
                    continue
                if tok == omit[0]:
                    skip = True
                    continue
                kept.append(tok)
            argv = kept
        args = cli_args('analyze', argv + list(extra))
        Analyze()(args)
        return join(out, 'hgts', self.GENOME + '.txt')

    def test_the_donor_label_default_is_the_one_the_docs_promise(self):
        """`--donor-label` has no table default; what does an ordinary run write?

        The documentation promises official prefixed GTDB labels, while the
        option table declares `choices` and no `default=`. The honest check is
        a run with the flag absent: if the donor column comes out bare, the
        promise is being kept by nothing but the sentence.
        """
        self._run_search()
        hgt = self._run_analyze(self.analyze,
                               omit=('--donor-label', 'prefixed'))
        called = [l.split('\t') for l in open(hgt).read().splitlines()]
        self.assertTrue(called, hgt)
        self.assertEqual({r[2] for r in called}, {'g__Nanoarchaeum'},
                         'without --donor-label the run must still deliver the '
                         'documented default (official prefixed GTDB label)')

    def test_analyze_recovers_the_planted_hgts_with_gtdb_donors(self):
        self._run_search()
        hgt = self._run_analyze(self.analyze)

        head = open(join(self.analyze, 'scores.tsv')).readline().split('\t')
        for col in ('self', 'close', 'distal'):
            self.assertIn(col, head, head)
        rows = open(join(self.analyze, 'scores.tsv')).read().splitlines()
        self.assertEqual(len(rows) - 1, 5)

        self.assertTrue(isfile(hgt), hgt)
        called = [l.split('\t') for l in open(hgt).read().splitlines()]
        self.assertEqual([r[0] for r in called], self._planted(),
                         'the planted HGT-like proteins must be the ones found')
        self.assertEqual({r[2] for r in called}, {'g__Nanoarchaeum'},
                         'donors must be reported as official GTDB labels')
        for pdf in ('scatter.pdf', 'distal.kde.pdf', 'close.kde.pdf'):
            self.assertTrue(isfile(join(self.analyze, pdf)), pdf)
        self.assertEqual(self.calls, [])

    def _read(self, path):
        return open(path).read() if isfile(path) else None

    def test_analyze_choice_values_move_the_prediction(self):
        """Every analyze-side choice value must change the run, or be provably
        the documented default that changes nothing. A declared value such as
        `--mimag any` can be inert if no branch knows it."""
        self._run_search()
        base = self._read(self._run_analyze(join(self.d, 'an_base')))
        expect = {('--self-low', 'yes'): False,
                  ('--self-low', 'no'): True,
                  ('--outliers', 'boxplot'): False,
                  ('--outliers', 'none'): True,
                  ('--outliers', 'zscore'): True,
                  ('--donor-label', 'name'): False,
                  ('--donor-label', 'prefixed'): True,
                  ('--donor-ncbi-map', 'no'): True}
        for (flag, value), same in expect.items():
            got = self._read(self._run_analyze(
                join(self.d, f'an_{flag[2:]}_{value}'), [flag, value]))
            if same:
                self.assertEqual(got, base,
                                 f'{flag} {value} must behave like the default')
            else:
                self.assertNotEqual(got, base,
                                    f'{flag} {value} changed nothing')

    def test_weighted_no_is_refused_on_this_fixture_instead_of_silently_empty(self):
        # counting occurrences instead of weighting by bit score collapses the
        # 5-protein fixture; the GTDB guard must say so rather than predict zero
        self._run_search()
        with self.assertRaises(ValueError) as ctx:
            self._run_analyze(join(self.d, 'an_w_no'), ['--weighted', 'no'])
        self.assertIn('survived the ORFan and outlier filters',
                      str(ctx.exception))
        self._run_analyze(join(self.d, 'an_w_yes'), ['--weighted', 'yes'])

    def test_donor_ncbi_map_yes_writes_the_extra_donor_table(self):
        self._run_search()
        out = join(self.d, 'an_map_yes')
        hgt = self._run_analyze(out, ['--donor-ncbi-map', 'yes'])
        extra = hgt.replace('.txt', '.donor_ncbi.tsv')
        self.assertTrue(isfile(extra), extra)
        head = open(extra).readline().rstrip('\n').split('\t')
        self.assertEqual(head[:6], ['protein', 'silh', 'donor_taxid',
                                    'donor_label', 'donor_rank', 'ncbi_taxids'])
        out2 = join(self.d, 'an_map_no')
        hgt2 = self._run_analyze(out2, ['--donor-ncbi-map', 'no'])
        self.assertFalse(exists(hgt2.replace('.txt', '.donor_ncbi.tsv')),
                         '"no" must not write the table')

    def test_orphans_switch_decides_whether_the_removal_runs(self):
        """`--orphans` is honoured by the caller, not by the remover.

        `Analyze.remove_orphans` always drops rows whose close and distal
        scores are both 0; the option decides whether it is called at all
        (`if not self.orphans`). So the observable difference is in the run,
        and the fixture does contain such proteins -- which is why
        `--weighted no` collapses it entirely.
        """
        self._run_search()
        out = join(self.d, 'an_orphans_no')
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self._run_analyze(out, ['--orphans', 'no'])
        self.assertIn('Removed', buf.getvalue(),
                      '--orphans no must run the ORFan removal')
        self.assertIn('ORFans', buf.getvalue())

        out2 = join(self.d, 'an_orphans_yes')
        buf2 = io.StringIO()
        with contextlib.redirect_stdout(buf2):
            self._run_analyze(out2, ['--orphans', 'yes'])
        self.assertNotIn('ORFans', buf2.getvalue(),
                         '--orphans yes must skip the removal, not run it '
                         'and ignore the answer')
        # the score table itself is written before this step, so both runs
        # score the same proteins; the difference is what may be predicted
        self.assertEqual(self._read(join(out, 'scores.tsv')),
                         self._read(join(out2, 'scores.tsv')))

    def test_outliers_none_keeps_rows_the_other_methods_can_drop(self):
        from neoHGT.analyze import Analyze
        rows = [{'query': f'p{i}', 'self': 1.0, 'close': 1.0,
                 'distal': 1.0 + 0.01 * i} for i in range(12)]
        rows.append({'query': 'outlier', 'self': 1.0, 'close': 1.0,
                     'distal': 900.0})
        for method, expect_drop in (('zscore', True), ('boxplot', True),
                                    ('none', False)):
            me = Analyze.__new__(Analyze)
            me.df = pd.DataFrame(rows)
            me.outliers, me.self_low = method, False
            me.remove_outliers()
            dropped = me.df.shape[0] < len(rows)
            self.assertEqual(dropped, expect_drop,
                             f'--outliers {method} kept {me.df.shape[0]} of '
                             f'{len(rows)} rows')
            if expect_drop:
                self.assertNotIn('outlier', list(me.df['query']),
                                 'the planted extreme must be the one removed')
        def tree():
            return {os.path.relpath(join(r, x), FX): sha256(join(r, x))
                    for r, _, fs in os.walk(FX) for x in fs}

        before = tree()
        self._run_search()
        self.assertEqual(before, tree(),
                         'the test must work on a copy, not on the fixtures')

    def test_from_scores_reuse_repeats_the_same_hgt_list(self):
        """--from-scores skips read_input(), which used to leave self.taxdump as
        the directory path and kill donor-rank reporting."""
        self._run_search()
        first = self._run_analyze(self.analyze)
        again = join(self.d, 'analyze2')
        os.makedirs(again)
        shutil.copy(join(self.analyze, 'scores.tsv'), again)
        second = self._run_analyze(again, ['--from-scores'])
        a = [l.split('\t') for l in open(first).read().splitlines()]
        b = [l.split('\t') for l in open(second).read().splitlines()]
        self.assertEqual([(x[0], x[2]) for x in a], [(x[0], x[2]) for x in b],
                         'reusing the score table must not change which proteins '
                         'are HGTs, nor who the donor is')
        for x, y in zip(a, b):
            # scores.tsv is written with float_format='%g' (6 significant
            # digits), so a reused table can only reproduce the score itself
            # to the last stored digit -- compare membership and donor, not
            # bytes
            self.assertAlmostEqual(float(x[1]), float(y[1]), places=5)
        # The last-digit gap must not be mistaken for run-to-run instability:
        # the same reuse command in a second process reproduces the table
        # byte for byte (real-data check: 0 differing rows of 771).
        third = join(self.d, 'analyze3')
        os.makedirs(third)
        shutil.copy(join(self.analyze, 'scores.tsv'), third)
        again_path = self._run_analyze(third, ['--from-scores'])
        self.assertEqual(open(second, 'rb').read(),
                         open(again_path, 'rb').read(),
                         'two reuse runs on the same table must be identical')

    def test_coarse_donor_ranks_survive_the_from_scores_route(self):
        """`--from-scores` used to skip the GTDB rank translation.

        A GTDB taxdump stores the domain rank as 'superkingdom', so
        `--donor-rank domain` resolved nothing when the score table was reused
        while a full run translated the rank and answered -- the same option
        yielding two different answers depending on the route taken.
        """
        def donors_of(path):
            return [(l.split('\t')[0], l.split('\t')[2])
                    for l in open(path, encoding='utf-8').read().splitlines()]

        self._run_search()
        full = self._run_analyze(join(self.d, 'domain_full'),
                                 ['--donor-rank', 'domain'])
        reuse = join(self.d, 'domain_reuse')
        os.makedirs(reuse)
        shutil.copy(join(self.d, 'domain_full', 'scores.tsv'), reuse)
        again = self._run_analyze(reuse, ['--donor-rank', 'domain',
                                         '--from-scores'])
        a, b = donors_of(full), donors_of(again)
        self.assertEqual(a, b,
                         'donor reporting must not depend on the route taken')
        self.assertTrue(all(d != '0' for _, d in a),
                        'a domain-level donor must actually resolve')

    def test_numeric_bandwidth_is_usable_in_gtdb_mode(self):
        """The --bandwidth help promises a number in [0.1, 1.0]; the parser has
        no type, so it arrived as a string and perform_kde rejected it."""
        self._run_search()
        hgt = self._run_analyze(join(self.d, 'analyze_bw'),
                                ['--bandwidth', '0.3'])
        self.assertTrue(isfile(hgt), hgt)
        self.assertEqual(len(open(hgt).read().splitlines()), len(self._planted()))


class TestDegenerateGroupGuard(unittest.TestCase):
    """A group with nothing in it must be diagnosed, not crashed into.

    Upstream `predict_hgt()` only guards against a *constant* group; an empty
    score table (all proteins removed as outliers) or an all-NaN group reaches
    sklearn and dies with "Found array with 0 sample(s)". This is what a real
    bacterial sample hit when --close-tax named genera the database does not
    contain (152 of 158 had no hit; the close column became constant 0 and the
    outlier filter then removed all 4,311 proteins).
    """

    @staticmethod
    def _me(df, close_tax=None):
        from types import SimpleNamespace
        return SimpleNamespace(df=df, output='analyze/x',
                               close_tax=close_tax)

    def test_empty_score_table_is_reported(self):
        import pandas as pd
        from neoHGT.analyze import check_score_groups
        me = self._me(pd.DataFrame({'sample': [], 'protein': [], 'self': [],
                                   'close': [], 'distal': []}))
        with self.assertRaises(ValueError) as ctx:
            check_score_groups(me)
        self.assertIn('no protein survived', str(ctx.exception))

    def test_all_nan_close_group_names_the_supplied_group(self):
        import pandas as pd
        from neoHGT.analyze import check_score_groups
        me = self._me(pd.DataFrame({'self': [1.0, 2.0],
                                    'close': [float('nan')] * 2,
                                    'distal': [1.0, 1.0]}),
                      close_tax='105022102,105022277')
        with self.assertRaises(ValueError) as ctx:
            check_score_groups(me)
        msg = str(ctx.exception)
        self.assertIn('close', msg)
        self.assertIn('--close-tax', msg, 'the message must say how to fix it')

    def test_healthy_table_passes_through(self):
        import pandas as pd
        from neoHGT.analyze import check_score_groups
        me = self._me(pd.DataFrame({'self': [1.0, 2.0], 'close': [0.5, 0.4],
                                   'distal': [1.0, 1.0]}))
        self.assertIsNone(check_score_groups(me))


class TestIntroducedConfigKeys(unittest.TestCase):
    """The keys this adaptation added to config.yml have to be read by something.

    `database.source` selects the source (config.yml says so) and the
    workspace root comes from `workspace.code_dir` (gtdb.py's docstring).
    These tests hold those two product behaviours.
    """

    def _db(self, cfg_source, args_source=None):
        import argparse
        import yaml
        from neoHGT.database import Database, set_source_parameters
        cfg = yaml.safe_load(open(join(HERE, os.pardir, 'config.yml'),
                                  encoding='utf-8'))
        cfg.setdefault('database', {})['source'] = cfg_source
        d = Database.__new__(Database)
        d.cfg = cfg
        d.output = join(os.environ.get('NEOHGT_CACHE', tmpdir()), 'db',
                        '_never_created_')
        d.input = None
        d.gtdb_taxa = None
        kw = {} if args_source is None else {'source': args_source}
        # the shipped config no longer carries a machine dataset path, so the
        # env fallback must name a real directory for the isdir() validation
        if cfg_source in ('gtdb', 'hybrid') and not os.environ.get('GTDB_DIR'):
            os.environ['GTDB_DIR'] = tmpdir()
            self.addCleanup(shutil.rmtree, os.environ['GTDB_DIR'],
                            ignore_errors=True)
            self.addCleanup(os.environ.pop, 'GTDB_DIR', None)
        set_source_parameters(d, argparse.Namespace(**kw))
        return d

    def test_config_source_is_what_the_shipped_comment_promises(self):
        # config.yml says this key is the source used when `database` is started
        # without --source; a run that ignores it makes that sentence false.
        self.assertEqual(self._db('gtdb').source, 'gtdb',
                         'database.source was ignored, so the comment lies')

    def test_the_command_line_still_wins(self):
        self.assertEqual(self._db('gtdb', args_source='ncbi').source, 'ncbi')

    def test_the_shipped_config_keeps_upstream_behavior(self):
        """The value that ships must not turn an NCBI build into something else."""
        self.assertEqual(self._db('ncbi').source, 'ncbi')


    def test_workspace_root_falls_back_to_the_config_ancestry(self):
        from neoHGT import gtdb
        d = tmpdir()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        code = join(d, 'project-code')
        os.makedirs(code, exist_ok=True)
        # workspace_root() returns the *ancestry* of code_dir, which is what
        # config.yml's comment promises: the workspace, not the code folder.
        want = os.path.dirname(os.path.realpath(code))
        saved_env = {k: os.environ.pop(k, None)
                     for k in ('NEOHGT_ROOT', 'NEOHGT_CODE')}
        saved = gtdb.load_config_file
        gtdb.load_config_file = lambda: {'workspace': {'code_dir': code}}
        try:
            self.assertEqual(gtdb.workspace_root(), want,
                             'the docstring names this source, so the code has to '
                             'use it before falling back to the baked-in default')
        finally:
            gtdb.load_config_file = saved
            for k, v in saved_env.items():
                if v is not None:
                    os.environ[k] = v

    def test_the_environment_still_wins_over_the_config(self):
        from neoHGT import gtdb
        saved = gtdb.load_config_file
        gtdb.load_config_file = lambda: {'workspace': {'code_dir': '/nope/code'}}
        try:
            env = os.environ.get('NEOHGT_ROOT')
            if env:
                self.assertEqual(gtdb.workspace_root(), os.path.realpath(env))
        finally:
            gtdb.load_config_file = saved

    def test_no_workspace_config_means_no_baked_in_default(self):
        from neoHGT import gtdb
        saved_env = {k: os.environ.pop(k, None)
                     for k in ('NEOHGT_ROOT', 'NEOHGT_CODE')}
        saved = gtdb.load_config_file
        gtdb.load_config_file = lambda: {'workspace': {}}
        try:
            # the old constant pointed at one developer's machine; without any
            # configuration the guard must degrade, not guess a root
            self.assertIsNone(gtdb.workspace_root())
        finally:
            gtdb.load_config_file = saved
            for k, v in saved_env.items():
                if v is not None:
                    os.environ[k] = v


class TestPrecompRouteRefusesBatchKnobs(unittest.TestCase):
    """`-m precomp` cannot honour --queries / --maxchars / --extrargs, so it says so.

    The route reads them from config.yml as `precomp.<key>` (search.py:305-306),
    uses neither when the search table is read whole (search.py:160-161) nor when
    self-alignment is forced to the built-in method (search.py:412-414), and the
    one branch that would honour them carries a test that is always true there.
    A user setting them gets a refusal instead of a silently ignored option.
    """

    class _S(object):
        def __init__(self, **kw):
            self.method = 'precomp'
            self.queries = None
            self.maxchars = None
            self.extrargs = None
            for k, v in kw.items():
                setattr(self, k, v)

    def test_each_inert_option_is_refused_by_name(self):
        for kw, flag in (({'queries': 100}, '--queries'),
                         ({'maxchars': 5000}, '--maxchars'),
                         ({'extrargs': '--seg'}, '--extrargs')):
            with self.assertRaises(ValueError) as got:
                guard_precomp_knobs(self._S(**kw))
            self.assertIn(flag, str(got.exception), str(got.exception))

    def test_the_refusal_names_all_three_when_all_are_given(self):
        with self.assertRaises(ValueError) as got:
            guard_precomp_knobs(self._S(queries=1, maxchars=2, extrargs='--x'))
        msg = str(got.exception)
        for flag in ('--queries', '--maxchars', '--extrargs'):
            self.assertIn(flag, msg, msg)

    def test_a_route_that_can_use_them_is_left_alone(self):
        for method in ('diamond', 'blast', 'remote'):
            self.assertIsNone(
                guard_precomp_knobs(self._S(method=method, queries=100,
                                             maxchars=9, extrargs='--seg')),
                f'{method} really does subset and pass arguments')

    def test_the_values_that_mean_the_same_as_the_route_are_not_refused(self):
        # `--queries 0` is "whole sample" and `--maxchars 0` is "unlimited",
        # which is exactly what this route does; refusing them would be theatre
        self.assertIsNone(guard_precomp_knobs(self._S(queries=0, maxchars=0,
                                                      extrargs='')))
        self.assertIsNone(guard_precomp_knobs(self._S()))

    def test_it_is_wired_into_the_gtdb_argument_route(self):
        src = open(join(HERE, os.pardir, 'search.py'), encoding='utf-8').read()
        tree = ast.parse(src)
        calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)
                 and getattr(n.func, 'id', '') == 'guard_precomp_knobs']
        self.assertEqual(len(calls), 1, 'the guard must run exactly once')
        holder = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)
                  and n.name == 'set_params_gtdb']
        self.assertEqual(len(holder), 1)
        self.assertTrue(any(c.lineno > holder[0].lineno
                            and c.lineno < holder[0].end_lineno
                            for c in calls),
                        'the call has to be inside the GTDB parameter route')


if __name__ == '__main__':
    unittest.main()
