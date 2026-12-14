"""Validate the offline SMP fixture reader and family selection."""
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest

from build_ci_bundle import prepare_fixture, read_model
from prepare_bundle import build_from_smps
from unittest.mock import patch


def smp(accession, identifier):
    return (f'PssmWithParameters ::= {{ pssm {{ numColumns 4, query seq {{ '
            f'id {{ general {{ db "CDD", tag id {identifier} }} }}, '
            f'descr {{ title "{accession}, fixture" }}, '
            'inst { seq-data ncbieaa "MAAA" } } } }').encode()


class CiBundleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.archive = self.root / 'cdd.tar.gz'
        self.names = ['cd00001', 'pfam00001', 'smart00002', 'KOG0001',
                      'COG0001', 'PRK00001', 'NF000031', 'TIGR00001']

    def make_archive(self, names=None):
        with tarfile.open(self.archive, 'w:gz') as tar:
            for i, name in enumerate(self.names if names is None else names, 1):
                data = smp(name, i)
                info = tarfile.TarInfo(f'resources_directory/{name}.smp')
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))

    def test_metadata_and_control_use_smp_ids(self):
        self.make_archive()
        work = self.root / 'fixture'
        prepare_fixture(self.archive, work)
        self.assertIn('5\tCOG0001\t', (work / 'metadata/cddid.tbl').read_text())
        self.assertIn('>ci_COG0001\nMAAA\n', (work / 'positive.fasta').read_text())
        self.assertTrue(json.loads((work / 'sources.json').read_text())['test_only'])

    def test_missing_family_is_rejected(self):
        self.make_archive(self.names[:-1])
        with self.assertRaisesRegex(ValueError, 'Missing SMP family: Tigr'):
            prepare_fixture(self.archive, self.root / 'fixture')

    def test_wrong_sequence_length_is_rejected(self):
        path = self.root / 'COG0001.smp'
        path.write_bytes(smp('COG0001', 1).replace(b'numColumns 4', b'numColumns 9'))
        with self.assertRaisesRegex(ValueError, 'length disagrees'):
            read_model(path)

    def test_pn_files_partition_families_and_include_nf_in_prk(self):
        self.make_archive()
        scratch = self.root / 'scratch'
        scratch.mkdir()
        with patch('prepare_bundle.subprocess.run') as run:
            build_from_smps(self.archive, self.root / 'dbs', scratch)
        self.assertEqual(run.call_count, 7)
        prk = (scratch / 'Prk.pn').read_text()
        self.assertIn('NF000031.smp', prk)
        self.assertIn('PRK00001.smp', prk)
        self.assertNotIn('COG0001.smp', prk)
        for call in run.call_args_list:
            self.assertEqual(call.args[0][0], 'makeprofiledb')
            self.assertTrue(call.kwargs['check'])


if __name__ == '__main__':
    unittest.main()
