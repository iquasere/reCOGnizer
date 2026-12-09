"""Local unit/contract tests; synthetic indexes are NOT biological integration tests."""
import importlib.util
import io
import json
import os
import subprocess
import sys
import tarfile
import tempfile
import types
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'src'))
import bundle
import manage
import run_recognizer


def fixture(root, aliases=False):
    root.mkdir(exist_ok=True)
    (root / 'dbs').mkdir()
    for name in bundle.METADATA:
        (root / name).write_text('fixture\n')
    for prefix in bundle.FAMILIES.values():
        name = prefix + '.00' if aliases else prefix
        for extension in ('rps', 'loo', 'aux', 'freq', 'phr', 'pin', 'psq'):
            (root / 'dbs' / f'{name}.{extension}').write_text('index-fixture\n')
        if aliases:
            (root / 'dbs' / f'{prefix}.pal').write_text(f'TITLE example\nDBLIST "{name}"\n')
    manifest = {'schema': bundle.SCHEMA, 'id': 'test-1', 'name': 'Test bundle',
                'recognizer_version': '1.12.2', 'databases': bundle.FAMILIES,
                'files': {p.relative_to(root).as_posix(): {'size': p.stat().st_size, 'sha256': bundle.sha256(p)}
                          for p in root.rglob('*') if p.is_file()}}
    (root / 'manifest.json').write_text(json.dumps(manifest))
    return manifest


class BundleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def test_all_families_and_alias_volumes(self):
        fixture(self.root / 'bundle', aliases=True)
        self.assertEqual(bundle.validate(self.root / 'bundle', hashes=True)['id'], 'test-1')

    def test_same_size_corruption_detected(self):
        fixture(self.root / 'bundle')
        file = self.root / 'bundle/dbs/Cog.rps'
        file.write_bytes(b'X' * file.stat().st_size)
        with self.assertRaisesRegex(ValueError, 'Checksum'):
            bundle.validate(self.root / 'bundle', hashes=True)

    def test_missing_unselected_family_rejected(self):
        fixture(self.root / 'bundle')
        (self.root / 'bundle/dbs/Tigr.rps').unlink()
        with self.assertRaises(ValueError):
            bundle.validate(self.root / 'bundle')

    def test_alias_escape_and_cycles_rejected(self):
        prefix = self.root / 'Cog'
        for alias in ('DBLIST ../other', 'DBLIST /cvmfs/other', 'DBLIST Cog'):
            Path(str(prefix) + '.pal').write_text(alias)
            with self.assertRaises(ValueError):
                bundle.database_files(prefix)

    def test_archive_traversal_and_links_rejected(self):
        for i, (name, kind) in enumerate((('../escape', tarfile.REGTYPE), ('link', tarfile.SYMTYPE))):
            archive = self.root / f'bad{i}.tar'
            with tarfile.open(archive, 'w') as tar:
                member = tarfile.TarInfo(name)
                member.type = kind
                member.linkname = '/etc/passwd' if kind == tarfile.SYMTYPE else ''
                tar.addfile(member, io.BytesIO())
            with self.assertRaises(ValueError):
                bundle.safe_extract(archive, self.root / f'out{i}')
        self.assertFalse((self.root / 'escape').exists())

    def test_install_checks_hash_and_extracts(self):
        fixture(self.root / 'bundle')
        archive = self.root / 'bundle.tar.gz'
        with tarfile.open(archive, 'w:gz') as tar:
            for path in (self.root / 'bundle').rglob('*'):
                if path.is_file():
                    tar.add(path, arcname=path.relative_to(self.root / 'bundle').as_posix())
        with self.assertRaisesRegex(ValueError, 'checksum mismatch'):
            manage.install(str(archive), '0' * 64, self.root / 'wrong')
        with patch('bundle.subprocess.run') as probe:
            manifest, path = manage.install(str(archive), bundle.sha256(archive), self.root / 'extra')
        self.assertEqual(probe.call_count, 7)
        self.assertEqual(path, 'bundle')
        self.assertEqual(manifest['id'], 'test-1')
        self.assertTrue((self.root / 'extra/bundle/dbs/Cog.rps').is_file())

    def test_register_does_not_copy_or_mutate(self):
        fixture(self.root / 'bundle')
        before = {p.name: bundle.sha256(p) for p in (self.root / 'bundle').iterdir() if p.is_file()}
        settings = self.root / 'settings.json'
        settings.write_text(json.dumps({'bundle_path': str(self.root / 'bundle')}))
        output = self.root / 'output.json'
        with patch.object(sys, 'argv', ['manage', '--mode', 'register', '--settings', str(settings),
                                       '--output', str(output), '--extra', str(self.root / 'extra')]), patch('bundle.subprocess.run'):
            manage.main()
        row = json.loads(output.read_text())['data_tables']['recognizer_resources'][0]
        self.assertEqual(row['path'], str(self.root / 'bundle'))
        self.assertFalse((self.root / 'extra').exists())
        after = {p.name: bundle.sha256(p) for p in (self.root / 'bundle').iterdir() if p.is_file()}
        self.assertEqual(before, after)

    def test_fasta_normalization_and_duplicate_rejection(self):
        source, target = self.root / 'input', self.root / 'output'
        source.write_text('>p1 description\nMAAA\n>p2\nMTTA\n')
        self.assertEqual(run_recognizer.stage_fasta(source, target), 2)
        self.assertEqual(target.read_text(), '>p1\nMAAA\n>p2\nMTTA\n')
        source.write_text('>p1 a\nMAAA\n>p1 b\nMTTA\n')
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            run_recognizer.stage_fasta(source, target)

    def test_xml_contract(self):
        for file in BASE.rglob('*.xml*'):
            ET.parse(file)
        tool = ET.parse(BASE / 'recognizer/recognizer.xml').getroot()
        self.assertIsNone(tool.find("inputs/param[@name='resources_directory']"))
        self.assertEqual(tool.find("inputs/param[@name='reference']/options").get('from_data_table'), 'recognizer_resources')
        config = ET.parse(BASE / 'data_manager_recognizer/data_manager_conf.xml').getroot()
        self.assertIsNotNone(config.find("data_manager[@id='data_manager_recognizer_install']//move"))
        self.assertIsNone(config.find("data_manager[@id='data_manager_recognizer_register']//move"))



if __name__ == "__main__":
    unittest.main()
