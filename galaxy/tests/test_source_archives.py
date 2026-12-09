"""Regression for NCBI SMART's repeated Smart.psq self-hardlink."""
import io
import tarfile
import tempfile
from pathlib import Path
import unittest
from test_recipe import bundle


class SourceArchiveTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)

    def archive(self, duplicate_type=tarfile.LNKTYPE, target='Smart.psq', first=True):
        path=self.root/'source.tar.gz'
        with tarfile.open(path,'w:gz') as tar:
            if first:
                file=tarfile.TarInfo('Smart.psq')
                file.size=7
                tar.addfile(file,io.BytesIO(b'content'))
            entry=tarfile.TarInfo('Smart.psq')
            entry.type=duplicate_type
            entry.linkname=target
            tar.addfile(entry)
        return path

    def test_upstream_self_hardlink_retains_original_content(self):
        bundle.safe_extract(self.archive(),self.root/'out',allow_redundant_hardlinks=True)
        self.assertEqual((self.root/'out/Smart.psq').read_bytes(),b'content')

    def test_bundle_installer_default_still_rejects_duplicate(self):
        with self.assertRaisesRegex(ValueError,'Duplicate archive member'):
            bundle.safe_extract(self.archive(),self.root/'out')

    def test_regular_duplicate_still_rejected(self):
        with self.assertRaisesRegex(ValueError,'Duplicate archive member'):
            bundle.safe_extract(self.archive(tarfile.REGTYPE),self.root/'out',allow_redundant_hardlinks=True)

    def test_symlink_duplicate_still_rejected(self):
        with self.assertRaisesRegex(ValueError,'Duplicate archive member'):
            bundle.safe_extract(self.archive(tarfile.SYMTYPE),self.root/'out',allow_redundant_hardlinks=True)

    def test_different_hardlink_target_rejected(self):
        with self.assertRaises(ValueError):
            bundle.safe_extract(self.archive(target='Other.psq'),self.root/'out',allow_redundant_hardlinks=True)

    def test_hardlink_without_previous_regular_file_rejected(self):
        with self.assertRaises(ValueError):
            bundle.safe_extract(self.archive(first=False),self.root/'out',allow_redundant_hardlinks=True)

    def test_unsafe_link_target_rejected(self):
        with self.assertRaisesRegex(ValueError,'Unsafe relative path'):
            bundle.safe_extract(self.archive(target='../Smart.psq'),self.root/'out',allow_redundant_hardlinks=True)

if __name__=='__main__':
    unittest.main()
