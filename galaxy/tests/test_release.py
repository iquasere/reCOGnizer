"""Release-specific checks; no mock is presented as a real BLAST search."""
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
import tarfile
import xml.etree.ElementTree as ET
from unittest.mock import patch

from test_recipe import BASE, fixture
sys.path.insert(0,str(BASE/'recognizer'))
for name in ('tqdm','requests'):
    if importlib.util.find_spec(name) is None:
        module=types.ModuleType(name)
        module.tqdm=lambda iterable, **kw: iterable
        module.get=lambda *a, **k: (_ for _ in ()).throw(AssertionError('No network in unit tests'))
        sys.modules[name]=module
import pandas as pd
from recognizer_lib import common, reports, resources, search
import bundle
import run_recognizer

class ReleaseTests(unittest.TestCase):
    def test_integration_setup_is_disposable_and_sets_real_paths(self):
        spec=importlib.util.spec_from_file_location('setup_planemo_tests',BASE/'scripts/setup_planemo_tests.py')
        setup=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(setup)
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            fixture(root/'bundle')
            archive=root/'bundle.tar.gz'
            with tarfile.open(archive,'w:gz') as tar:
                for path in (root/'bundle').rglob('*'):
                    if path.is_file():
                        tar.add(path,arcname=path.relative_to(root/'bundle').as_posix())
            original=(BASE/'recognizer/recognizer.xml').read_bytes()
            with patch.object(sys,'argv',['setup','--bundle',str(root/'bundle'),
                '--archive',str(archive),'--output',str(root/'integration'),
                '--fasta',str(BASE/'tests/positive.fasta')]), patch('bundle.subprocess.run'):
                setup.main()
            self.assertEqual(original,(BASE/'recognizer/recognizer.xml').read_bytes())
            tool=ET.parse(root/'integration/recognizer/recognizer.xml').getroot()
            self.assertEqual(len(tool.findall('tests')),1)
            self.assertEqual(tool.find('tests/test/param[@name="reference"]').get('value'),'test-reference')
            dm=ET.parse(root/'integration/data_manager_recognizer/data_manager/install.xml').getroot()
            self.assertEqual(len(dm.findall('tests/test')),2)
            self.assertIn(str((root/'bundle').resolve()),(root/'integration/recognizer/test-data/recognizer_resources.loc').read_text())

    def test_exact_release(self):
        self.assertEqual(common.__version__,'1.13.0')

    def test_old_schema_bundle_remains_compatible(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture(Path(tmp)/'bundle')
            self.assertEqual(bundle.validate(Path(tmp)/'bundle')['recognizer_version'],'1.12.2')

    def test_no_hits_writes_successful_empty_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            reports.organize_results('unused',tmp,'unused',[],pd.DataFrame(),pd.DataFrame(),pd.DataFrame())
            self.assertEqual((Path(tmp)/'reCOGnizer_results.tsv').read_text(),'qseqid\tDB ID\n')
            self.assertTrue((Path(tmp)/'reCOGnizer_results.xlsx').is_file())

    def test_kog_skips_unsupported_rpsbproc(self):
        with patch.object(search,'run_pipe_command') as command:
            search.run_rpsbproc('results/asn/KOG_0_aligned.asn','resources',0.001)
            command.assert_not_called()
            search.run_rpsbproc('results/asn/COG_0_aligned.asn','resources',0.001)
            command.assert_called_once()
            self.assertNotIn('verbose.log',command.call_args.args[0])

    def test_missing_offline_resources_fail_without_download(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(resources,'download_resources') as download:
            with self.assertRaises(FileNotFoundError):
                resources.validate_annotation_resources(tmp,['COG'])
            download.assert_not_called()

    def test_krona_is_self_contained(self):
        with patch.object(reports,'run_command') as command:
            reports.create_krona_plot('input.tsv','output.html')
            self.assertIn(' -s',command.call_args.args[0])

    def test_wrapper_passes_offline_and_never_taxonomy(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            fixture(root/'bundle')
            (root/'source.faa').write_text('>q\nMAAA\n')
            settings=root/'settings.json'
            settings.write_text(json.dumps({'databases':['COG'],'evalue':0.001,'max_target_seqs':5}))
            def execute(command,**kwargs):
                if 'recognizer_offline.py' in ' '.join(map(str,command)):
                    self.assertIn('--offline',command)
                    self.assertNotIn('--tax-file',command)
                    self.assertNotIn('--test-run',command)
                    self.assertEqual(command[command.index('--threads')+1],'1')
                    Path('results').mkdir()
                    Path('results/reCOGnizer_results.tsv').write_text('qseqid\tDB ID\n')
                    Path('results/reCOGnizer_results.xlsx').touch()
                return types.SimpleNamespace(stdout='test version',stderr='')
            old=Path.cwd()
            try:
                os.chdir(root)
                with patch.object(sys,'argv',['wrapper','--input',str(root/'source.faa'),
                    '--resources-directory',str(root/'bundle'),'--settings',str(settings),
                    '--threads','4','--provenance',str(root/'provenance.json')]), \
                    patch.object(run_recognizer.subprocess,'run',side_effect=execute), \
                    patch.object(run_recognizer.os,'symlink'):
                    run_recognizer.main()
                data=json.loads((root/'provenance.json').read_text())
                self.assertFalse(data['taxonomy_workflow'])
                self.assertEqual(data['adapter_version'],'1.13.0+galaxy0')
            finally:
                os.chdir(old)

if __name__=='__main__':
    unittest.main()
