"""Assemble the flat Tool Shed repositories from tagged 1.13.0 source."""
import ast
import difflib
import shutil
import hashlib
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
TOOL = BASE / 'recognizer'
DM = BASE / 'data_manager_recognizer'
REFERENCE = BASE / 'reference'
lock=json.loads((REFERENCE/'source.json').read_text())
for name, expected in lock['sha256'].items():
    if hashlib.sha256((REFERENCE/name).read_bytes()).hexdigest() != expected:
        raise RuntimeError(f'Tagged reference changed: {name}')
for path in (TOOL, DM / 'data_manager', BASE / 'scripts'):
    path.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(BASE / 'src/bundle.py', path / 'bundle.py')
shutil.copyfile(BASE / 'src/run_recognizer.py', TOOL / 'run_recognizer.py')
shutil.copyfile(BASE / 'src/manage.py', DM / 'data_manager/manage.py')
for name in ('prepare_bundle.py', 'fetch_sources.py'):
    shutil.copyfile(BASE / 'src' / name, BASE / 'scripts' / name)

patches = {
    'recognizer.py': [],
    'recognizer_lib/reports.py': [
        ('    if len(all_reports) == 0:\n        raise RuntimeError(f"reCOGnizer report is empty! Something likely went haywire!")\n',
         '    # No hits is a successful search; write the initialized empty table.\n'),
        ("run_command(f'ktImportText {tsv} -o {output}', print_command=print_command)",
         "run_command(f'ktImportText {tsv} -o {output} -s', print_command=print_command)"),
    ],
    'recognizer_lib/search.py': [
        ('def run_rpsbproc(asn_report, resources_directory, evalue, report_runtime=True):\n',
         "def run_rpsbproc(asn_report, resources_directory, evalue, report_runtime=True):\n    # KOG reports use BLAST directly; upstream reporting explicitly excludes KOG.\n    if os.path.basename(asn_report).startswith('KOG_'):\n        return\n"),
        (' 2>verbose.log',''),
    ],
}
diff = []
sources = [REFERENCE / 'recognizer.py', *sorted((REFERENCE / 'recognizer_lib').glob('*.py'))]
for source in sources:
    relative = source.relative_to(REFERENCE).as_posix()
    old = source.read_text(encoding='utf-8-sig')
    new = old
    for before, after in patches.get(relative, []):
        if before not in new:
            raise RuntimeError(f'Compatibility patch context changed: {relative}')
        new = new.replace(before,after)
    ast.parse(new)
    destination = TOOL / ('recognizer_offline.py' if relative == 'recognizer.py' else relative)
    destination.parent.mkdir(parents=True,exist_ok=True)
    destination.write_text(new,encoding='utf-8')
    diff.extend(difflib.unified_diff(old.splitlines(True),new.splitlines(True),
                                   fromfile='upstream/'+relative,tofile='galaxy/'+relative))
# Keep the resource catalog with the library even though --offline never downloads.
shutil.copyfile(REFERENCE/'recognizer_lib/resources.tsv',TOOL/'recognizer_lib/resources.tsv')
(BASE/'upstream-compatibility.patch').write_text(''.join(diff))
for path in (TOOL,DM,BASE):
    shutil.copyfile(REFERENCE/'LICENSE',path/'LICENSE')
print('Assembled flat 1.13.0 recipes.')
