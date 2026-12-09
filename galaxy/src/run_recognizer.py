"""Stage safe job-local names and run the pinned offline adaptation."""
import argparse
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path
from bundle import FAMILIES, UPSTREAM, sha256, validate


def stage_fasta(source, target):
    seen = set()
    sequence = False
    identifier = None
    with open(source) as handle, open(target, 'w') as out:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if identifier is not None and not sequence:
                    raise ValueError(f'Empty sequence: {identifier}')
                fields = line[1:].split()
                if not fields:
                    raise ValueError('Empty FASTA identifier')
                identifier = fields[0]
                if identifier in seen:
                    raise ValueError(f'Duplicate FASTA identifier: {identifier}')
                seen.add(identifier)
                out.write('>' + identifier + '\n')
                sequence = False
            else:
                if identifier is None or any(c not in 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz*-' for c in line):
                    raise ValueError('Invalid protein FASTA sequence')
                out.write(line.upper() + '\n')
                sequence = True
    if not seen or not sequence:
        raise ValueError('FASTA is empty or ends with an empty sequence')
    return len(seen)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True)
    parser.add_argument('--resources-directory', required=True)
    parser.add_argument('--settings', required=True)
    parser.add_argument('--threads', type=int, required=True)
    parser.add_argument('--provenance', required=True)
    args = parser.parse_args()
    root = Path(args.resources_directory).absolute()
    manifest = validate(root)
    settings = json.loads(Path(args.settings).read_text())
    selected = settings['databases']
    if isinstance(selected, str):
        selected = selected.split(',')
    if not selected or any(db not in FAMILIES for db in selected):
        raise ValueError('Select at least one supported database')
    selected = [db for db in FAMILIES if db in selected]
    evalue = float(settings['evalue'])
    max_targets = int(settings['max_target_seqs'])
    if not math.isfinite(evalue) or evalue <= 0 or max_targets < 1 or args.threads < 1:
        raise ValueError('Invalid search parameters')
    count = stage_fasta(args.input, 'input.faa')
    threads = min(args.threads, count)
    # Upstream shell commands only receive these fixed relative paths.
    os.symlink(root, 'resources', target_is_directory=True)
    script = Path(__file__).with_name('recognizer_offline.py')
    command = [sys.executable, str(script), '-f', 'input.faa', '-o', 'results',
               '--resources-directory', 'resources', '--databases', ','.join(selected),
               '--threads', str(threads), '--evalue', str(evalue),
               '--max-target-seqs', str(max_targets), '--keep-spaces', '--offline']
    if not settings.get('output_sequences', True):
        command.append('--no-output-sequences')
    if settings.get('rpsbproc_columns', False):
        command.append('--output-rpsbproc-cols')
    subprocess.run(command, check=True)
    for required in ('reCOGnizer_results.tsv', 'reCOGnizer_results.xlsx'):
        if not (Path('results') / required).is_file():
            raise RuntimeError(f'Missing output: {required}')
    # Gather known optional files; never publish arbitrary job-directory files.
    for directory in ('reports', 'quantification', 'krona'):
        Path(directory).mkdir()
    for family in selected:
        source = Path('results') / f'{family}_report.tsv'
        if source.exists():
            shutil.copyfile(source, Path('reports') / source.name)
    for family in ('COG', 'KOG'):
        for extension, directory in (('tsv', 'quantification'), ('html', 'krona')):
            source = Path('results') / f'{family}_quantification.{extension}'
            if source.exists():
                shutil.copyfile(source, Path(directory) / source.name)
    versions = {}
    for executable in ('rpsblast', 'rpsbproc'):
        result = subprocess.run([executable, '-version'], capture_output=True, text=True)
        versions[executable] = (result.stdout + result.stderr).strip()
    provenance = {'bundle_id': manifest['id'], 'bundle_manifest_sha256': sha256(root / 'manifest.json'),
                  'upstream_commit': UPSTREAM, 'adapter_version': '1.13.0+galaxy0',
                  'databases': selected, 'evalue': evalue, 'max_target_seqs': max_targets,
                  'threads': threads, 'input_proteins': count, 'versions': versions,
                  'input_sha256': sha256(args.input), 'normalized_input_sha256': sha256('input.faa'),
                  'taxonomy_workflow': False}
    Path(args.provenance).write_text(json.dumps(provenance, indent=2) + '\n')


if __name__ == '__main__':
    main()
