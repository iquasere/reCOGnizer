"""Run real searches against an administrator-prepared bundle. Not run on Windows."""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'scripts'))
from bundle import sha256, validate


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--bundle', type=Path, required=True)
    p.add_argument('--fasta', type=Path, required=True)
    p.add_argument('--work', type=Path, required=True)
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--require-hits', action='store_true', help='Use for a known positive-control FASTA')
    a = p.parse_args()
    if sys.platform != 'linux':
        raise RuntimeError('Run this integration test in the Linux deployment environment')
    bundle = a.bundle.resolve()
    manifest = validate(bundle, hashes=True, probe=True)
    # A nonroot test process should be unable to modify the reference mount.
    if os.access(bundle, os.W_OK) or any(os.access(bundle / name, os.W_OK) for name in manifest['files']):
        raise RuntimeError('Run as an unprivileged user with a read-only reference bundle/mount')
    a.work.mkdir(parents=True, exist_ok=False)
    settings = {'databases': list(manifest['databases']), 'evalue': 0.001,
                'max_target_seqs': 5, 'output_sequences': True, 'rpsbproc_columns': True}
    settings_path = a.work.resolve() / 'settings.json'
    settings_path.write_text(json.dumps(settings))
    provenance = a.work.resolve() / 'provenance.json'
    command = [sys.executable, str(BASE / 'recognizer/run_recognizer.py'),
               '--input', str(a.fasta.resolve()), '--resources-directory', str(bundle),
               '--settings', str(settings_path), '--threads', str(a.threads),
               '--provenance', str(provenance)]
    subprocess.run(command, cwd=a.work, check=True)
    validate(bundle, hashes=True, probe=True)
    output = a.work / 'results/reCOGnizer_results.tsv'
    if a.require_hits and len(output.read_text().splitlines()) < 2:
        raise RuntimeError('Positive control unexpectedly produced no hits')
    print(json.dumps({'status': 'passed', 'output_sha256': sha256(output),
                      'bundle_id': manifest['id']}, indent=2))


if __name__ == '__main__':
    main()
