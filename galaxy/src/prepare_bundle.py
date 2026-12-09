"""Build a portable archive from metadata and preformatted databases (or SMPs)."""
import argparse
import json
import shutil
import subprocess
import tarfile
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from bundle import FAMILIES, METADATA, SCHEMA, database_files, safe_extract, sha256, validate

SMP_PREFIXES = {
    'Cdd_NCBI': ('cd', 'sd'), 
    'Pfam': ('pfam',), 
    'Smart': ('smart',),
    'Kog': ('KOG',), 
    'Cog': ('COG',),
    'Prk': ('CHL', 'MTH', 'NF', 'PHA', 'PLN', 'PRK', 'PTZ'), 
    'Tigr': ('TIGR',)
}


def build_from_smps(archive, output, scratch):
    raw = scratch / 'smps'
    safe_extract(archive, raw)
    smps = sorted(raw.rglob('*.smp'))
    for prefix, patterns in SMP_PREFIXES.items():
        selected = [p for p in smps if p.name.startswith(patterns)]
        if not selected:
            raise ValueError(f'No SMPs for {prefix}')
        pn = scratch / f'{prefix}.pn'
        pn.write_text(''.join(str(p.resolve()) + '\n' for p in selected))
        subprocess.run(['makeprofiledb', '-in', str(pn), '-title', prefix,
                        '-out', str(output / prefix), '-max_smp_vol', '1000000'], check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metadata-dir', type=Path, required=True)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument('--database-dir', type=Path)
    source.add_argument('--cdd-archive', type=Path)
    p.add_argument('--link-databases', action='store_true',
                   help='Register-ready local bundle with dbs symlinked to immutable shared/CVMFS indexes')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--id', required=True)
    p.add_argument('--name', required=True)
    p.add_argument('--provenance', type=Path, required=True,
                   help='JSON recording source versions, URLs, dates and licensing/attribution')
    p.add_argument('--archive', type=Path)
    a = p.parse_args()
    print('Preparing bundle with metadata from:', a.metadata_dir, '; Be patient; this may take a while.', flush=True)
    if a.link_databases and (not a.database_dir or a.archive):
        raise ValueError('--link-databases requires --database-dir and cannot create a portable archive')
    if a.output.exists() or (a.archive and a.archive.exists()):
        raise ValueError('Refusing to overwrite an existing bundle/archive')
    provenance = json.loads(a.provenance.read_text())
    if not provenance:
        raise ValueError('Provide nonempty source provenance')
    a.output.mkdir(parents=True)
    dbs = a.output / 'dbs'
    if a.link_databases:
        dbs.symlink_to(a.database_dir.absolute(), target_is_directory=True)
    else:
        dbs.mkdir()
    for name in METADATA:
        shutil.copyfile(a.metadata_dir / name, a.output / name)
    if a.database_dir:
        files = set()
        for prefix in FAMILIES.values():
            files.update(database_files(a.database_dir / prefix))
        if not a.link_databases:
            for file in sorted(files):
                shutil.copyfile(file, dbs / file.name)  # Dereference links for a portable bundle.
    else:
        with tempfile.TemporaryDirectory(prefix='recognizer-build-') as tmp:
            build_from_smps(a.cdd_archive, dbs, Path(tmp))
    paths = {a.output / name for name in METADATA}
    for prefix in FAMILIES.values():
        paths.update(database_files(dbs / prefix))
    files = {path.relative_to(a.output).as_posix(): {'size': path.stat().st_size, 'sha256': sha256(path)}
             for path in sorted(paths)}
    manifest = {'schema': SCHEMA, 'id': a.id, 'name': a.name, 'recognizer_version': '1.13.0',
                'created_utc': datetime.now(timezone.utc).isoformat(), 'databases': FAMILIES,
                'sources': provenance, 'files': files}
    (a.output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    validate(a.output, hashes=True, probe=True)
    if a.archive:
        print(f'Creating portable archive: {str(a.archive)}')
        with tarfile.open(a.archive, 'w:gz') as tar:
            for path in sorted(a.output.rglob('*')):
                if path.is_file():
                    tar.add(path, arcname=path.relative_to(a.output).as_posix(), recursive=False)
        checksum = sha256(a.archive)
        Path(str(a.archive) + '.sha256').write_text(f'{checksum}  {a.archive.name}\n')
        print(f'Archive SHA-256: {checksum}')
    print(f'Validated bundle: {a.output}')


if __name__ == '__main__':
    main()
