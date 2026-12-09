"""Shared, stdlib-only contract for immutable reCOGnizer reference bundles."""
import hashlib
import json
import re
import shlex
import shutil
import subprocess
import tarfile
from pathlib import Path, PurePosixPath

FAMILIES = {
    'NCBI_Curated': 'Cdd_NCBI', 'Pfam': 'Pfam', 'SMART': 'Smart',
    'KOG': 'Kog', 'COG': 'Cog', 'PRK': 'Prk', 'TIGR': 'Tigr',
}
METADATA = (
    'cdd.info', 'cddid.tbl', 'bitscore_specific.txt', 'cddannot.dat',
    'cddannot_generic.dat', 'cdtrack.txt', 'family_superfamily_links',
    'hmm_PGAP.tsv', 'cog-20.def.tab', 'kog', 'descriptions.pl',
    'fun.tsv', 'cog2ec_recognizer.tsv', 'cog2ko_recognizer.tsv',
)
SCHEMA = 'recognizer-preformatted-v1'
UPSTREAM = '108e562af14c6b49b834af4f01d460e9ef63d379'


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def safe_relative(name):
    path = PurePosixPath(name)
    if not name or path.is_absolute() or '\\' in name or ':' in name or '..' in path.parts:
        raise ValueError(f'Unsafe relative path: {name!r}')
    return path


def safe_extract(archive, destination, allow_redundant_hardlinks=False):
    """Extract regular files safely; caller owns staging.

    NCBI source archives can repeat an already extracted regular file as a
    hard link to itself. Explicitly allow skipping only that no-op entry.
    Portable bundle installation keeps the strict default.
    """
    destination = Path(destination).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive, 'r:*') as tar:
        seen = set()
        regular_files = set()
        for member in tar:
            relative = safe_relative(member.name)
            name = relative.as_posix()
            if name in seen:
                if (allow_redundant_hardlinks and member.islnk()
                        and name in regular_files
                        and safe_relative(member.linkname).as_posix() == name):
                    continue
                raise ValueError(f'Duplicate archive member: {name}')
            seen.add(name)
            target = destination.joinpath(*relative.parts)
            if not target.resolve().is_relative_to(destination):
                raise ValueError('Archive escapes destination')
            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)
            elif member.isfile():
                target.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(member) as src, open(target, 'xb') as dst:
                    shutil.copyfileobj(src, dst)
                regular_files.add(name)
            else:
                raise ValueError(f'Archive links and special files are not allowed: {name}')


def database_files(prefix, visiting=None):
    """Resolve flat BLAST volume aliases; reject external/absolute DBLIST paths."""
    prefix = Path(prefix)
    visiting = set() if visiting is None else set(visiting)
    if prefix.name in visiting:
        raise ValueError(f'Cyclic database alias: {prefix}')
    visiting.add(prefix.name)
    alias = Path(str(prefix) + '.pal')
    if alias.is_file():
        children = []
        for line in alias.read_text().splitlines():
            fields = shlex.split(line, comments=True)
            if fields and fields[0] == 'DBLIST':
                children.extend(fields[1:])
        if not children:
            raise ValueError(f'No DBLIST in {alias}')
        files = {alias}
        for child in children:
            if not re.fullmatch(r'[A-Za-z0-9_.-]+', child) or child in ('.', '..'):
                raise ValueError(f'Nonportable alias entry {child!r} in {alias}')
            files.update(database_files(prefix.parent / child, visiting))
        return files
    # BLAST v4 and v5 formats differ; require core RPS/protein files and retain
    # every companion file. blastdbcmd provides the executable compatibility check.
    for extension in ('rps', 'loo', 'aux', 'freq', 'phr', 'pin', 'psq'):
        file = Path(str(prefix) + '.' + extension)
        if not file.is_file() or file.stat().st_size == 0:
            raise ValueError(f'Missing/empty database component: {file}')
    return {p for p in prefix.parent.glob(prefix.name + '.*') if p.is_file()}


def validate(root, hashes=False, probe=False):
    root = Path(root)
    manifest = json.loads((root / 'manifest.json').read_text())
    if manifest.get('schema') != SCHEMA:
        raise ValueError('Unsupported bundle schema')
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,100}', manifest.get('id', '')):
        raise ValueError('Invalid bundle ID')
    label = manifest.get('name', '')
    if not isinstance(label, str) or not label.strip() or any(c in label for c in '\t\r\n'):
        raise ValueError('Invalid bundle label')
    if manifest.get('databases') != FAMILIES:
        raise ValueError('Bundle must provide all seven canonical database prefixes')
    files = manifest.get('files', {})
    if not isinstance(files, dict) or not set(METADATA).issubset(files):
        raise ValueError('Manifest lacks mandatory metadata files')
    for relative, expected in files.items():
        safe_relative(relative)
        if relative not in METADATA and not relative.startswith('dbs/'):
            raise ValueError(f'Unexpected resource in manifest: {relative}')
        path = root / relative
        if not isinstance(expected, dict) or not re.fullmatch(r'[0-9a-f]{64}', expected.get('sha256', '')):
            raise ValueError(f'Invalid checksum record: {relative}')
        if not path.is_file() or path.stat().st_size != expected.get('size'):
            raise ValueError(f'Missing or changed resource: {relative}')
        if relative in METADATA and relative != 'cdtrack.txt' and path.stat().st_size == 0:
            raise ValueError(f'Empty mandatory metadata: {relative}')
        # Metadata is small; always hash it, even at annotation time.
        if (hashes or relative in METADATA) and sha256(path) != expected['sha256']:
            raise ValueError(f'Checksum mismatch: {relative}')
    for prefix in FAMILIES.values():
        for path in database_files(root / 'dbs' / prefix):
            if path.relative_to(root).as_posix() not in files:
                raise ValueError(f'Untracked database component: {path}')
        if probe:
            subprocess.run(['blastdbcmd', '-db', str((root / 'dbs' / prefix).resolve()),
                            '-dbtype', 'prot', '-info'], check=True, stdout=subprocess.DEVNULL)
    return manifest
