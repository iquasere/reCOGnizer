"""Galaxy Data Manager: install an archive or register an existing bundle."""
import argparse
import json
import re
import tempfile
import urllib.request
from pathlib import Path
from bundle import safe_extract, sha256, validate


def install(source, checksum, extra):
    if not re.fullmatch(r'[0-9a-fA-F]{64}', checksum):
        raise ValueError('An independently recorded archive SHA-256 is required')
    extra = Path(extra)
    extra.mkdir(parents=True, exist_ok=True)
    target = extra / 'bundle'
    if target.exists():
        raise ValueError('Staging destination already exists')
    with tempfile.TemporaryDirectory(prefix='recognizer-install-') as tmp:
        archive = Path(tmp) / 'bundle.tar.gz'
        if source.startswith('https://'):
            with urllib.request.urlopen(source, timeout=120) as response, archive.open('wb') as out:
                if not response.url.startswith('https://'):
                    raise ValueError('HTTPS downgrade refused')
                import shutil
                shutil.copyfileobj(response, out)
        else:
            archive = Path(source)
        if sha256(archive).lower() != checksum.lower():
            raise ValueError('Archive checksum mismatch')
        safe_extract(archive, target)
    return validate(target, hashes=True, probe=True), 'bundle'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode', choices=['install', 'register'], required=True)
    parser.add_argument('--settings', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--extra', required=True)
    args = parser.parse_args()
    settings = json.loads(Path(args.settings).read_text())
    if args.mode == 'install':
        source = settings['source']
        kind = source['kind']
        if kind == 'url':
            location = source['url']
            if not location.startswith('https://'):
                raise ValueError('Use an HTTPS archive URL')
        elif kind == 'server':
            location = source['archive_path']
            if not Path(location).is_absolute():
                raise ValueError('Use an absolute server archive path')
        else:
            raise ValueError('Unsupported archive source')
        manifest, path = install(location, settings['sha256'], args.extra)
    else:
        location = Path(settings['bundle_path'])
        if not location.is_absolute():
            raise ValueError('Use an absolute bundle directory')
        # Preserve the mount path instead of resolving symlinks to a node-local path.
        manifest = validate(location, hashes=True, probe=True)
        path = str(location)
        if any(c in path for c in '\t\r\n'):
            raise ValueError('Invalid path')
    row = {'value': manifest['id'], 'name': manifest['name'], 'path': path}
    Path(args.output).write_text(json.dumps({'data_tables': {'recognizer_resources': [row]}}, indent=2) + '\n')


if __name__ == '__main__':
    main()
