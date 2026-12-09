"""Administrator-only preparation; downloads happen here, never in annotation jobs."""
import argparse
import gzip
import json
import shutil
import tempfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from bundle import FAMILIES, UPSTREAM, safe_extract, sha256

CDD = 'https://ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/'
SOURCES = {
    'cdd.info': CDD + 'cdd.info', 'cddid.tbl': CDD + 'cddid.tbl.gz',
    'bitscore_specific.txt': CDD + 'bitscore_specific.txt',
    'cddannot.dat': CDD + 'cddannot.dat.gz', 'cddannot_generic.dat': CDD + 'cddannot_generic.dat.gz',
    'cdtrack.txt': CDD + 'cdtrack.txt', 'family_superfamily_links': CDD + 'family_superfamily_links',
    'hmm_PGAP.tsv': 'https://ftp.ncbi.nlm.nih.gov/hmm/4.0/hmm_PGAP.tsv',
    'cog-20.def.tab': 'https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2020/data/cog-20.def.tab',
    'kog': 'https://ftp.ncbi.nlm.nih.gov/pub/COG/KOG/kog',
    'descriptions.pl': 'https://smart.embl.de/smart/descriptions.pl',
}
for _name in ('fun.tsv', 'cog2ec_recognizer.tsv', 'cog2ko_recognizer.tsv'):
    SOURCES[_name] = f'https://raw.githubusercontent.com/iquasere/reCOGnizer/{UPSTREAM}/resources/{_name}'


def fetch(url, destination):
    with urllib.request.urlopen(url, timeout=180) as response, open(destination, 'wb') as out:
        if not response.url.startswith('https://'):
            raise ValueError('HTTPS downgrade refused')
        shutil.copyfileobj(response, out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--metadata-only', action='store_true')
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=False)
    metadata = a.output / 'metadata'
    metadata.mkdir()
    dbs = a.output / 'dbs'
    dbs.mkdir()
    records = []
    with tempfile.TemporaryDirectory(prefix='recognizer-fetch-') as tmp:
        tmp = Path(tmp)
        for name, url in SOURCES.items():
            downloaded = tmp / 'download'
            print(f'Downloading {url}', flush=True)
            fetch(url, downloaded)
            if url.endswith('.gz'):
                with gzip.open(downloaded, 'rb') as src, open(metadata / name, 'wb') as dst:
                    shutil.copyfileobj(src, dst)
            else:
                shutil.copyfile(downloaded, metadata / name)
            records.append({'file': name, 'url': url, 'download_sha256': sha256(downloaded),
                            'retrieved_utc': datetime.now(timezone.utc).isoformat()})
        if not a.metadata_only:
            for prefix in FAMILIES.values():
                url = CDD + f'little_endian/{prefix}_LE.tar.gz'
                archive = tmp / f'{prefix}.tar.gz'
                print(f'Downloading {url}', flush=True)
                fetch(url, archive)
                extracted = tmp / prefix
                # NCBI SMART can list Smart.psq again as a hard link to itself.
                safe_extract(archive, extracted, allow_redundant_hardlinks=True)
                # NCBI archives normally use flat names; flatten nested directories
                # only with collision rejection. Alias paths are checked later.
                for file in extracted.rglob('*'):
                    if file.is_file():
                        target = dbs / file.name
                        if target.exists():
                            raise ValueError(f'Overlapping database archive member: {file.name}')
                        shutil.copyfile(file, target)
                records.append({'database': prefix, 'url': url, 'archive_sha256': sha256(archive),
                                'retrieved_utc': datetime.now(timezone.utc).isoformat()})
                archive.unlink()
                shutil.rmtree(extracted)
        # Detect a CDD release change during preparation; immutable upstream
        # release URLs are still preferred when available.
        end_info = tmp / 'cdd.info.end'
        fetch(CDD + 'cdd.info', end_info)
        if sha256(end_info) != sha256(metadata / 'cdd.info'):
            raise RuntimeError('CDD changed during download. Discard this staging directory and retry.')
    provenance = {'retrieved_utc': datetime.now(timezone.utc).isoformat(), 'files': records,
                  'note': 'Snapshot of upstream URLs; inspect cdd.info and source terms before publishing.',
                  'upstream_code_commit': UPSTREAM}
    (a.output / 'sources.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print('Sources downloaded. Run prepare_bundle.py to validate and package them.')


if __name__ == '__main__':
    main()
