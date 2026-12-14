"""
Build a small, OFFLINE, TEST-ONLY reference bundle from repository SMPs.

CDD identifiers, descriptions and positive-control sequences come from the SMPs.
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'scripts'))
from bundle import METADATA, safe_extract, sha256
from prepare_bundle import SMP_PREFIXES


def read_model(path):
    text = path.read_text()
    # Restricted reader for the text ASN.1 SMP fixture, not a general ASN.1 parser.
    patterns = {
        'id': r'db\s+"CDD"\s*,\s*tag\s+id\s+(\d+)',
        'title': r'title\s+"([^"]+)"',
        'sequence': r'seq-data\s+ncbieaa\s+"([^"]+)"',
        'length': r'numColumns\s+(\d+)',
    }
    fields = {}
    for key, pattern in patterns.items():
        match = re.search(pattern, text)
        if not match:
            raise ValueError(f'{path.name}: unsupported fixture SMP: missing {key}')
        fields[key] = match.group(1)
    fields['sequence'] = ''.join(fields['sequence'].split())
    fields['title'] = ' '.join(fields['title'].split())
    fields['accession'] = path.stem
    if len(fields['sequence']) != int(fields['length']):
        raise ValueError(f'{path.name}: sequence length disagrees with profile')
    if not re.fullmatch('[A-Z*]+', fields['sequence']):
        raise ValueError(f'{path.name}: invalid protein sequence')
    return fields


def prepare_fixture(archive, work):
    work.mkdir(parents=True, exist_ok=False)
    safe_extract(archive, work / 'smps')
    models = [read_model(p) for p in sorted((work / 'smps').rglob('*.smp'))]
    for field in ('id', 'accession'):
        if len({m[field] for m in models}) != len(models):
            raise ValueError(f'Duplicate SMP {field}')
    for family, prefixes in SMP_PREFIXES.items():
        if not any(m['accession'].startswith(prefixes) for m in models):
            raise ValueError(f'Missing SMP family: {family}')
    if not any(m['accession'] == 'COG0001' for m in models):
        raise ValueError('The CI positive control requires COG0001.smp')

    metadata = work / 'metadata'
    metadata.mkdir()
    def write(name, text):
        (metadata / name).write_text(text, encoding='utf-8')

    write('cdd.info', '# TEST ONLY: repository SMP subset; not a CDD release\n')
    write('cddid.tbl', ''.join(
        f"{m['id']}\t{m['accession']}\t{m['accession']}\t{m['title']}\t{m['length']}\n"
        for m in models))
    for name in ('bitscore_specific.txt', 'cddannot.dat',
                 'cddannot_generic.dat', 'family_superfamily_links'):
        write(name, '# TEST ONLY: no annotation records supplied\n')
    write('cdtrack.txt', '')
    write('hmm_PGAP.tsv',
          'source_identifier\tproduct_name\tec_number\ttaxonomic_range\ttaxonomic_range_name\n'
          + ''.join(f"{m['accession']}\t{m['title']}\t\t0\tCI fixture\n" for m in models))
    # S is deliberately a fixture category, not an asserted biological mapping.
    write('fun.tsv', 'General functional category\tFunctional category\tFunctional category (letter)\n'
          'CI fixture\tUnclassified test model\tS\n')
    cogs = [m for m in models if m['accession'].startswith('COG')]
    write('cog-20.def.tab', ''.join(f"{m['accession']}\tS\t{m['title']}\n" for m in cogs))
    write('kog', ''.join(f"[S] {m['accession']} {m['title']}\n" for m in models
                         if m['accession'].startswith('KOG')))
    write('descriptions.pl', '# TEST ONLY\n# SMART fixture\n' + ''.join(
        f"fixture\t{m['accession']}\t{m['title']}\n" for m in models
        if m['accession'].startswith('smart')))
    for name in ('cog2ec_recognizer.tsv', 'cog2ko_recognizer.tsv'):
        write(name, ''.join(f"{m['accession']}\t\n" for m in cogs))
    assert set(p.name for p in metadata.iterdir()) == set(METADATA)
    (work / 'positive.fasta').write_text(''.join(
        f">ci_{m['accession']}\n{m['sequence']}\n" for m in models))
    (work / 'sources.json').write_text(json.dumps({
        'test_only': True, 'archive_sha256': sha256(archive),
        'description': 'SMP-derived identifiers/sequences; synthetic auxiliary metadata. Not for real annotation.',
        'models': [m['accession'] for m in models],
    }, indent=2) + '\n')
    return models


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    archive, work = args.archive.resolve(), args.work.resolve()
    prepare_fixture(archive, work)
    # Reuse the production builder: safe extraction, family-specific PN files,
    # makeprofiledb, hashes, blastdbcmd probes and portable archive generation.
    subprocess.run([
        sys.executable, str(BASE / 'scripts/prepare_bundle.py'),
        '--metadata-dir', str(work / 'metadata'), '--cdd-archive', str(archive),
        '--provenance', str(work / 'sources.json'), '--output', str(work / 'bundle'),
        '--id', 'ci-smp-fixture', '--name', 'CI ONLY - synthetic metadata and SMP subset',
        '--archive', str(work / 'bundle.tar.gz'),
    ], check=True)


if __name__ == '__main__':
    main()