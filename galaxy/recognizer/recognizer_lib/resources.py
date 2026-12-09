"""
Resource catalog, downloads and resource-file discovery.
"""

from argparse import ArgumentParser
from pathlib import Path
from requests import get as requests_get
from shutil import which
from time import gmtime
from time import strftime
import csv
import os
import shutil
import sys
import xml.etree.ElementTree as ET
from .common import (
    run_command,
    run_pipe_command,
    timed_message,
)
from .databases import (
    prefixes,
    validate_database_files,
)


def get_tabular_taxonomy(output):
    res = requests_get('https://ftp.expasy.org/databases/uniprot/current_release/rdf/taxonomy.rdf.xz')
    with open('taxonomy.rdf.xz', 'wb') as f:
        f.write(res.content)
    run_command(f'unxz taxonomy.rdf.xz')
    timed_message('Building taxonomy.tsv')
    root = ET.parse('taxonomy.rdf').getroot()
    elems = root.findall('{http://www.w3.org/1999/02/22-rdf-syntax-ns#}Description')
    with open(output, 'w') as f:
        written = f.write('\t'.join(
            ['taxid', 'name', 'rank', 'parent_taxid']) + '\n')  # assignment to "written" stops output to console
        for elem in elems:
            info = [elem.get('{http://www.w3.org/1999/02/22-rdf-syntax-ns#}about').split('/')[-1]]
            scientific_name = elem.find('{http://purl.uniprot.org/core/}scientificName')
            info.append(scientific_name.text if scientific_name is not None else '')
            rank_elem = elem.find('{http://purl.uniprot.org/core/}rank')
            info.append(rank_elem.get('{http://www.w3.org/1999/02/22-rdf-syntax-ns#}resource').split('/')[-1]
                        if rank_elem is not None else '')
            upper_taxon = elem.find('{http://www.w3.org/2000/01/rdf-schema#}subClassOf')
            info.append(upper_taxon.get('{http://www.w3.org/1999/02/22-rdf-syntax-ns#}resource').split('/')[-1]
                        if upper_taxon is not None else '')
            written = f.write('\t'.join(info) + '\n')
    os.remove('taxonomy.rdf')


def download_resources(directory, quiet=False, test_run=False):
    timestamp_file = f'{directory}/recognizer_dwnl.timestamp'
    if os.path.isfile(timestamp_file):
        with open(timestamp_file) as f:
            timed_message(f'Download timestamp found. Files were downloaded at {f.read()}')
        return
    timed_message(
        f"Didn't found the timestamp file [{directory}/recognizer_dwnl.timestamp], going to download resources.")
    if sys.platform == "darwin":
        if which('gtar') is None:
            sys.exit('System is darwin, and gnu-tar was not found. You can install gnu-tar with: brew install gnu-tar')

    if not os.path.isdir(f'{directory}/smps'):
        Path(f'{directory}/smps').mkdir(parents=True, exist_ok=True)
        print(f'Created {directory}/smps')
    web_locations = [resource["url"] for resource in read_resource_table()]
    for location in web_locations:
        filename = location.split('/')[-1]
        if filename == 'cdd.tar.gz' and test_run:  # "test_run" allows CI/CD tests to run on GHA
            shutil.move('reCOGnizer/cicd/cdd.tar.gz', f'{directory}/cdd.tar.gz')
            continue
        if os.path.isfile(f"{directory}/{filename}"):
            print(f"Removing {directory}/{filename}")
            os.remove(f"{directory}/{filename}")
        print(f'Downloading {location}')
        run_command(f'wget {location} -P {directory}{" -q" if quiet else ""}')
        if filename.endswith('.gz') and not filename.endswith('.tar.gz'):
            if os.path.isfile(f"{directory}/{filename}"[:-3]):  # filename without .gz
                os.remove(f"{directory}/{filename}"[:-3])
            run_command(f'gunzip {directory}/{filename}', print_command=True)

    # Extract the SMPs
    run_pipe_command(
        f'{"gtar" if sys.platform == "darwin" else "tar"} -xzf {directory}/cdd.tar.gz -C {directory}/smps',
        print_command=True)
    #os.remove('cdd.tar.gz')  # no idea why I put it doing this, maybe to free space?
    get_tabular_taxonomy(f'{directory}/taxonomy.tsv')

    with open(timestamp_file, 'w') as f:
        f.write(strftime("%Y-%m-%d %H:%M:%S", gmtime()))


def read_resource_table(table=None):
    """Keep resource URLs and their purpose in an editable TSV catalog."""
    table = Path(table) if table else Path(__file__).with_name('resources.tsv')
    with table.open(newline='') as handle:
        resources = list(csv.DictReader(handle, delimiter='\t'))
    names = set()
    for resource in resources:
        name = resource['filename']
        if name != resource['url'].rsplit('/', 1)[-1]:
            raise ValueError(f'Resource filename does not match URL: {name}')
        if name in names:
            raise ValueError(f'Duplicate resource filename: {name}')
        names.add(name)
    return resources


def resolve_resource(filename, resources_directory, required=False):
    """Prefer installed resources, then legacy bundled TSV files.

    New generated mappings belong in resources_directory, never in the code
    installation. Keep old source-tree and Conda share/ layouts working.
    """
    code_directory = Path(__file__).resolve().parent.parent
    candidates = [Path(resources_directory) / filename,
                  code_directory / filename, code_directory / 'resources' / filename]
    for candidate in candidates:
        if candidate.is_file():
            return str(candidate)
    if required:
        raise FileNotFoundError(f'Required resource {filename} was not found in {resources_directory} or bundled resources')
    return str(candidates[0])


def validate_annotation_resources(resources_directory, databases):
    """Preflight for read-only ordinary annotation; no downloads or writes."""
    root = Path(resources_directory)
    required = ['cddid.tbl', 'hmm_PGAP.tsv', 'bitscore_specific.txt',
                'cddannot.dat', 'cddannot_generic.dat', 'cdtrack.txt', 'family_superfamily_links']
    if 'SMART' in databases:
        required.append('descriptions.pl')
    if 'KOG' in databases:
        required.append('kog')
    if 'COG' in databases:
        required.append('cog-20.def.tab')
    missing = [str(root / name) for name in required if not (root / name).is_file()]
    if missing:
        raise FileNotFoundError('Missing installed resources: ' + ', '.join(missing))
    resolve_resource('fun.tsv', resources_directory, required=True)
    if 'COG' in databases:
        resolve_resource('cog2ec_recognizer.tsv', resources_directory, required=True)
        resolve_resource('cog2ko_recognizer.tsv', resources_directory, required=True)
    for database in databases:
        validate_database_files(root / 'dbs' / prefixes[database][0])


def main_resources():
    parser = ArgumentParser(description='Download reCOGnizer resources using resources.tsv (legacy full preparation).')
    parser.add_argument('-rd', '--resources-directory', required=True)
    parser.add_argument('--quiet', action='store_true')
    args = parser.parse_args()
    download_resources(args.resources_directory, quiet=args.quiet)


if __name__ == '__main__':
    main_resources()
