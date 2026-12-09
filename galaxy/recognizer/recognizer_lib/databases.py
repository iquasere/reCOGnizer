"""
PSSM/index preparation and preformatted-database validation.
"""

from argparse import ArgumentParser
from glob import glob
from pathlib import Path
from subprocess import run
from tqdm import tqdm
import os
import shlex

prefixes = {            # database name (as in https://www.ncbi.nlm.nih.gov/Structure/bwrpsb/bwrpsb.cgi) to tuple of (PN name, smp prefixes)
    'NCBI_Curated': ('Cdd_NCBI', ('cd', 'sd')), 
    'Pfam': ('Pfam', ('pfam')), 
    'SMART': ('Smart', ('smart')),
    'KOG': ('Kog', ('KOG')), 
    'COG': ('Cog', ('COG')), 
    'PRK': ('Prk', ('CHL', 'MTH', 'NF', 'PHA', 'PLN', 'PRK', 'PTZ')),
    'TIGR': ('Tigr', ('TIGR'))
    }


def pn2database(pn, out_dir):
    # PN entries are relative to the PN directory, as before.
    pn = Path(pn).resolve()
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    run(["makeprofiledb", "-in", pn.name, "-title", pn.stem,
         "-out", str(out_dir / pn.stem), "-max_smp_vol", "1000000"],
        cwd=str(pn.parent), check=True)


def create_tax_db(smp_directory, db_directory, db_prefix, taxids, hmm_pgap):
    """
    Creates HMM DBs for all required tax IDs, and checks for DBS for cellular organisms and 0 (nan)
    :param smp_directory: (str) - Name of folder with the SMP files
    :param db_directory: (str) - Name of folder to store the PN files and databases
    :param db_prefix: (str) - Filename prefix for PN files and databases
    :param taxids: (list) - list of tax ids present in the dataset lacking db
    :param hmm_pgap: (pandas.DataFrame) - df with the information from the hmm_GAP.tsv file
    """
    taxids_with_db = []
    if len(taxids) == 0:
        return []
    for taxid in tqdm(taxids, desc=f'Organizing PN files for [{len(taxids)}] Tax IDs.', ascii=' >='):
        smp_list = hmm_pgap[hmm_pgap['taxonomic_range'] == taxid]['source_identifier'].tolist()
        with open(f'{smp_directory}/{db_prefix}_{taxid}.pn', 'w') as f:
            f.write('\n'.join([f'{file}.smp' for file in set(smp_list)]))
    for taxid in taxids:
        pn2database(f'{smp_directory}/{db_prefix}_{taxid}.pn', db_directory)
        taxids_with_db.append(taxid)
    return taxids_with_db


def is_db_good(database, print_warning=True):
    try:
        validate_database_files(database)
    except (OSError, ValueError) as error:
        if print_warning:
            print(str(error))
        return False
    return True


def check_tax_databases(smp_directory, db_directory, db_prefix, taxids, hmm_pgap):
    taxids_lacking_db = []
    taxids_with_db = []
    for taxid in set(taxids):
        if not is_db_good(f'{db_directory}/{db_prefix}_{taxid}'):
            taxids_lacking_db.append(taxid)
        else:
            taxids_with_db.append(taxid)
    create_tax_db(smp_directory, db_directory, db_prefix, taxids_lacking_db, hmm_pgap)
    return taxids_with_db + taxids_lacking_db


def check_cog_tax_database(smp_directory, db_directory, cogs=None):
    names = sorted(set(cogs)) if cogs is not None else sorted(Path(p).stem for p in glob(f'{smp_directory}/COG*.smp'))
    for name in tqdm(names, desc=f'Checking split COG database for [{len(names)}] COGs.', ascii=' >='):
        if not name.startswith('COG') or not name[3:].isdigit():
            raise ValueError(f'Invalid COG model identifier: {name!r}')
        if not is_db_good(f'{db_directory}/{name}', print_warning=False):
            smp = Path(smp_directory) / f'{name}.smp'
            if not smp.is_file():
                raise FileNotFoundError(f'Cannot build requested COG model: {smp}')
            with open(f'{smp_directory}/{name}.pn', 'w') as f:
                f.write(smp.name + '\n')
            pn2database(f'{smp_directory}/{name}.pn', db_directory)


def list_smps(smp_directory, smps_prefixes):
    if type(smps_prefixes) == str:
        return glob(f'{smp_directory}/{smps_prefixes}*.smp')
    smps = []
    for prefix in smps_prefixes:
        smps += glob(f'{smp_directory}/{prefix}*.smp')
    return smps


def validate_regular_database(smp_directory, db_directory, db_prefix, smps_prefix, allow_build=True):
    if not is_db_good(f'{db_directory}/{db_prefix}'):
        if not allow_build:
            raise FileNotFoundError(f'Installed database is incomplete: {db_directory}/{db_prefix}')
        print(f'Some part of {db_prefix} was not valid! Will rebuild!')
        if not os.path.isfile(f'{smp_directory}/{db_prefix}.pn'):
            print(f'No {smp_directory}/{db_prefix}.pn file found! Will create one!')
            smp_list = [smp_filename.split('/')[-1] for smp_filename in list_smps(smp_directory, smps_prefix)]
            with open(f'{smp_directory}/{db_prefix}.pn', 'w') as f:
                f.write('\n'.join(smp_list))
        pn2database(f'{smp_directory}/{db_prefix}.pn', db_directory)
    else:
        print(f'A valid {db_prefix} split database was found!')


def validate_prebuilt_database(db_directory, db_prefix):
    database = Path(db_directory) / db_prefix
    if not Path(str(database) + '.pal').is_file():
        return False
    validate_database_files(database)
    return True


def validate_database_files(database, seen=None):
    """Check ordinary/volume-alias RPS databases without modifying them.

    Core files are common to BLAST v4 and v5. The extra v5 index files previously
    required unconditionally are no longer used to reject valid v4 databases.
    This is a structural check, not a substitute for a real BLAST search test.
    """
    database = Path(database)
    seen = set() if seen is None else set(seen)
    key = str(database.absolute())
    if key in seen:
        raise ValueError(f'Cyclic BLAST alias: {database}')
    seen.add(key)
    alias = Path(str(database) + '.pal')
    if alias.is_file():
        children = []
        for line in alias.read_text().splitlines():
            fields = shlex.split(line, comments=True)
            if fields and fields[0] == 'DBLIST':
                children.extend(fields[1:])
        if not children:
            raise ValueError(f'Missing DBLIST in {alias}')
        for child in children:
            validate_database_files(database.parent / child, seen)
        return
    for extension in ['aux', 'freq', 'loo', 'phr', 'pin', 'psq', 'rps']:
        component = Path(str(database) + '.' + extension)
        if not component.is_file():
            raise FileNotFoundError(f'{component} not found!')


def main_databases():
    parser = ArgumentParser(description='Prepare standard reCOGnizer RPS-BLAST indexes from downloaded SMPs.')
    parser.add_argument('-rd', '--resources-directory', required=True)
    parser.add_argument('-dbs', '--databases', default=','.join(prefixes))
    parser.add_argument('--check-only', action='store_true', help='Validate existing preformatted indexes without rebuilding')
    args = parser.parse_args()
    selected = args.databases.split(',')
    if any(name not in prefixes for name in selected):
        parser.error('Unknown database family')
    for name in selected:
        prefix, smp_prefixes = prefixes[name]
        validate_regular_database(f'{args.resources_directory}/smps', f'{args.resources_directory}/dbs',
                                  prefix, smp_prefixes, allow_build=not args.check_only)


if __name__ == '__main__':
    main_databases()
