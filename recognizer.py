#!/usr/bin/env python
"""
reCOGnizer - a tool for domain based annotation with databases from the Conserved Domains Database

By João Sequeira

Nov 2019
"""

from argparse import ArgumentParser
from multiprocessing import cpu_count
from pathlib import Path
from time import time
from tqdm import tqdm
import os
import shutil
from recognizer_lib.common import (
    __version__,
    get_number_of_valid_fastas,
    human_time,
    replace_spaces_with_underscores,
    set_debug,
    split_fasta_by_threads,
    timed_message,
)
from recognizer_lib.resources import (
    download_resources,
    validate_annotation_resources,
)
from recognizer_lib.databases import (
    is_db_good,
    prefixes,
)
from recognizer_lib.search import (
    custom_database_workflow,
    multiprocess_workflow,
)
from recognizer_lib.taxonomy import (
    cog_taxonomic_workflow,
    split_fasta_by_taxid,
    taxids_of_interest,
    taxonomic_workflow,
)
from recognizer_lib.reports import (
    load_relational_tables,
    organize_results,
)


def get_arguments():
    parser = ArgumentParser(
        description="reCOGnizer - a tool for domain based annotation with the CDD database",
        epilog="Input file must be specified.")
    parser.add_argument("-f", "--file", help="Fasta file with protein sequences for annotation")
    parser.add_argument(
        "-t", "--threads", type=int, default=cpu_count(),
        help="Number of threads for reCOGnizer to use [max available]")
    parser.add_argument(
        "--evalue", type=float, default=1e-3, help="Maximum e-value to report annotations for [1e-3]")
    parser.add_argument(
        "-o", "--output", help="Output directory [reCOGnizer_results]", default='reCOGnizer_results')
    parser.add_argument(
        "-rd", "--resources-directory", default=os.path.expanduser('~/recognizer_resources'),
        help="Output directory for storing databases and other resources [~/recognizer_resources]")
    parser.add_argument(
        "-dbs", "--databases", default="NCBI_Curated,Pfam,SMART,KOG,COG,PRK,TIGR",
        help="Databases to include in functional annotation (comma-separated) "
             "[NCBI_Curated,Pfam,SMART,KOG,COG,PRK,TIGR]")
    parser.add_argument(
        "--custom-databases", action="store_true", default=False,
        help="If databases inputted were NOT produced by reCOGnizer [False]. Default databases of reCOGnizer "
             "(e.g., COG, TIGR, ...) can't be used simultaneously with custom databases. Use together with the "
             "'--databases' parameter.")
    parser.add_argument(
        "-mts", "--max-target-seqs", type=int, default=5,
        help="Number of maximum identifications for each protein [5]")
    parser.add_argument(
        "--keep-spaces", action="store_true", default=False,
        help="BLAST ignores sequences IDs after the first space. "
             "This option changes all spaces to underscores to keep the full IDs.")
    parser.add_argument(
        "--no-output-sequences", action="store_true", default=False,
        help="Protein sequences from the FASTA input will be stored in their own column.")
    parser.add_argument(
        "--no-blast-info", action="store_true", default=False,
        help="Information from the alignment will be stored in their own columns.")
    parser.add_argument(
        "--output-rpsbproc-cols", action="store_true", default=False,
        help="Output columns obtained with RPSBPROC - 'Superfamilies', 'Sites' and 'Motifs'.")
    parser.add_argument(
        "--keep-intermediates", default=False, action='store_true',
        help="Keep intermediate annotation files generated in reCOGnizer's workflow, "
             "i.e., ASN, RPSBPROC and BLAST reports and split FASTA inputs.")
    parser.add_argument(
        "--quiet", action="store_true", default=False,
        help="Don't output download information, used mainly for CI.")
    parser.add_argument(
        "--debug", action="store_true", default=False,
        help="Print all commands running in the background, including those of rpsblast and rpsbproc.")
    parser.add_argument(
        "--test-run", action="store_true", default=False,
        help="This parameter is only appropriate for reCOGnizer's tests on GitHub. Should not be used.")
    parser.add_argument('-v', '--version', action='version', version=f'reCOGnizer {__version__}')

    taxArguments = parser.add_argument_group('Taxonomy Arguments')
    taxArguments.add_argument(
        "--tax-file", default=None,
        help="File with taxonomic identification of proteins inputted (TSV). "
             "Must have one line per query, query name on first column, taxid on second.")
    taxArguments.add_argument(
        "--protein-id-col", default='qseqid',
        help="Name of column with protein headers as in supplied FASTA file [qseqid]")
    taxArguments.add_argument(
        "--tax-col", default='Taxonomic identifier (SPECIES)',
        help="Name of column with tax IDs of proteins [Taxonomic identifier (SPECIES)]")
    taxArguments.add_argument(
        "--species-taxids", default=False, action='store_true',
        help="If tax col contains Tax IDs of species (required for running COG taxonomic)")

    parser.add_argument('--offline', action='store_true',
                        help='Use installed resources and prebuilt databases; never download or rebuild.')
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be at least 1')
    if args.offline and args.tax_file is not None:
        parser.error('--offline currently supports ordinary/custom annotation only; taxonomy builds need writable resources.')

    args.output = args.output.rstrip('/')
    args.resources_directory = args.resources_directory.rstrip('/')
    args.databases = args.databases.split(',')
    set_debug(args.debug)

    '''
    Database Inputs Check:
        - if custom databases, check if they are in the correct format;
        - if default databases, check if all are recognized;
        - if using both default and custom, exit. reCOGnizer can't handle that.
    '''
    if not args.custom_databases:
        for database in args.databases:
            if database not in prefixes.keys():
                exit(f'Default database {database} not recognized. Must be one of {",".join(prefixes.keys())}. Exiting.')
    else:
        for database in args.databases:
            if database in prefixes.keys():         # user specified custom databases, but also included default databases, which is not allowed because of the different formats. Exiting.
                exit(f"Default database {database} can't be used with custom databases.")
            if not is_db_good(database):
                exit(f"Custom database {database} not in correct format. Exiting.")

    if args.file:
        for directory in [f'{args.output}/{folder}' for folder in ['asn', 'blast', 'rpsbproc', 'tmp']] + ([] if args.offline or args.custom_databases else [f'{args.resources_directory}/dbs']):
            if not os.path.isdir(directory):
                Path(directory).mkdir(parents=True, exist_ok=True)
                print(f'Created {directory}')
    return args


def main():
    args = get_arguments()

    if not args.file:
        exit('No input file specified. Exiting.')

    # Custom indexes do not need CDD annotation resources.
    if not args.custom_databases:
        if args.offline:
            validate_annotation_resources(args.resources_directory, args.databases)
        else:
            download_resources(args.resources_directory, quiet=args.quiet, test_run=args.test_run)
        cddid, hmm_pgap, fun, taxonomy_df, members_df = load_relational_tables(
            args.resources_directory, tax_file=args.tax_file)

    if not args.keep_spaces:  # if alters input file, internally alters args.file
        args.file = replace_spaces_with_underscores(args.file, f'{args.output}/tmp')

    # this splitting is always necessary, even with taxonomy inputted, since some databases don't have taxonomy-based annotation.
    # And it keeps things simpler.
    split_fasta_by_threads(args.file, f'{args.output}/tmp/tmp', args.threads)
    # Calculating number of valid fastas prevents running empty queries for rpsblast et al
    n_fastas = get_number_of_valid_fastas(args.file, args.threads)
    if n_fastas == 0:
        raise ValueError('Input FASTA contains no sequences')

    if args.custom_databases:
        custom_database_workflow(
            args.output, args.databases, threads=n_fastas, max_target_seqs=args.max_target_seqs, evalue=args.evalue)
    else:
        if args.tax_file is not None:
            tax_file, lineages, all_taxids = taxids_of_interest(
                args.tax_file, args.protein_id_col, args.tax_col, taxonomy_df, threads=args.threads)
            split_fasta_by_taxid(args.file, tax_file, args.protein_id_col, args.tax_col, args.output)
            # split FASTA for multiprocessing
            for taxid in tqdm(lineages.keys(), desc=timed_message('Splitting FASTAs'), ascii=' >='):
                if os.path.isfile(f'{args.output}/tmp/{taxid}.fasta'):
                    split_fasta_by_threads(
                        f'{args.output}/tmp/{taxid}.fasta', f'{args.output}/tmp/tmp_{taxid}', args.threads)
        else:
            tax_file = lineages = all_taxids = None
        for base in args.databases:
            db_hmm_pgap = hmm_pgap[hmm_pgap['source_identifier'].str.startswith(prefixes[base][1])]
            timed_message(f'Running annotation with RPS-BLAST and {base} database as reference.')
            if args.tax_file is not None and base in ['NCBI_Curated', 'Pfam', 'PRK', 'TIGR']:
                taxonomic_workflow(
                    args.output, args.resources_directory, n_fastas, lineages, all_taxids, prefixes,
                    base, db_hmm_pgap, max_target_seqs=args.max_target_seqs, evalue=args.evalue)
            elif base == 'COG' and args.tax_file is not None and args.species_taxids:
                cog_taxonomic_workflow(
                    args.output, args.resources_directory, n_fastas, tax_file, args.tax_col, members_df,
                    max_target_seqs=args.max_target_seqs, evalue=args.evalue)
            else:
                multiprocess_workflow(
                    args.output, args.resources_directory, n_fastas, prefixes, base,
                    max_target_seqs=args.max_target_seqs, evalue=args.evalue, allow_build=not args.offline)
        organize_results(
            args.file, args.output, args.resources_directory, args.databases, hmm_pgap, cddid, fun,
            no_output_sequences=args.no_output_sequences, include_rpsbproc_cols=args.output_rpsbproc_cols)
        if not args.keep_intermediates:
            for directory in [f'{args.output}/{folder}' for folder in ['asn', 'blast', 'rpsbproc', 'tmp']]:
                shutil.rmtree(directory)


if __name__ == '__main__':
    start_time = time()
    main()
    timed_message(f'reCOGnizer analysis finished in {human_time(time() - start_time)}')
