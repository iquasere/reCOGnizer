"""
Taxonomy-specific selection and annotation workflows.
"""

from multiprocessing import Pool
from tqdm import tqdm
import os
import pandas as pd
from .common import (
    parse_fasta_on_memory,
    timed_message,
    write_fasta,
)
from .databases import (
    check_cog_tax_database,
    check_tax_databases,
    prefixes,
    validate_regular_database,
)
from .search import (
    collect_rpsbproc_reports,
    format_blast_reports,
    run_rpsblast,
    nonempty_query_indices,
)


def get_upper_taxids(taxid, tax_df):
    """
    :param taxid: str - taxID to get upper taxIDs from
    :param tax_df: pd.DataFrame - of read taxonomy.tsv (from taxonomy.rdf)
    :returns list - of upper taxIDs
    """
    if taxid == '0':
        return []
    taxids = []
    seen = set()
    while taxid != '1' and taxid != 'Taxon':
        if taxid in seen:
            raise ValueError(f'Cycle in taxonomy at taxid {taxid}; path: {taxids}')
        seen.add(taxid)
        taxids.append(taxid)
        try:
            taxid = tax_df.at[taxid, 'parent_taxid']
        except KeyError as error:
            raise ValueError(f'Missing parent record for taxid {taxid}; path: {taxids}') from error
    return taxids


def get_lineages(taxids, taxonomy_df):
    lineages = {}
    all_taxids = []
    for taxid in taxids:
        lineage = get_upper_taxids(taxid, taxonomy_df)
        lineages[taxid] = lineage
        all_taxids += lineage
    return lineages, all_taxids


def get_lineages_multiprocessing(taxids, taxonomy_df, threads=14):
    """Resolve short parent chains locally; retain threads for API compatibility.

    Shipping the full taxonomy dataframe to workers costs more than these
    indexed lookups. The progress description identifies the current query.
    """
    taxids = list(taxids)
    timed_message(f'Listing all parent taxa for {len(taxids)} tax IDs')
    lineages, res_taxids = ({}, [])
    with tqdm(total=len(taxids), desc='Resolving lineages', unit='taxid', ascii=' >=') as progress:
        for taxid in taxids:
            progress.set_description(f'Resolving lineage: taxid {taxid}')
            lineage = get_upper_taxids(taxid, taxonomy_df)
            lineages[taxid] = lineage
            res_taxids.extend(lineage)
            progress.update(1)
    return lineages, res_taxids


def split_fasta_by_taxid(file, tax_file, protein_id_col, tax_col, output):
    fastas = parse_fasta_on_memory(file)
    fastas.reset_index(inplace=True)
    tax_file = tax_file.reset_index().groupby(protein_id_col)[tax_col].first()
    tax_file = tax_file.reset_index()
    fastas = pd.merge(fastas, tax_file[[protein_id_col, tax_col]], left_on='index', right_on=protein_id_col, how='left')
    cols = fastas.columns.tolist()
    for col in [protein_id_col, 'index']:
        cols.remove(col)
    fastas = fastas.groupby(protein_id_col)[cols].first()
    for taxid in tqdm(set(tax_file[tax_col].tolist()), desc=f'Splitting sequences by taxa', ascii=' >='):
        write_fasta(
            fastas[fastas[tax_col] == taxid].reset_index()[[protein_id_col, 'sequence']],
            f'{output}/tmp/{taxid}.fasta', protein_id_col)


def get_members_df(resources_directory):
    if os.path.isfile(f'{resources_directory}/members_df.tsv'):
        return pd.read_csv(f'{resources_directory}/members_df.tsv', sep='\t', index_col=0)
    members = pd.read_csv(f'{resources_directory}/NOG.members.tsv', sep='\t', header=None)
    members = members[members[1].str.startswith('COG')]
    members[5] = members[5].apply(lambda x: [name.split('.')[0] for name in x.split(',')])
    members_dict = {}
    for i in tqdm(range(len(members)), desc='Organizing COGs corresponding to each tax ID', ascii=' >='):
        for taxid in members.iloc[i, 5]:
            if taxid in members_dict.keys():
                members_dict[taxid] += f',{members.iloc[i, 1]}'
            else:
                members_dict[taxid] = members.iloc[i, 1]
    members_df = pd.DataFrame.from_dict(members_dict, orient='index')
    members_df.columns = ['cogs']
    members_df.to_csv(f'{resources_directory}/members_df.tsv', sep='\t')
    return members_df


def taxids_of_interest(tax_file, protein_id_col, tax_col, tax_df, threads=14):
    tax_file = pd.read_csv(tax_file, sep='\t', index_col=protein_id_col, low_memory=False)
    tax_file[tax_col] = tax_file[tax_col].fillna(0.0).astype(int).astype(str)
    lineages, all_taxids = get_lineages_multiprocessing(set(tax_file[tax_col].tolist()), tax_df, threads=threads)
    return tax_file, lineages, all_taxids


def normalize_taxid(value):
    """Use the same taxid representation for TSV values, lineages and cache names."""
    if pd.isna(value):
        return '0'
    text = str(value).strip()
    if text.endswith('.0'):
        text = text[:-2]
    if not text or not text.isdecimal():
        raise ValueError(f'Invalid taxonomic range ID: {value!r}')
    return str(int(text))


def get_hmm_pgap_taxids(all_taxids, db_prefix, hmm_pgap):
    hmm_pgap = hmm_pgap[hmm_pgap['source_identifier'].str.startswith(db_prefix)]
    hmm_ids = set(hmm_pgap['taxonomic_range'].map(normalize_taxid))
    all_taxids_in_hmm_pgap = [tid for tid in dict.fromkeys(map(normalize_taxid, all_taxids)) if
                              tid in hmm_ids]  # each of these parents should have a database if it is possible to have it
    return all_taxids_in_hmm_pgap


def cog_taxonomic_workflow(
        output, resources_directory, n_fastas, tax_file, tax_col, members_df, max_target_seqs=1, evalue=1e-5):
    members_df = members_df.copy()
    members_df.index = members_df.index.astype(str)
    query_taxids = sorted(set(map(normalize_taxid, tax_file[tax_col])))
    selected = {}
    for taxid in query_taxids:
        if not nonempty_query_indices(output, taxid, n_fastas):
            continue
        cogs = members_df.loc[taxid, 'cogs'] if taxid in members_df.index else []
        if isinstance(cogs, str):
            cogs = cogs.split(',')
        selected[taxid] = sorted(set(cog for cog in cogs if cog))
    required_cogs = sorted({cog for cogs in selected.values() for cog in cogs})
    check_cog_tax_database(f'{resources_directory}/smps', f'{resources_directory}/dbs', cogs=required_cogs)
    full_prefix, smp_prefix = prefixes['COG']
    if any(not cogs for cogs in selected.values()):
        validate_regular_database(f'{resources_directory}/smps', f'{resources_directory}/dbs', full_prefix, smp_prefix)
    db_report = pd.DataFrame(columns=['qseqid', 'sseqid', 'Superfamilies', 'Sites', 'Motifs'])
    for taxid, cogs in selected.items():
        indices = nonempty_query_indices(output, taxid, n_fastas)
        # Run RPS-BLAST
        if not cogs:
            timed_message(f'COG: no species-specific model selection for taxid {taxid}; using full {full_prefix} database.')
            with Pool(processes=len(indices)) as p:
                p.starmap(run_rpsblast, [(
                    f'{output}/tmp/tmp_{taxid}_{i}.fasta', f'{output}/asn/COG_{taxid}_{i}_aligned.asn',
                    f'{resources_directory}/dbs/{full_prefix}', '1', max_target_seqs, evalue, 11, False) for i in indices])
        else:
            with Pool(processes=len(indices)) as p:
                p.starmap(run_rpsblast, [(
                    f'{output}/tmp/tmp_{taxid}_{i}.fasta', f'{output}/asn/COG_{taxid}_{i}_aligned.asn',
                    ' '.join([f'{resources_directory}/dbs/{cog}' for cog in cogs]), '1',
                    max_target_seqs, evalue) for i in indices])
        # Shared postprocessing retains per-taxon searches and output names.
        format_blast_reports(output, f'COG_{taxid}', n_fastas, report_runtime=False, indices=indices)
        reports = collect_rpsbproc_reports(
            output, resources_directory, f'COG_{taxid}', n_fastas, evalue, report_runtime=False, indices=indices)
        if len(reports) > 0:
            db_report = pd.concat([db_report, reports])

    db_report.to_csv(f'{output}/rpsbproc/COG_report.tsv', sep='\t')


def taxonomic_workflow(
        output, resources_directory, n_fastas, lineages, all_taxids, db_prefixes, base, hmm_pgap,
        max_target_seqs=1, evalue=1e-5):
    # Normalize a private copy: do not accumulate sentinels in the caller's list.
    hmm_pgap = hmm_pgap.copy()
    hmm_pgap['taxonomic_range'] = hmm_pgap['taxonomic_range'].map(normalize_taxid)
    requested_taxids = list(dict.fromkeys([*map(normalize_taxid, all_taxids), '131567', '0']))
    hmm_pgap_taxids = get_hmm_pgap_taxids(requested_taxids, db_prefixes[base][1], hmm_pgap)
    timed_message(f'{base}: {len(hmm_pgap)} model metadata rows; {len(hmm_pgap_taxids)} matching taxonomic ranges.')
    taxids_with_db = check_tax_databases(
        f'{resources_directory}/smps', f'{resources_directory}/dbs', db_prefixes[base][0], hmm_pgap_taxids,
        hmm_pgap)
    # for proteins with no taxonomy
    validate_regular_database(
        f'{resources_directory}/smps', f'{resources_directory}/dbs', db_prefixes[base][0], db_prefixes[base][1])
    dbs = {taxid: [
        f'{resources_directory}/dbs/{db_prefixes[base][0]}_{parent_taxid}' for parent_taxid in
        dict.fromkeys([*map(normalize_taxid, lineages[taxid]), '0']) if parent_taxid in taxids_with_db] for taxid in lineages.keys()}
    dbs = {**dbs,
           **{'0': [f'{resources_directory}/dbs/{db_prefixes[base][0]}']}}  # no taxonomy is annotated with all
    db_report = pd.DataFrame(columns=['qseqid', 'sseqid', 'Superfamilies', 'Sites', 'Motifs'])
    for taxid in dict.fromkeys([*lineages.keys(), '0']):
        indices = nonempty_query_indices(output, taxid, n_fastas)
        if indices:
            if not dbs[taxid]:
                # Missing metadata coverage is not an empty BLAST database name.
                # Keep the query, explicitly falling back to the full family.
                dbs[taxid] = [f'{resources_directory}/dbs/{db_prefixes[base][0]}']
                timed_message(f'{base}: no taxonomy-specific database for taxid {taxid}; '
                              'using the full family database (unfiltered fallback).')
            # Run RPS-BLAST
            with Pool(processes=len(indices)) as p:
                p.starmap(run_rpsblast, [(
                    f'{output}/tmp/tmp_{taxid}_{i}.fasta', f'{output}/asn/{base}_{taxid}_{i}_aligned.asn',
                    ' '.join(dbs[taxid]), '1', max_target_seqs, evalue, 11, False) for i in indices])
            # Shared postprocessing retains per-taxon searches and output names.
            format_blast_reports(output, f'{base}_{taxid}', n_fastas, report_runtime=False, indices=indices)
            reports = collect_rpsbproc_reports(
                output, resources_directory, f'{base}_{taxid}', n_fastas, evalue, report_runtime=False, indices=indices)
            if len(reports) > 0:
                db_report = pd.concat([db_report, reports])

    db_report.to_csv(f'{output}/rpsbproc/{base}_report.tsv', sep='\t')
