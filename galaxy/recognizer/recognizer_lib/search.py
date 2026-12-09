"""
Search executables and shared alignment postprocessing.
"""

from multiprocessing import Pool
import os
import pandas as pd
from .common import (
    expand_by_list_column,
    run_pipe_command,
    timed_message,
)
from .databases import (
    is_db_good,
    validate_regular_database,
)


def run_rpsblast(query, output, reference, threads='0', max_target_seqs=1, evalue=1e-2, outfmt=11, report_runtime=True):
    if not reference or not reference.strip():
        raise ValueError(f'No RPS-BLAST database was selected for query {query}')
    # This run_command is different because of reference, which can't be split by space
    bash_command = (
        f'rpsblast -query {query} -db "{reference}" -out {output} -outfmt {outfmt} -num_threads {threads} '
        f'-max_target_seqs {max_target_seqs} -evalue {evalue}')
    run_pipe_command(bash_command, report_runtime=report_runtime)


def parse_blast(file):
    blast_cols = [
        'qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen', 'qstart', 'qend', 'sstart', 'send', 'evalue',
        'bitscore']
    if os.stat(file).st_size != 0:
        blast = pd.read_csv(file, sep='\t', header=None)
        blast.columns = blast_cols
        return blast
    return pd.DataFrame(columns=blast_cols)


def run_rpsbproc(asn_report, resources_directory, evalue, report_runtime=True):
    # KOG reports use BLAST directly; upstream reporting explicitly excludes KOG.
    if os.path.basename(asn_report).startswith('KOG_'):
        return
    run_pipe_command(
        f'rpsbproc -i {asn_report} -o {asn_report.replace("asn", "rpsbproc")} -d {resources_directory} -e {evalue} '
        f'-m rep -f -t both', report_runtime=report_runtime)


def parse_rpsbproc_section(handler, line, section_name, i):
    data = []
    if line.startswith(section_name):
        line = next(handler)
        while not line.startswith(f'END{section_name}'):
            data.append(line.rstrip('\n').split('\t')[i])
            line = next(handler)
        line = next(handler)
    return list(set(data)), line


def parse_rpsbproc(file):
    file = open(file)
    result = []
    try:
        line = [next(file) for i in range(3)][-1]
    except StopIteration:
        return result
    while line.startswith('#'):  # skip first section
        line = next(file)
    line = next(file, None)
    if line is None:
        return result
    while not line.startswith('ENDDATA'):
        line = next(file)
        while not line.startswith('ENDSESSION'):
            query = line.rstrip('\n').split('\t')[4]
            domains, superfamilies, sites, motifs = [], [], [], []
            line = next(file)
            while not line.startswith('ENDQUERY'):
                domains, line = parse_rpsbproc_section(file, line, 'DOMAINS', 3)
                superfamilies, line = parse_rpsbproc_section(file, line, 'SUPERFAMILIES', 3)
                sites, line = parse_rpsbproc_section(file, line, 'SITES', 7)
                motifs, line = parse_rpsbproc_section(file, line, 'MOTIFS', 5)
            result.append([query, domains, superfamilies, sites, motifs])
            line = next(file)
        line = next(file)
    result = pd.DataFrame(result, columns=['qseqid', 'sseqid', 'Superfamilies', 'Sites', 'Motifs'])
    return result


def run_blast_formatter(archive, output, outfmt='6', report_runtime=True):
    run_pipe_command(
        f'blast_formatter -archive {archive} -outfmt {outfmt} -out {output}',
        report_runtime=report_runtime)


def get_rpsbproc_info(rpsbproc_report):
    if not os.path.isfile(rpsbproc_report):
        return pd.DataFrame(columns=['qseqid', 'sseqid', 'Superfamilies', 'Sites', 'Motifs'])
    rpsbproc_report = parse_rpsbproc(rpsbproc_report)
    if len(rpsbproc_report) > 0:
        for col in rpsbproc_report.columns.tolist()[2:]:  # exclude 'qseqid' and 'sseqid'
            rpsbproc_report[col] = rpsbproc_report[col].apply(','.join)
        rpsbproc_report = expand_by_list_column(rpsbproc_report, column='sseqid')
        rpsbproc_report.index = rpsbproc_report.index.astype(str)
        rpsbproc_report.sseqid = rpsbproc_report.sseqid.apply(lambda x: f'CDD:{x}')
        return rpsbproc_report
    else:
        return pd.DataFrame(columns=['qseqid', 'sseqid', 'Superfamilies', 'Sites', 'Motifs'])


def custom_database_workflow(output, databases, threads=15, max_target_seqs=1, evalue=1e-3):
    for db in databases:
        if not is_db_good(db):
            exit('Some inputted custom database was not valid!')
    timed_message('Running annotation with RPS-BLAST and inputted database(s) as reference.')
    with Pool(processes=threads) as p:
        p.starmap(run_rpsblast, [(
            f'{output}/tmp/tmp_{i}.fasta', f'{output}/blast/{i}_aligned.blast', ' '.join(databases), '1',
            max_target_seqs, evalue, 6) for i in range(threads)])
    result = pd.DataFrame()
    for i in range(threads):
        if os.path.isfile(f'{output}/blast/{i}_aligned.blast'):
            result = pd.concat([result, parse_blast(f'{output}/blast/{i}_aligned.blast')])
    result.to_csv(f'{output}/reCOGnizer_results.tsv', sep='\t', index=False)
    result.to_excel(f'{output}/reCOGnizer_results.xlsx', index=False)


def multiprocess_workflow(output, resources_directory, n_fastas, db_prefixes, base, max_target_seqs=5, evalue=0.01, allow_build=True):
    validate_regular_database(
        f'{resources_directory}/smps', f'{resources_directory}/dbs', db_prefixes[base][0],
        db_prefixes[base][1], allow_build=allow_build)

    # Run RPS-BLAST
    with Pool(processes=n_fastas) as p:
        p.starmap(run_rpsblast, [(
            f'{output}/tmp/tmp_{i}.fasta', f'{output}/asn/{base}_{i}_aligned.asn',
            f'{resources_directory}/dbs/{db_prefixes[base][0]}', '1',
            max_target_seqs, evalue) for i in range(n_fastas)])
    format_blast_reports(output, base, n_fastas)
    run_pipe_command(f'cat {output}/blast/{base}_*_aligned.blast', file=f'{output}/blast/{base}_aligned.blast')
    db_report = collect_rpsbproc_reports(output, resources_directory, base, n_fastas, evalue)

    db_report.to_csv(f'{output}/rpsbproc/{base}_report.tsv', sep='\t')


def nonempty_query_indices(output, taxid, n_fastas):
    """Select populated shards produced by the FASTA splitter."""
    return [i for i in range(n_fastas)
            if os.path.isfile(f'{output}/tmp/tmp_{taxid}_{i}.fasta')
            and os.path.getsize(f'{output}/tmp/tmp_{taxid}_{i}.fasta') > 0]


def format_blast_reports(output, report_prefix, n_fastas, report_runtime=True, indices=None):
    indices = range(n_fastas) if indices is None else list(indices)
    if not indices:
        return
    with Pool(processes=min(n_fastas, len(indices))) as p:
        p.starmap(run_blast_formatter, [(
            f'{output}/asn/{report_prefix}_{i}_aligned.asn',
            f'{output}/blast/{report_prefix}_{i}_aligned.blast', '6', report_runtime)
            for i in indices
            if os.path.isfile(f'{output}/asn/{report_prefix}_{i}_aligned.asn')])


def collect_rpsbproc_reports(output, resources_directory, report_prefix, n_fastas, evalue, report_runtime=True, indices=None):
    indices = range(n_fastas) if indices is None else list(indices)
    if not indices:
        return pd.DataFrame(columns=['qseqid', 'sseqid', 'Superfamilies', 'Sites', 'Motifs'])
    with Pool(processes=min(n_fastas, len(indices))) as p:
        p.starmap(run_rpsbproc, [(
            f'{output}/asn/{report_prefix}_{i}_aligned.asn', resources_directory, evalue, report_runtime)
            for i in indices
            if os.path.isfile(f'{output}/asn/{report_prefix}_{i}_aligned.asn')])
    db_report = pd.DataFrame(columns=['qseqid', 'sseqid', 'Superfamilies', 'Sites', 'Motifs'])
    for i in indices:
        report = f'{output}/rpsbproc/{report_prefix}_{i}_aligned.rpsbproc'
        if os.path.isfile(report):
            parsed = get_rpsbproc_info(report)
            if len(parsed) > 0:
                db_report = pd.concat([db_report, parsed])
    return db_report
