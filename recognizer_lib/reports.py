"""
Annotation-table parsing, mappings and result presentation.
"""

from glob import glob
from pathlib import Path
import numpy as np
import os
import pandas as pd
import re
from .common import (
    expand_by_list_column,
    parse_fasta_on_memory,
    run_command,
    run_pipe_command,
    timed_message,
)
from .resources import (
    resolve_resource,
)
from .search import (
    parse_blast,
)
from .taxonomy import (
    get_members_df,
)


def parse_cddid(cddid):
    cddid = pd.read_csv(cddid, sep='\t', header=None)[[0, 1, 3]]
    cddid.columns = ['CDD ID', 'DB ID', 'DB description']
    # cddid['CDD ID'] = [f'CDD:{ide}' for ide in cddid['CDD ID']]    # for now, seems to no longer be required
    return cddid


def parse_whog(whog):
    df = pd.read_csv(whog, sep='\t', usecols=[0, 1, 2], header=None, encoding='ISO 8859-1')
    df.columns = ['DB ID', 'Functional category (letter)', 'product_name']
    df['Functional category (letter)'] = df['Functional category (letter)'].apply(lambda x: [i for i in x])
    df = expand_by_list_column(df, column='Functional category (letter)')
    return df


def parse_kog(kog):
    lines = []
    for line in [line.rstrip('\n') for line in open(kog).readlines() if line.startswith('[')]:
        line = line.split()
        lines.append([line[0][1], line[1], ' '.join(line[2:])])
    df = pd.DataFrame(lines)
    df.columns = ['Functional category (letter)', 'DB ID', 'product_name']
    df['Functional category (letter)'] = df['Functional category (letter)'].apply(lambda x: [i for i in x])
    df = expand_by_list_column(df, column='Functional category (letter)')
    return df


def read_ecmap(fh):
    enzymes = []
    proteins = []
    for line in fh:
        items = line.split("\t")
        m = re.compile(r"EC:[1-6-]\.[0-9-]+\.[0-9-]+\.[0-9-]+").search(items[2])
        try:
            ec = m.group().split(":")[1]
        except AttributeError:
            continue
        member = f"{items[0]}.{items[1]}"
        proteins.append(member)
        enzymes.append(ec)
    return enzymes, proteins


def ecmap(ec_file):
    with open(ec_file) as handler:
        enzymes, proteins = read_ecmap(handler)
    return enzymes, proteins


def read_cogmap(cogmap_handler):
    cogs = []
    proteins = []
    for line in cogmap_handler:
        items = line.split("\t")
        prots = items[-1].split(",")
        cog = [items[1]] * len(prots)
        cogs += cog
        proteins += prots
    return cogs, proteins


def cogmap(file):
    with open(file) as handler:
        cogs, proteins = read_cogmap(handler)
    return cogs, proteins


def determine_cog2ec(map_df, frac=0.5):
    # Group by cog and enzyme to get number of each EC assignment per cog
    map_df_counts = map_df.groupby(["enzyme", "cog"]).count().reset_index()
    map_df_counts.index = map_df_counts.cog
    map_df_counts.drop("cog", axis=1, inplace=True)
    map_df_counts.sort_index(inplace=True)
    # Count total number of proteins per cog
    cog_counts = map_df_counts.groupby(level=0).sum(numeric_only=True)
    # Divide enzyme assignment number by total protein number to get fraction of each assignment
    ecfrac = map_df_counts.protein.div(cog_counts.protein).reset_index()
    # Get index of where fraction is above threshold
    index = ecfrac.loc[ecfrac.protein >= frac].index
    # Return mappings where fraction is above threshold
    return map_df_counts.iloc[index]


def generate_cog2ec_tsv(resources_directory, output):
    timed_message("Generating COG to EC mapping")
    enzymes, proteins = ecmap(f'{resources_directory}/eggnog4.protein_id_conversion.tsv')
    ecmap_df = pd.DataFrame(data={"enzyme": enzymes, "protein": proteins})
    cogs, proteins = cogmap(f'{resources_directory}/NOG.members.tsv')
    cogmap_df = pd.DataFrame(data={"cog": cogs, "protein": proteins})
    map_df = pd.merge(ecmap_df, cogmap_df, left_on="protein", right_on="protein")
    cog2ec_df = determine_cog2ec(map_df)
    cog2ec_df.loc[:, "enzyme"].to_csv(output, sep="\t")


def cog2ec(cogblast, resources_directory, cog2ec_tsv):
    if not os.path.isfile(cog2ec_tsv):
        generate_cog2ec_tsv(resources_directory, cog2ec_tsv)
    cog2ec_df = pd.read_csv(cog2ec_tsv, sep='\t', names=[
        'DB ID', 'ec_number'])          # keep the column name as "ec_number" for compatibility with the other databases
    return pd.merge(cogblast, cog2ec_df, on='DB ID', how='left')


def generate_cog2ko_tsv(resources_directory, output, threshold=0.5):
    timed_message('Generating COG to KO mapping')
    run_pipe_command(
        f"grep -E 'K[0-9]{{5}}$' {resources_directory}/protein.info.v11.0.txt | "
        f"awk '{{if (length($NF) == 6) print $1, $NF}}'", file=f'{resources_directory}/string2ko.ssv')
    run_pipe_command(
        f"""awk '{{if (length($4) == 7) print $1" "$4}}' {resources_directory}/COG.mappings.v11.0.txt""",
        file=f'{resources_directory}/string2cog.ssv')
    df1 = pd.read_csv(f'{resources_directory}/string2ko.ssv', sep=' ', names=['StringDB', 'KO'])
    df2 = pd.read_csv(f'{resources_directory}/string2cog.ssv', sep=' ', names=['StringDB', 'COG'])
    df_merged = pd.merge(df1, df2, on='StringDB', how='inner')
    total_counts = df_merged['COG'].value_counts()
    percentages = df_merged.groupby('COG')['KO'].value_counts() / total_counts
    percentages[percentages > threshold].index.to_frame(index=False).to_csv(output, sep='\t', index=False)
    for file in ['string2ko.ssv', 'string2cog.ssv']:
        os.remove(f'{resources_directory}/{file}')


def cog2ko(cogblast, resources_directory, cog2ko_tsv=None):
    if cog2ko_tsv is None:
        cog2ko_tsv = resolve_resource('cog2ko_recognizer.tsv', resources_directory)
    if not os.path.isfile(cog2ko_tsv):
        generate_cog2ko_tsv(resources_directory, cog2ko_tsv)
    cog2ko_df = pd.read_csv(cog2ko_tsv, sep='\t', names=['DB ID', 'KO'])
    return pd.merge(cogblast, cog2ko_df, on='DB ID', how='left')


def write_table(table, output, out_format='excel', header=True):
    if out_format == 'excel':
        table.to_excel(f'{output}.xlsx', index=False, header=header)
    elif out_format == 'tsv':
        table.to_csv(f'{output}.tsv', index=False, sep='\t', header=header)


def multi_sheet_excel(writer, data, sheet_name='Sheet', max_lines=1000000, index=False):
    if len(data) < max_lines:
        data.to_excel(writer, sheet_name=sheet_name, index=index)
    else:
        j = 1
        for i in range(0, len(data), max_lines):
            data.iloc[i:(i + max_lines)].to_excel(writer, sheet_name=f'{sheet_name} ({j})', index=index)
            j += 1
    return writer


def create_krona_plot(tsv, output=None, print_command=False):
    if output is None:
        output = tsv.replace('.tsv', '.html')
    run_command(f'ktImportText {tsv} -o {output}', print_command=print_command)


def write_cog_categories(data, output_basename):
    # COG categories quantification
    data = data.groupby(
        ['General functional category', 'Functional category', 'product_name', 'DB ID']
    ).size().reset_index().rename(columns={0: 'count'})
    data[['count'] + data.columns.tolist()[:-1]].to_csv(
        f'{output_basename}_quantification.tsv', sep='\t', index=False, header=None)
    create_krona_plot(f'{output_basename}_quantification.tsv', f'{output_basename}_quantification.html')


def load_relational_tables(resources_directory, tax_file=None):
    timed_message('Loading relational tables')
    cddid = parse_cddid(f'{resources_directory}/cddid.tbl')
    cddid['CDD ID'] = cddid['CDD ID'].apply(lambda x: f'CDD:{x}')
    hmm_pgap = pd.read_csv(f'{resources_directory}/hmm_PGAP.tsv', sep='\t', usecols=['source_identifier', 'product_name', 'ec_number', 'taxonomic_range', 'taxonomic_range_name'])
    hmm_pgap['source_identifier'] = [ide.split('.')[0] for ide in hmm_pgap['source_identifier']]
    hmm_pgap['source_identifier'] = hmm_pgap['source_identifier'].str.replace('PF', 'pfam')
    smps = [Path(filename).stem for filename in glob(f'{resources_directory}/smps/*.smp')]
    # Preserve the raw-PSSM subset when supplied; preformatted installations use CDD IDs.
    model_ids = smps if smps else cddid['DB ID']
    hmm_pgap = hmm_pgap[hmm_pgap['source_identifier'].isin(model_ids)]
    hmm_pgap['taxonomic_range'] = hmm_pgap['taxonomic_range'].fillna(0.0).apply(
        lambda x: str(int(x)) if type(x) == float else x)
    fun = pd.read_csv(resolve_resource('fun.tsv', resources_directory, required=True), sep='\t')
    if tax_file is None:
        return cddid, hmm_pgap, fun, None, None
    # this part is just for the taxonomy workflow
    taxonomy_df = pd.read_csv(f'{resources_directory}/taxonomy.tsv', sep='\t', index_col='taxid',
                              dtype={'taxid': str, 'name': str, 'rank': str, 'parent_taxid': str})
    taxonomy_df['parent_taxid'] = taxonomy_df['parent_taxid'].fillna('0').apply(lambda x: x.split('.')[0])
    members_df = get_members_df(resources_directory)
    members_df['cogs'] = members_df['cogs'].apply(lambda x: set(x.split(',')))
    return cddid, hmm_pgap, fun, taxonomy_df, members_df


def add_sequences(file, report):
    fasta = parse_fasta_on_memory(file)
    return pd.merge(report, fasta, left_on='qseqid', right_index=True, how='left')


def get_db_ec(description, suffix=''):
    if type(description) == float:
        return np.nan
    m = re.compile(r"EC:([1-6-]\.[\d-]+\.[\d-]+\.[\d-]+)" + re.escape(suffix)).search(description)
    if m is None:
        return np.nan
    return m.group(1)


def complete_report(report, db, resources_directory, output, hmm_pgap, fun):
    cols = ['qseqid', 'DB ID', 'product_name', 'DB description', 'ec_number', 'KO', 'CDD ID', 'taxonomic_range_name',
            'taxonomic_range', 'Superfamilies', 'Sites', 'Motifs', 'pident', 'length', 'mismatch', 'gapopen',
            'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore']
    if db in ['NCBI_Curated', 'Pfam', 'PRK', 'TIGR']:
        report = pd.merge(report, hmm_pgap, left_on='DB ID', right_on='source_identifier', how='left')
        if db == 'CDD':
            report['ec_number'] = report['DB description'].apply(get_db_ec, suffix=")")
    elif db == 'SMART':
        smart_table = pd.read_csv(
            f'{resources_directory}/descriptions.pl', sep='\t', skiprows=2, names=['DB ID', 'product_name'],
            usecols=[1, 2])
        smart_table['DB ID'] = smart_table['DB ID'].str.replace('SM', 'smart')
        report = pd.merge(report, smart_table, on='DB ID', how='left')
        report['ec_number'] = report['DB description'].apply(get_db_ec)
    elif db == 'KOG':
        cols = [cols[0]] + ['General functional category', 'Functional category'] + cols[1:]
        kog_table = parse_kog(f'{resources_directory}/kog')
        kog_table = pd.merge(kog_table, fun, on='Functional category (letter)', how='left')
        report = pd.merge(report, kog_table, on='DB ID', how='left')
        if len(report) > 0:
            write_cog_categories(report, f'{output}/KOG')
    elif db == 'COG':
        cols = [cols[0]] + ['General functional category', 'Functional category'] + cols[1:]
        cog_table = parse_whog(f'{resources_directory}/cog-20.def.tab')
        cog_table = pd.merge(cog_table, fun, on='Functional category (letter)', how='left')
        report = pd.merge(report, cog_table, on='DB ID', how='left')
        # cog2ec
        report = cog2ec(report, resources_directory, cog2ec_tsv=resolve_resource('cog2ec_recognizer.tsv', resources_directory))
        # cog2ko
        report = cog2ko(report, resources_directory, cog2ko_tsv=resolve_resource('cog2ko_recognizer.tsv', resources_directory))
        if len(report) > 0:
            write_cog_categories(report, f'{output}/COG')
    else:
        return 'Invalid database for retrieving further information!'
    cols = [col for col in cols if col in report.columns]
    return report[cols].rename(columns={'product_name': 'Protein description', 'ec_number': 'EC number'})


def organize_results(
        file, output, resources_directory, databases, hmm_pgap, cddid, fun, no_output_sequences=False,
        include_rpsbproc_cols=False):
    timed_message("Organizing annotation results")
    i = 1
    xlsx_report = pd.ExcelWriter(f'{output}/reCOGnizer_results.xlsx', engine='xlsxwriter')
    all_reports = pd.DataFrame(columns=[
        'qseqid', 'DB ID'])  # intialize with these columns so, if it has no rows, at least it has the columns to groupby
    for db in databases:
        print(f'[{i}/{len(databases)}] Handling {db} annotation')
        i += 1
        len_reports = len(glob(f'{output}/blast/{db}_*_aligned.blast'))
        if len_reports == 0:             # no results
            continue
        run_pipe_command(f'cat {output}/blast/{db}_*_aligned.blast', file=f'{output}/blast/{db}_aligned.blast')
        blast_res = parse_blast(f'{output}/blast/{db}_aligned.blast')
        if db != 'KOG':  # rpsbproc doesn't work with KOG
            rpsbproc_res = pd.read_csv(f'{output}/rpsbproc/{db}_report.tsv', sep='\t', index_col=0)
            if not include_rpsbproc_cols:
                rpsbproc_res.drop(columns=['Superfamilies', 'Sites', 'Motifs'], inplace=True)
            report = pd.merge(rpsbproc_res, blast_res, on=['qseqid', 'sseqid'], how='left')
        else:
            report = blast_res
        report = pd.merge(report, cddid, left_on='sseqid', right_on='CDD ID', how='left')
        if not no_output_sequences:
            report = add_sequences(file, report)  # adding protein sequences if requested
        report = complete_report(report, db, resources_directory, output, hmm_pgap, fun)
        report.drop_duplicates(inplace=True)
        report.to_csv(f'{output}/{db}_report.tsv', sep='\t', index=False)
        if len(report) > 0:
            all_reports = pd.concat([all_reports, report])
        multi_sheet_excel(xlsx_report, report, sheet_name=db)
    if len(all_reports) == 0:
        raise RuntimeError(f"reCOGnizer report is empty! Something likely went haywire!")
    all_reports.sort_values(by=['qseqid', 'DB ID']).to_csv(f'{output}/reCOGnizer_results.tsv', sep='\t', index=False)
    xlsx_report.close()
