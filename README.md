# reCOGnizer

A tool for domain-based annotation with databases from the [Conserved Domains Database](https://www.ncbi.nlm.nih.gov/Structure/cdd/cdd.shtml).

* [Features](https://github.com/iquasere/reCOGnizer#features)
* [Installing reCOGnizer](https://github.com/iquasere/reCOGnizer#installing-recognizer)
* [Annotation with reCOGnizer](https://github.com/iquasere/reCOGnizer#annotation-with-recognizer)
* [Output](https://github.com/iquasere/reCOGnizer#output)
* [Other parameters](https://github.com/iquasere/reCOGnizer#other-parameters)
* [Referencing reCOGnizer](https://github.com/iquasere/reCOGnizer#referencing-recognizer)


## Features

reCOGnizer performs domain-based annotation with RPS-BLAST and databases from CDD as reference.
* Reference databases currently implemented: CDD, NCBIfam, Pfam, TIGRFAM, Protein Clusters, SMART, COG and KOG.
* reCOGnizer performs multithread annotation with RPS-BLAST, significantly increasing the speed of annotation.
* After domain assignment to proteins, reCOGnizer converts CDD IDs to the IDs of the respective DBs, and obtains domain descriptions available at CDD.
* Further information is retrieved depending on the database in question:
    * NCBIfam, Pfam, TIGRFAM and Protein Clusters annotations are complemented with taxonomic classifications and EC numbers.
    * SMART annotations are complemented with SMART descriptions.
    * COG and KOG annotations are complemented with COG/KOG categories, EC numbers and KEGG Orthologs.

A detailed representation of reCOGnizer's workflow is presented in Fig. 1.

## Installing reCOGnizer

To install reCOGnizer, simply run: `conda install -c conda-forge -c bioconda recognizer`

## Annotation with reCOGnizer

The simplest way to run reCOGnizer is to just specify the fasta filename and an output directory - though even the output directory is not mandatory.
```
recognizer -f input_file.faa -o output_directory
```

## Output

reCOGnizer takes a FASTA file (of aminoacids, commonly either `.fasta` or `.faa`) as input and produces two main outputs into the output directory:
* ```reCOGnizer_results.tsv``` and ```reCOGnizer_results.xlsx```, tables with the annotations from every database for each protein
* ```cog_quantification.tsv``` and respective Krona representation (Fig. 2), which describes the functional landscape of the proteins in the input file

[![Image Alt Text](resources/krona_plot.png)](https://iquasere.github.io/reCOGnizer)

Fig. 2. Krona plot with the quantification of COGs identified in the simulated dataset used to test [MOSCA](https://github.com/iquasere/MOSCA) and reCOGnizer. Click in the plot to see the interactive version that is outputed by reCOGnizer.

## Using previously gathered taxonomic information

reCOGnizer can make use of taxonomic information by filtering Markov Models for the specific taxa of interest. 
This can be done by providing a file with the taxonomic information of the proteins.
To simulate this, run the following commands, after installing reCOGnizer:
```
git clone https://github.com/iquasere/reCOGnizer.git
cd reCOGnizer/ci
recognizer -f proteomes.fasta --f UPIMAPI_results.tsv --tax-col 'Taxonomic lineage IDs (SPECIES)' --protein-id-col qseqid --species-taxids
```
Running reCOGnizer this way will usually obtain better results, but will likely take much longer to finish.

## reCOGnizer @ Galaxy

reCOGnizer is available in the [Galaxy ToolShed](https://toolshed.g2.bx.psu.edu/repositories/f72e5df9e9653cd0). The Galaxy wrapper supports protein annotation using seven preformatted CDD database families: NCBI Curated, Pfam, SMART, KOG, COG, PRK and TIGR.

The Galaxy wrapper does not expose the taxonomy-filtered workflow. Reference databases are prepared once by an administrator and reused across annotation jobs.

Install both the reCOGnizer tool and its [Galaxy Data Manager](https://toolshed.g2.bx.psu.edu/repositories/c78bfb0e2d4fa4a5) through Galaxy’s administration interface.

### 1. Prepare a reference bundle

Bundle preparation can run on a separate Linux machine. It requires internet access, Python and BLAST+. Allow sufficient disk space for downloaded sources, extracted databases, the assembled bundle and its compressed archive.

Obtain the preparation scripts:

```bash
git clone https://github.com/iquasere/reCOGnizer.git
cd reCOGnizer/galaxy
```

Create a preparation environment:

```bash
conda create -n recognizer-bundle --override-channels -c conda-forge -c bioconda python=3.12 blast=2.16.0
conda activate recognizer-bundle
```

Choose a working directory and a unique snapshot identifier:

```bash
export BUNDLE_ID="cdd-$(date -u +%Y%m%d)-001"
export BUNDLE_WORK="$HOME/recognizer-bundles/$BUNDLE_ID"
mkdir -p "$BUNDLE_WORK"
```

Download the annotation tables and all seven preformatted databases:

```bash
python scripts/fetch_sources.py --output "$BUNDLE_WORK/sources"
```

Build and validate the portable bundle:

```bash
python scripts/prepare_bundle.py \
  --metadata-dir "$BUNDLE_WORK/sources/metadata" \
  --database-dir "$BUNDLE_WORK/sources/dbs" \
  --provenance "$BUNDLE_WORK/sources/sources.json" \
  --output "$BUNDLE_WORK/bundle" \
  --id "$BUNDLE_ID" \
  --name "CDD snapshot $BUNDLE_ID" \
  --archive "$BUNDLE_WORK/$BUNDLE_ID.tar.gz"
```

The preparation script checks the required files, records their checksums and probes the BLAST databases. It produces:

```text
$BUNDLE_WORK/
├── sources/
├── bundle/
│   ├── manifest.json
│   ├── dbs/
│   └── ...annotation tables...
├── <BUNDLE_ID>.tar.gz
└── <BUNDLE_ID>.tar.gz.sha256
```

Keep the archive and checksum together. The manifest records the bundle contents and source provenance.

Use fresh output directories for each preparation run; the scripts refuse to overwrite existing bundles.

### 2. Install or register the bundle

The Data Manager provides **two alternative tools**. Run one of them for a given installation.

#### Option A: Install a reference archive

Use **reCOGnizer reference bundle - install and validate a preformatted reference archive**.

Copy the archive to a location readable by the Data Manager job, or publish it at a direct HTTPS download URL.

Set:

| Parameter | Value |
|---|---|
| Archive location | Local job-filesystem archive or HTTPS URL |
| Absolute archive path / Bundle HTTPS URL | Location of `<BUNDLE_ID>.tar.gz` |
| Expected archive SHA-256 | The 64-character hash from its `.sha256` file |

Display the checksum with:

```bash
cat "$BUNDLE_WORK/$BUNDLE_ID.tar.gz.sha256"
```

Enter only the hash, not the accompanying filename.

The installer verifies the archive checksum, extracts the bundle, validates its contents and returns a reference-table entry. Galaxy then installs the files beneath:

```text
<galaxy_data_manager_data_path>/recognizer/<BUNDLE_ID>
```

#### Option B: Register an existing shared bundle

Use **reCOGnizer existing reference bundle - register a shared or CVMFS bundle without copying it**.

First place the complete unpacked `bundle/` directory in permanent shared storage. Then provide its absolute path, for example:

```text
/mnt/references/recognizer/cdd-20261214-001
```

This directory must contain `manifest.json`, the annotation tables and `dbs/`. A directory containing only BLAST indexes is insufficient.

The registration tool validates the existing bundle and adds its path to Galaxy’s reference table. It does not copy or move files. Keep that path available for all future annotation jobs.

### 3. Run reCOGnizer annotation jobs

Run the **reCOGnizer
annotate protein domains using installed CDD reference databases** tool, which should have the "Installed reference bundle" parameter pre-filled with the bundle ID. All other parameters are self-explanatory.

### Note: multiple configurations are required for Galaxy data managers

[Data Managers](https://training.galaxyproject.org/training-material/topics/dev/tutorials/data-manager-architecture/tutorial.html) require multiple additional configurations. The `galaxy_data_manager_data_path` must be set in `galaxy.yml`, and available in all execution environments (e.g. Galaxy, Pulsar, computing nodes).

If a single server is involved in your Galaxy deployment, probably you'll be fine with not specifying any variables. If you are lost on how to configure Galaxy for reCOGnizer, [raise me a shout](https://github.com/iquasere/reCOGnizer/issues/new/choose).

## reCOGnizer parameters

```
options:
  -h, --help            show this help message and exit
  -f FILE, --file FILE  Fasta file with protein sequences for annotation
  -t THREADS, --threads THREADS
                        Number of threads for reCOGnizer to use [max available]
  --evalue EVALUE       Maximum e-value to report annotations for [1e-3]
  -o OUTPUT, --output OUTPUT
                        Output directory [reCOGnizer_results]
  -dr DOWNLOAD_RESOURCES, --download-resources DOWNLOAD_RESOURCES
                        This parameter is deprecated. Please do not use it [None]
  -rd RESOURCES_DIRECTORY, --resources-directory RESOURCES_DIRECTORY
                        Output directory for storing databases and other resources [~/recognizer_resources]
  -dbs DATABASES, --databases DATABASES
                        Databases to include in functional annotation (comma-separated) [all available]
  --custom-databases    If databases inputted were NOT produced by reCOGnizer [False]. Default databases of reCOGnizer (e.g., COG, TIGRFAM, ...) can't be used simultaneously with custom
                        databases. Use together with the '--databases' parameter.
  -mts MAX_TARGET_SEQS, --max-target-seqs MAX_TARGET_SEQS
                        Number of maximum identifications for each protein [1]
  --keep-spaces         BLAST ignores sequences IDs after the first space. This option changes all spaces to underscores to keep the full IDs.
  --no-output-sequences
                        Protein sequences from the FASTA input will be stored in their own column.
  --no-blast-info       Information from the alignment will be stored in their own columns.
  --output-rpsbproc-cols
                        Output columns obtained with RPSBPROC - 'Superfamilies', 'Sites' and 'Motifs'.
  -sd SKIP_DOWNLOADED, --skip-downloaded SKIP_DOWNLOADED
                        This parameter is deprecated. Please do not use it [None]
  --keep-intermediates  Keep intermediate annotation files generated in reCOGnizer's workflow, i.e., ASN, RPSBPROC and BLAST reports and split FASTA inputs.
  --quiet               Don't output download information, used mainly for CI.
  --debug               Print all commands running in the background, including those of rpsblast and rpsbproc.
  --test-run            This parameter is only appropriate for reCOGnizer's tests on GitHub. Should not be used.
  -v, --version         show program's version number and exit

Taxonomy Arguments:
  --tax-file TAX_FILE   File with taxonomic identification of proteins inputted (TSV). Must have one line per query, query name on first column, taxid on second.
  --protein-id-col PROTEIN_ID_COL
                        Name of column with protein headers as in supplied FASTA file [qseqid]
  --tax-col TAX_COL     Name of column with tax IDs of proteins [Taxonomic identifier (SPECIES)]
  --species-taxids      If tax col contains Tax IDs of species (required for running COG taxonomic)
```

## Referencing reCOGnizer

If you use reCOGnizer, please cite its [publication](https://www.sciencedirect.com/science/article/pii/S2001037022001179).
