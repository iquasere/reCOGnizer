reCOGnizer 1.13.0: flat Galaxy recipes
====================================

recognizer/ and data_manager_recognizer/ are the two independent Tool Shed
repositories. Upload only those directories, never the large database bundle.
The source is pinned to tag 1.13.0, commit
108e562af14c6b49b834af4f01d460e9ef63d379.

The tagged Python source is shipped inside recognizer/, with explicit pinned
Conda runtime requirements. This deliberately does not require the recognizer
Conda package: at preparation time Bioconda still listed only 1.12.2. The
recognizer_lib/ subfolder is the upstream runtime package, not an additional
Tool Shed repository. The Data Manager needs only Python and BLAST.

All jobs use native --offline. No taxonomy, custom-database, download or build
controls are exposed. A complete seven-family bundle is installed once; users
select which families to search. Resources are accessed through a job-local
symlink so shell commands receive simple paths.

Four small compatibility changes are recorded in upstream-compatibility.patch:
zero hits produce empty output tables instead of an exception; KOG does not run
RPSBPROC (upstream reports explicitly bypass it); Krona uses embedded assets;
BLAST formatter/RPSBPROC stderr reaches the Galaxy log instead of a shared
verbose.log. Search thresholds and selection algorithms are not modified.
The old sequence-column checkbox is omitted: upstream complete_report does not
actually retain that column in the exported tables.

Directory roles
---------------
src/: authoritative shared helper source.
scripts/: assembled preparation helpers plus setup_planemo_tests.py.
reference/: the tagged source and licence; not downloaded or modified during assembly.
assemble.py: copies helpers and builds the pinned runtime with compatibility fixes.
tests/: unit tests and a Linux smoke test; positive.fasta is the upstream CI query
fixture ONLY. No reduced CI reference database is used.
config/: optional examples for a manual installation; unused by Tool Shed installs.
environment.yml: runtime plus Planemo for Linux preparation/testing.

Existing recognizer-preformatted-v1 bundles remain structurally compatible.
recognizer_version in a manifest records preparation provenance, not a rigid
compatibility restriction. File layout, required components and hashes are still
validated. Release-matched resources and a biological positive control remain
necessary: a checksum alone does not establish scientific correctness.

Commands
--------
Run the following on Linux from the reCOGnizer checkout containing galaxy/.
Use a compute allocation for searches and a filesystem with sufficient space.
Do not use --test-run. For each new snapshot choose a new BUNDLE_ID::

    export RECOGNIZER_REPO="$PWD"
    export GALAXY_RECIPE="$RECOGNIZER_REPO/galaxy"
    export BUNDLE_ID="cdd-snapshot-001"
    export BUNDLE_WORK="/scratch/jsequeira/jsequeira/recognizer-bundles/$BUNDLE_ID"
    mkdir -p "$BUNDLE_WORK/tmp"
    export TMPDIR="$BUNDLE_WORK/tmp"
    export PYTHONDONTWRITEBYTECODE=1

    conda env create -f "$GALAXY_RECIPE/environment.yml"
    conda activate recognizer-galaxy-113
    cd "$GALAXY_RECIPE"
    python assemble.py
    python recognizer/recognizer_offline.py --version
    python -m unittest discover -s tests -p 'test_*.py' -v

Create the bundle (skip this block if reusing a validated complete v1 bundle)::

    python scripts/fetch_sources.py --output "$BUNDLE_WORK/sources"
    python scripts/prepare_bundle.py \
      --metadata-dir "$BUNDLE_WORK/sources/metadata" \
      --database-dir "$BUNDLE_WORK/sources/dbs" \
      --provenance "$BUNDLE_WORK/sources/sources.json" \
      --output "$BUNDLE_WORK/bundle" \
      --id "$BUNDLE_ID" --name "CDD validated snapshot 001" \
      --archive "$BUNDLE_WORK/$BUNDLE_ID.tar.gz"
    (cd "$BUNDLE_WORK" && sha256sum -c "$BUNDLE_ID.tar.gz.sha256")

Preparation refuses to overwrite an existing destination. The source URLs for
CDD are moving upstream URLs; sources.json records retrievals and checksums.
fetch_sources checks cdd.info before/after, but this is not a substitute for
verifying that the resulting annotations match the intended CDD release.

Real Linux smoke test, as an unprivileged user, on this newly created bundle::

    chmod -R a-w "$BUNDLE_WORK/bundle"
    python tests/linux_smoke.py \
      --bundle "$BUNDLE_WORK/bundle" --fasta tests/positive.fasta \
      --work "$BUNDLE_WORK/smoke-test" --threads 4 --require-hits

Check the output for expected protein/model associations; --require-hits only
requires at least one result. The test verifies file checksums before and after.

Prepare real-bundle Galaxy tests in disposable copies. This must precede
planemo test of the annotation tool: no production-size database is bundled in
the Tool Shed test-data directory. The source XML contains a positive test with
reference key test-reference; this helper supplies that row and adds positive
Data Manager install/register cases to their portable negative tests::

    python scripts/setup_planemo_tests.py \
      --bundle "$BUNDLE_WORK/bundle" \
      --archive "$BUNDLE_WORK/$BUNDLE_ID.tar.gz" \
      --fasta tests/positive.fasta \
      --output "$BUNDLE_WORK/planemo-tests"

Lint the publishable repositories::

    (cd "$GALAXY_RECIPE/data_manager_recognizer" && planemo lint data_manager/install.xml data_manager/register.xml && planemo shed_lint --tools)
    (cd "$GALAXY_RECIPE/recognizer" && planemo lint recognizer.xml && planemo shed_lint --tools)

Run Galaxy tests against the disposable copies, using a local Galaxy job runner
that can read the specified bundle/archive paths::

    (cd "$BUNDLE_WORK/planemo-tests/data_manager_recognizer" && planemo test --galaxy_branch release_24.2 data_manager/install.xml data_manager/register.xml)
    (cd "$BUNDLE_WORK/planemo-tests/recognizer" && planemo test --galaxy_branch release_24.2 recognizer.xml)

For deployment, also test against your own Galaxy release. Automated tests
check job execution/outputs; they do not prove Data Manager directory movement
and registration. Inspect those interactively in the same disposable checkout::

    cd "$BUNDLE_WORK/planemo-tests/data_manager_recognizer"
    planemo serve --galaxy_branch release_24.2 --port 9090 \
      data_manager/install.xml data_manager/register.xml ../recognizer/recognizer.xml

In Admin > Local Data, run installation using the absolute archive path and the
64-character archive checksum. Confirm files were moved to managed storage and
the registered path is valid. Run the annotation tool with the installed row.
If prior tests populated the Data Manager test-data .loc, clear that disposable
table first or use a fresh test directory/session. Test registration separately
with an empty table: do not add the same ID twice. Existing-path registration
requires the identical mount path on Galaxy workers/inside containers.

Tool Shed publication
---------------------
Configure accounts/API keys in ~/.planemo.yml, outside the repositories::

    planemo config_init

The .shed.yml owner is iquasere; change it if your Tool Shed username differs.
Publish only the original clean recipe directories, NOT planemo-tests copies.
For first publication to Test Tool Shed::

    (cd "$GALAXY_RECIPE/data_manager_recognizer" && planemo shed_create --shed_target testtoolshed && planemo shed_upload --shed_target testtoolshed)
    (cd "$GALAXY_RECIPE/recognizer" && planemo shed_create --shed_target testtoolshed && planemo shed_upload --shed_target testtoolshed)

If repositories already exist, use instead::

    (cd "$GALAXY_RECIPE/data_manager_recognizer" && planemo shed_update --check_diff --shed_target testtoolshed)
    (cd "$GALAXY_RECIPE/recognizer" && planemo shed_update --check_diff --shed_target testtoolshed)

Install both repositories from Test Tool Shed into a development Galaxy and
repeat installation and annotation, verifying Conda dependency resolution.
Only after that succeeds, first publication to the main Tool Shed is::

    (cd "$GALAXY_RECIPE/data_manager_recognizer" && planemo shed_create --shed_target toolshed && planemo shed_upload --shed_target toolshed)
    (cd "$GALAXY_RECIPE/recognizer" && planemo shed_create --shed_target toolshed && planemo shed_upload --shed_target toolshed)

For already-existing main repositories::

    (cd "$GALAXY_RECIPE/data_manager_recognizer" && planemo shed_update --check_diff --shed_target toolshed)
    (cd "$GALAXY_RECIPE/recognizer" && planemo shed_update --check_diff --shed_target toolshed)

Host the archive and .sha256 separately over HTTPS, or use a server-side archive
path for the Data Manager. Tool Shed stores the recipes, not the CDD archive.
Neither installing a recipe nor uploading to Tool Shed installs reference data.

Validation status
-----------------
See VALIDATION.txt for checks actually run during delivery. The above Linux,
Conda solving, Planemo server, full-bundle and Tool Shed operations remain
deployment steps, not operations already performed on your cluster.
