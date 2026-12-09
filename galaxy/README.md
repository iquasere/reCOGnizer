Prepare the environment and assemble the recipes:
```
export GALAXY_RECIPE="$PWD/galaxy"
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
```
Create the bundle, or reuse an existing validated v1 bundle and adjust the paths below:
```
python scripts/fetch_sources.py \
  --output "$BUNDLE_WORK/sources"

python scripts/prepare_bundle.py \
  --metadata-dir "$BUNDLE_WORK/sources/metadata" \
  --database-dir "$BUNDLE_WORK/sources/dbs" \
  --provenance "$BUNDLE_WORK/sources/sources.json" \
  --output "$BUNDLE_WORK/bundle" \
  --id "$BUNDLE_ID" \
  --name "CDD validated snapshot 001" \
  --archive "$BUNDLE_WORK/$BUNDLE_ID.tar.gz"

(
  cd "$BUNDLE_WORK"
  sha256sum -c "$BUNDLE_ID.tar.gz.sha256"
)
```
Use new destination directories for each snapshot; preparation refuses to overwrite existing ones.

Run the real annotation smoke test as an unprivileged user, preferably in a compute allocation:
```
chmod -R a-w "$BUNDLE_WORK/bundle"

python tests/linux_smoke.py \
  --bundle "$BUNDLE_WORK/bundle" \
  --fasta tests/positive.fasta \
  --work "$BUNDLE_WORK/smoke-test" \
  --threads 4 \
  --require-hits
```
Inspect the resulting annotations too: `--require-hits` checks for some hits, not every expected biological assignment.

Lint both publishable recipes:
```
(
  cd "$GALAXY_RECIPE/data_manager_recognizer"
  planemo lint data_manager/install.xml data_manager/register.xml
  planemo shed_lint --tools
)

(
  cd "$GALAXY_RECIPE/recognizer"
  planemo lint recognizer.xml
  planemo shed_lint --tools
)
```
Prepare and run Galaxy integration tests. The helper creates disposable recipe copies with your actual bundle paths; it does not put those paths into the publishable recipes.
```
cd "$GALAXY_RECIPE"

python scripts/setup_planemo_tests.py \
  --bundle "$BUNDLE_WORK/bundle" \
  --archive "$BUNDLE_WORK/$BUNDLE_ID.tar.gz" \
  --fasta tests/positive.fasta \
  --output "$BUNDLE_WORK/planemo-tests"

(
  cd "$BUNDLE_WORK/planemo-tests/data_manager_recognizer"
  planemo test --galaxy_branch release_24.2 \
    data_manager/install.xml data_manager/register.xml
)

(
  cd "$BUNDLE_WORK/planemo-tests/recognizer"
  planemo test --galaxy_branch release_24.2 recognizer.xml
)
```
Also test against your deployment’s Galaxy release. Verify Data Manager directory movement and registration interactively:
```
cd "$BUNDLE_WORK/planemo-tests/data_manager_recognizer"

planemo serve --galaxy_branch release_24.2 --port 9090 \
  data_manager/install.xml \
  data_manager/register.xml \
  ../recognizer/recognizer.xml
```
In Admin → Local Data, install the archive using its absolute path and SHA-256. Confirm the registered directory exists, then run the annotation tool against that installed release. Use an empty test table when testing installation/registration; avoid adding the same bundle ID twice.

Publish to Test Tool Shed after those checks pass. Configure your credentials once:
```
planemo config_init
```
Fill in `~/.planemo.yml`; the supplied repository owner is `iquasere`.

For first publication:
```
for recipe in data_manager_recognizer recognizer; do
  (
    cd "$GALAXY_RECIPE/$recipe"
    planemo shed_create --shed_target testtoolshed &&
    planemo shed_upload --shed_target testtoolshed
  )
done
```
Install both repositories from Test Tool Shed into a development Galaxy and repeat installation and annotation. Then publish to the main Tool Shed:
```
for recipe in data_manager_recognizer recognizer; do
  (
    cd "$GALAXY_RECIPE/$recipe"
    planemo shed_create --shed_target toolshed &&
    planemo shed_upload --shed_target toolshed
  )
done
```
For repositories that already exist, use `shed_update` instead of `shed_create`/`shed_upload`, first against Test Tool Shed:
```
for recipe in data_manager_recognizer recognizer; do
  (
    cd "$GALAXY_RECIPE/$recipe"
    planemo shed_update --check_diff --shed_target testtoolshed
  )
done
```
After verification, repeat with `--shed_target toolshed`.