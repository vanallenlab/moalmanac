# Databases: Molecular Oncology Almanac

The Molecular Oncology Almanac uses its corresponding database to identify clinical relevant molecular features that may confer information regarding therapeutic sensitivity, resistance, or prognostic value.

## About the Molecular Oncology Almanac

The Molecular Oncology Almanac attempts to capture the current body of knowledge on how genetic alterations affect clinical actionability. As the field of precision medicine grows, the quantity of research on how specific alterations affect therapeutic response and patient prognosis expands at an increasing rate. The Molecular Oncology Almanac seeks to curate this information from the literature, increasing the abilities of clinicians and researchers alike to rapidly assess the importance of an alteration.

Several other services exist within the Molecular Oncology Almanac ecosystem. See [this repository's docs folder](/docs/) for more information.

## Usage: Formatting the database for use

This method uses a json-based format of the database, which is built using the [database repository](https://github.com/vanallenlab/moalmanac-db) and `create_almanac_db.py`. If MOAlmanac is updated, **please also regenerate [preclinical datasources](../preclinical/)**.

Arguments:

| Argument | Type | Default | Description |
| --- | --- | --- | --- |
| `--config`, `-c` | path | `../../moalmanac/config.ini` | MOAlmanac configuration file |
| `--file`, `-f` | path | none | moalmanac-db json file |
| `--release`, `-r` | string | none | Date of the moalmanac-db release, such as `v.2022-12-01`; should match the release from moalmanac-db |
| `--version`, `-v` | string | none | Database version of the moalmanac-db schema, such as `1.0.0` |

This should be run with this repository's virtual environment enabled.

## Usage: Converting the new (VA-Spec) database for use

moalmanac-db is migrating to a [GA4GH VA-Spec](https://github.com/ga4gh/va-spec) based schema, published as one JSON file per statement in `dereferenced/statements/`. Until the algorithm reads that schema directly, `convert_statements.py` flattens those statements into the legacy `molecular-oncology-almanac.json` format used here.

Required arguments:

| Argument | Type | Description |
| --- | --- | --- |
| `--input`, `-i` | path | moalmanac-db `dereferenced/statements/` directory |
| `--release`, `-r` | string | Date of the moalmanac-db release, such as `v.2026-12-16` |

Optional arguments:

| Argument | Type | Default | Description |
| --- | --- | --- | --- |
| `--legacy`, `-l` | path | none | Older `molecular-oncology-almanac.json`; its non-deprecated records that are not "FDA-Approved" are appended to the output |
| `--version`, `-v` | string | `1.3.0` | Database version of the legacy schema |
| `--config`, `-c` | path | `../../moalmanac/config.ini` | MOAlmanac configuration file |
| `--agencies`, `-a` | path | `agencies.ini` in this directory | ini file toggling agencies on or off |
| `--output`, `-o` | path | `molecular-oncology-almanac.json` | Output file |

Example, run from this directory:

```bash
python convert_statements.py \
    --input ../../../db/dereferenced/statements \
    --legacy ../../tmp/molecular-oncology-almanac.previous.json \
    --release v.2026-12-16
```

### Choosing agencies

[`agencies.ini`](agencies.ini) lists each regulatory agency in moalmanac-db under `[agencies]`, keyed by the abbreviation in its agent id (`agent:org:fda` is `fda`). Set an agency to `on` to include its statements or `off` to leave them out. Every agency found in the statements must be listed, so conversion stops with an error when moalmanac-db adds a new agency. Agency toggles only apply to converted statements, not to records appended with `--legacy`.

```ini
[agencies]
ema = on
fda = on
hc = off
hpra = on
hse = off
```

The legacy format is flat, so information is lost during conversion:

- Only statements with status `Active` are converted.
- A statement with several biomarkers becomes one record per biomarker.
- A therapy group becomes one therapy name delimited by `" + "`. Its therapy strategies are joined the same way, and its therapy type is `Combination therapy` when members differ.
- Biomarkers without a legacy feature type are dropped: protein expression, wild type, homologous recombination deficiency, arm-level copy number, MSI-L, pMMR, translocations without a named gene, and any biomarker required to be absent.
- Microsatellite instability-high and mismatch repair deficient biomarkers both become `MSI-High`.
- Statement strength `Approval` becomes the predictive implication `Regulatory approval`, and `source_type` is the approving agency (FDA, EMA, HC, HSE, HPRA).
- `context`, `nct`, and prognostic fields are left blank. Diseases without an OncoTree mapping have blank `oncotree_term` and `oncotree_code`, except Any solid tumor (`dis:ncit:C132146`), whose `oncotree_term` is `Any solid tumor` as in the legacy format.
- `publication_date` is the latest date the approving agency changed the indication, taken from the statement's contributions by that agency (for example, `agent:org:fda`). Matches with the same evidence tier are ranked by this date. Statements with no contribution from their agency, currently all Health Canada statements and the FDA Keytruda and Mekinist statements, use the source document's publication date instead.

The script prints counts of converted records and dropped biomarkers.
