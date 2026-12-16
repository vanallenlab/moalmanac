"""Convert moalmanac-db dereferenced statements into the legacy flat database.

moalmanac-db stores its content as GA4GH VA-Spec statements, one JSON file per
statement in `dereferenced/statements/`. The algorithm still reads the legacy flat
format (`molecular-oncology-almanac.json`). This script flattens the statements
into that format so the algorithm can run on current content. Information is lost:

* statements with several biomarkers become one record per biomarker,
* therapy groups become a single " + " delimited therapy name, and
* biomarkers without a legacy feature type, or required to be absent, are dropped.

Optionally, records from an older legacy database whose predictive implication is
not "FDA-Approved" can be appended, so that evidence not yet in the new database
(clinical, preclinical, inferential, ...) is retained.
"""

import argparse
import collections
import configparser
import pathlib

import create_almanac_db

AGENCIES_SECTION = "agencies"
DEFAULT_AGENCIES_INI = pathlib.Path(__file__).parent / "agencies.ini"
LEGACY_APPROVAL_IMPLICATION = "FDA-Approved"
STATUS_ACTIVE = "Active"
# Diseases without an OncoTree mapping that the legacy format still gave an
# oncotree_term, keyed by disease id
LEGACY_ONCOTREE_TERMS = {
    "dis:ncit:C132146": {"name": "Any solid tumor", "code": ""},
}

STRENGTH_TO_IMPLICATION = {
    "Approval": "Regulatory approval",
}

PREDICATES = {
    "predictsSensitivityTo": {"therapy_sensitivity": 1, "therapy_resistance": ""},
    "predictsResistanceTo": {"therapy_sensitivity": "", "therapy_resistance": 1},
}

COPY_CHANGE_TO_DIRECTION = {
    "gain": "Amplification",
    "loss": "Deletion",
}

VARIANT_EXTENSION_FIELDS = [
    "chromosome",
    "start_position",
    "end_position",
    "reference_allele",
    "alternate_allele",
    "cdna_change",
    "protein_change",
    "variant_annotation",
    "exon",
    "rsid",
]

MSI_HIGH_STATUSES = {
    ("Microsatellite stability", "Microsatellite instability-high (MSI-H)"),
    ("Mismatch repair", "Deficient"),
}

# Biomarker types that have no legacy feature type; these are always dropped.
UNMAPPED_BIOMARKER_TYPES = {
    "Copy number (arm level)",
    "Homologous recombination",
    "Protein expression",
    "Wild type",
}


class Skip(Exception):
    """Raised when a biomarker cannot be represented in the legacy format."""


class BiomarkerConverter:
    """Converts a Cat-VRS categorical variant into legacy feature fields."""

    @classmethod
    def convert(cls, biomarker, feature_types):
        """Converts a biomarker into legacy feature fields.

        Args:
            biomarker (dict): Dereferenced biomarker (CategoricalVariant) record.
            feature_types (dict): Feature type strings from config.ini, keyed as in
                create_almanac_db.generate_feature_type_string_lookup_dictionary.

        Returns:
            dict: Legacy feature fields, including feature_type.

        Raises:
            Skip: If the biomarker has no legacy representation.
            ValueError: If the biomarker type is not recognized.
        """
        extensions = get_extensions(biomarker)
        biomarker_type = extensions["biomarker_type"]
        if biomarker_type in UNMAPPED_BIOMARKER_TYPES:
            raise Skip(biomarker_type)

        converters = {
            "Copy number": cls.copy_number,
            "Gene fusion": cls.gene_fusion,
            "Germline variant": cls.germline_variant,
            "Microsatellite stability": cls.microsatellite,
            "Mismatch repair": cls.microsatellite,
            "Rearrangement": cls.rearrangement,
            "Somatic variant": cls.somatic_variant,
            "Translocation": cls.translocation,
            "Tumor mutational burden": cls.mutational_burden,
        }
        if biomarker_type not in converters:
            raise ValueError(
                f"Unrecognized biomarker type {biomarker_type} for {biomarker['id']}",
            )
        return converters[biomarker_type](biomarker, extensions, feature_types)

    @classmethod
    def copy_number(cls, biomarker, extensions, feature_types):
        """Converts a gene-level copy number biomarker."""
        copy_changes = [
            constraint["copyChange"]
            for constraint in biomarker["constraints"]
            if constraint["type"] == "CopyChangeConstraint"
        ]
        if len(copy_changes) != 1 or copy_changes[0] not in COPY_CHANGE_TO_DIRECTION:
            raise ValueError(f"Unexpected copy change for {biomarker['id']}")
        return {
            "feature_type": feature_types["copy_number_alterations"],
            "gene": cls.get_gene(biomarker),
            "cytoband": blank(extensions.get("cytoband")),
            "direction": COPY_CHANGE_TO_DIRECTION[copy_changes[0]],
        }

    @classmethod
    def gene_fusion(cls, biomarker, extensions, feature_types):
        """Converts a gene fusion biomarker; unspecified partners become blank."""
        genes = [
            element["name"]
            for constraint in biomarker["constraints"]
            if constraint["type"] == "AdjacencyConstraint"
            for element in constraint["adjoinedElements"]
            if element.get("conceptType") == "Gene"
        ]
        if not genes:
            raise Skip("Gene fusion without genes")
        return cls.rearrangement_record(
            feature_types,
            gene1=genes[0],
            gene2=genes[1] if len(genes) > 1 else "",
            rearrangement_type="Fusion",
        )

    @classmethod
    def germline_variant(cls, biomarker, extensions, feature_types):
        """Converts a germline variant biomarker."""
        record = cls.variant_record(biomarker, extensions)
        record["feature_type"] = feature_types["germline_variants"]
        record["pathogenic"] = 1 if extensions.get("requires_pathogenic") else ""
        return record

    @classmethod
    def get_gene(cls, biomarker):
        """Returns the gene symbol from the biomarker's feature context constraint.

        Raises:
            Skip: If the biomarker has no gene.
        """
        genes = [
            constraint["featureContext"]["name"]
            for constraint in biomarker["constraints"]
            if constraint["type"] == "FeatureContextConstraint"
        ]
        if not genes:
            raise Skip(f"{get_extensions(biomarker)['biomarker_type']} without gene")
        return genes[0]

    @classmethod
    def microsatellite(cls, biomarker, extensions, feature_types):
        """Converts MSI-H and dMMR biomarkers to legacy MSI-High."""
        key = (extensions["biomarker_type"], extensions.get("status"))
        if key not in MSI_HIGH_STATUSES:
            raise Skip(f"{key[0]}: {key[1]}")
        return {
            "feature_type": feature_types["microsatellite"],
            "status": "MSI-High",
        }

    @classmethod
    def mutational_burden(cls, biomarker, extensions, feature_types):
        """Converts a tumor mutational burden biomarker."""
        return {
            "feature_type": feature_types["tmb"],
            "classification": blank(extensions.get("classification")),
            "minimum_mutations": blank(extensions.get("minimum_mutations")),
            "mutations_per_mb": blank(
                extensions.get("minimum_mutations_per_megabase"),
            ),
        }

    @classmethod
    def rearrangement(cls, biomarker, extensions, feature_types):
        """Converts a single-gene rearrangement biomarker."""
        return cls.rearrangement_record(
            feature_types,
            gene1=cls.get_gene(biomarker),
            gene2="",
            rearrangement_type="",
        )

    @classmethod
    def rearrangement_record(cls, feature_types, gene1, gene2, rearrangement_type):
        """Builds a legacy rearrangement record."""
        return {
            "feature_type": feature_types["fusions"],
            "gene1": gene1,
            "gene2": gene2,
            "rearrangement_type": rearrangement_type,
            "locus": "",
        }

    @classmethod
    def somatic_variant(cls, biomarker, extensions, feature_types):
        """Converts a somatic variant biomarker."""
        record = cls.variant_record(biomarker, extensions)
        record["feature_type"] = feature_types["somatic_variants"]
        return record

    @classmethod
    def translocation(cls, biomarker, extensions, feature_types):
        """Converts a translocation with a named gene; others are skipped."""
        return cls.rearrangement_record(
            feature_types,
            gene1=cls.get_gene(biomarker),
            gene2="",
            rearrangement_type="Translocation",
        )

    @classmethod
    def variant_record(cls, biomarker, extensions):
        """Builds the shared fields of a legacy somatic or germline variant."""
        record = {"gene": cls.get_gene(biomarker)}
        for field in VARIANT_EXTENSION_FIELDS:
            record[field] = blank(extensions.get(field))
        return record


def blank(value):
    """Returns an empty string for None, otherwise the value unchanged."""
    return "" if value is None else value


def convert_statement(statement, feature_types, dropped):
    """Converts one statement into zero or more legacy records.

    Args:
        statement (dict): Dereferenced statement.
        feature_types (dict): Feature type strings from config.ini.
        dropped (collections.Counter): Counts of dropped biomarkers, updated in place.

    Returns:
        tuple[list[dict], dict]: Legacy records without ids, and the source document.

    Raises:
        ValueError: If the statement uses an unrecognized predicate or strength.
    """
    proposition = statement["proposition"]
    predicate = proposition["predicate"]
    if predicate not in PREDICATES:
        raise ValueError(f"Unrecognized predicate {predicate} in {statement['id']}")
    strength = statement["strength"]["name"]
    if strength not in STRENGTH_TO_IMPLICATION:
        raise ValueError(f"Unrecognized strength {strength} in {statement['id']}")

    document = select_document(statement)
    disease = proposition["conditionQualifier"]
    oncotree = get_oncotree_coding(disease)
    therapies = get_therapies(proposition["objectTherapeutic"])

    assertion = {
        "disease": disease["name"],
        "context": "",
        "oncotree_term": oncotree.get("name", ""),
        "oncotree_code": oncotree.get("code", ""),
        "therapy_name": " + ".join(therapy["name"] for therapy in therapies),
        "therapy_strategy": format_therapy_strategy(therapies),
        "therapy_type": format_therapy_type(therapies),
        **PREDICATES[predicate],
        "favorable_prognosis": "",
        "predictive_implication": STRENGTH_TO_IMPLICATION[strength],
        "description": statement["description"],
        "source_type": get_agency(document).upper(),
        "citation": document["description"],
        "url": document["urls"][0] if document["urls"] else "",
        "doi": blank(document.get("doi")),
        "pmid": blank(document.get("pmid")),
        "nct": "",
        "publication_date": get_publication_date(statement, document),
        "last_updated": max(
            contribution["date"] for contribution in statement["contributions"]
        ),
        "_deprecated": False,
        "therapy_name_mappings": [
            {"coding": therapy["primaryCoding"], "relation": "exactMatch"}
            for therapy in therapies
        ],
    }

    records = []
    seen = set()
    for criterion in get_extensions(proposition)["biomarkers"]:
        biomarker = criterion["subject"]
        if not criterion["present"]:
            dropped["Absent biomarker (present = false)"] += 1
            continue
        try:
            feature = BiomarkerConverter.convert(biomarker, feature_types)
        except Skip as reason:
            dropped[str(reason)] += 1
            continue
        key = tuple(sorted(feature.items()))
        if key in seen:
            continue
        seen.add(key)
        records.append({**feature, **assertion})
    return records, document


def convert_statements(statements, feature_types, config, agencies):
    """Converts statements into legacy records with sequential ids.

    Args:
        statements (list[dict]): Dereferenced statements.
        feature_types (dict): Feature type strings from config.ini.
        config (configparser.ConfigParser): MOAlmanac config.ini.
        agencies (dict[str, bool]): Agency abbreviation to whether it is included.

    Returns:
        tuple[list[dict], collections.Counter, collections.Counter,
            collections.Counter]: Legacy records, counts of skipped statements by
            status, counts of skipped statements by agency, and counts of dropped
            biomarkers.

    Raises:
        ValueError: If a statement's agency is not listed in agencies.
    """
    skipped_status = collections.Counter()
    skipped_agency = collections.Counter()
    dropped = collections.Counter()
    records = []
    source_ids = {}
    for statement in statements:
        status = get_extensions(statement).get("status")
        if status != STATUS_ACTIVE:
            skipped_status[status] += 1
            continue
        agency = get_agency(select_document(statement))
        if agency not in agencies:
            raise ValueError(
                f"Agency '{agency}' of {statement['id']} is not listed in the "
                "agencies ini file; add it with 'on' or 'off'",
            )
        if not agencies[agency]:
            skipped_agency[agency] += 1
            continue
        statement_records, document = convert_statement(
            statement,
            feature_types,
            dropped,
        )
        source_id = source_ids.setdefault(document["id"], len(source_ids) + 1)
        for record in statement_records:
            record["assertion_id"] = len(records) + 1
            record["feature_id"] = len(records) + 1
            record["source_id"] = source_id
            create_almanac_db.check_format(record, config)
            record["feature_display"] = create_almanac_db.DisplayAlteration.generate(
                record,
                config,
            )
            records.append(record)
    return records, skipped_status, skipped_agency, dropped


def format_therapy_strategy(therapies):
    """Joins therapy strategies with " + ", removing duplicates in order."""
    strategies = []
    for therapy in therapies:
        value = get_extensions(therapy).get("therapy_strategy") or []
        if isinstance(value, str):
            value = [value]
        strategy = ", ".join(value)
        if strategy and strategy not in strategies:
            strategies.append(strategy)
    return " + ".join(strategies)


def format_therapy_type(therapies):
    """Returns the shared therapy type, or "Combination therapy" if they differ."""
    types = {
        get_extensions(therapy).get("therapy_type")
        for therapy in therapies
        if get_extensions(therapy).get("therapy_type")
    }
    if not types:
        return ""
    if len(types) == 1:
        return types.pop()
    return "Combination therapy"


def get_agency(document):
    """Returns the lowercase agency abbreviation of a document's publishing agent.

    For example, agent:org:fda becomes fda.
    """
    return get_extensions(document)["agent"]["id"].split(":")[-1].lower()


def get_extensions(record):
    """Returns a record's extensions as a name to value dictionary."""
    return {
        extension["name"]: extension["value"]
        for extension in record.get("extensions") or []
    }


def get_oncotree_coding(disease):
    """Returns the disease's OncoTree coding, or an empty dictionary.

    A disease without an OncoTree mapping uses its entry in LEGACY_ONCOTREE_TERMS
    if it has one, such as "Any solid tumor" for dis:ncit:C132146.
    """
    for mapping in disease.get("mappings") or []:
        if "oncotree" in mapping["coding"]["system"]:
            return mapping["coding"]
    return LEGACY_ONCOTREE_TERMS.get(disease.get("id"), {})


def get_publication_date(statement, document):
    """Returns the date the publishing agency last modified the statement's indication.

    This is the latest date among the statement's contributions from the agency
    that published the document (for example, agent:org:fda). If the agency has no
    contributions, the document's publication date is used instead.

    Args:
        statement (dict): Dereferenced statement.
        document (dict): The statement's selected source document.

    Returns:
        str: ISO 8601 date, or "" if neither date is available.
    """
    agent_id = get_extensions(document)["agent"]["id"]
    dates = [
        contribution["date"]
        for contribution in statement.get("contributions") or []
        if contribution["contributor"]["id"] == agent_id and contribution.get("date")
    ]
    if dates:
        return max(dates)
    return blank(get_extensions(document).get("publication_date"))


def get_therapies(therapeutic):
    """Returns the list of therapies for a therapy or therapy group."""
    if "therapies" in therapeutic:
        if therapeutic.get("membershipOperator") != "AND":
            raise ValueError(
                f"Unexpected membership operator for {therapeutic['id']}",
            )
        return therapeutic["therapies"]
    return [therapeutic]


def load_agencies(file_path):
    """Loads agency toggles from an ini file's [agencies] section.

    Args:
        file_path (str | pathlib.Path): Path to the agencies ini file.

    Returns:
        dict[str, bool]: Agency abbreviation to whether it is included.

    Raises:
        FileNotFoundError: If the file does not exist.
        ValueError: If the [agencies] section is missing or a value is not on/off.
    """
    path = pathlib.Path(file_path)
    if not path.is_file():
        raise FileNotFoundError(f"Agencies ini file not found: {path}")
    parser = configparser.ConfigParser()
    parser.read(path)
    if AGENCIES_SECTION not in parser:
        raise ValueError(f"{path} has no [{AGENCIES_SECTION}] section")
    section = parser[AGENCIES_SECTION]
    return {agency.lower(): section.getboolean(agency) for agency in section}


def load_legacy_records(file_path, start_ids):
    """Loads non-FDA-Approved, non-deprecated records from a legacy database.

    Args:
        file_path (str): Path to an older molecular-oncology-almanac.json.
        start_ids (dict): Largest id already used, keyed by id field name.

    Returns:
        list[dict]: Legacy records with ids offset past start_ids.
    """
    content = create_almanac_db.load_json(file_path)["content"]
    records = []
    for record in content:
        if record.get("_deprecated"):
            continue
        if record["predictive_implication"] == LEGACY_APPROVAL_IMPLICATION:
            continue
        record = dict(record)
        for field, offset in start_ids.items():
            record[field] = record[field] + offset
        records.append(record)
    return records


def load_statements(directory):
    """Loads every statement JSON file in a directory, sorted by file name."""
    paths = sorted(pathlib.Path(directory).glob("*.json"))
    if not paths:
        raise FileNotFoundError(f"No statement JSON files found in {directory}")
    return [create_almanac_db.load_json(path) for path in paths]


def select_document(statement):
    """Returns the statement's most recently published document."""
    documents = statement["reportedIn"]
    return max(
        documents,
        key=lambda document: get_extensions(document).get("publication_date") or "",
    )


def main(input_directory, release, version, config, output, agencies, legacy=None):
    """Converts statements, optionally appends legacy records, and writes the db.

    Args:
        input_directory (str): Path to moalmanac-db dereferenced/statements/.
        release (str): Database release, e.g. v.2026-12-16.
        version (str): Database schema version.
        config (configparser.ConfigParser): MOAlmanac config.ini.
        output (str): Output JSON path.
        agencies (dict[str, bool]): Agency abbreviation to whether it is included.
        legacy (str | None): Optional older legacy database to append records from.
    """
    feature_types = create_almanac_db.generate_feature_type_string_lookup_dictionary(
        config,
    )
    statements = load_statements(input_directory)
    records, skipped_status, skipped_agency, dropped = convert_statements(
        statements,
        feature_types,
        config,
        agencies,
    )
    converted_count = len(records)

    legacy_records = []
    if legacy:
        start_ids = {
            field: max((record[field] for record in records), default=0)
            for field in ["assertion_id", "feature_id", "source_id"]
        }
        legacy_records = load_legacy_records(legacy, start_ids)
        records.extend(legacy_records)

    db = create_almanac_db.initialize()
    db["release"] = release
    db["version"] = version
    db["genes"] = create_almanac_db.extract_genes(records)
    db["content"] = records
    create_almanac_db.write_json(output, db)

    print(f"Statements read: {len(statements)}")
    for status, count in sorted(skipped_status.items()):
        print(f"  skipped, status {status}: {count}")
    for agency, count in sorted(skipped_agency.items()):
        print(f"  skipped, agency {agency.upper()} turned off: {count}")
    print(f"Records converted from statements: {converted_count}")
    feature_counts = collections.Counter(
        record["feature_type"] for record in records[:converted_count]
    )
    for feature_type, count in feature_counts.most_common():
        print(f"  {feature_type}: {count}")
    print("Biomarkers dropped:")
    for reason, count in dropped.most_common():
        print(f"  {reason}: {count}")
    if legacy:
        legacy_counts = collections.Counter(
            record["predictive_implication"] for record in legacy_records
        )
        print(f"Legacy records appended from {legacy}: {len(legacy_records)}")
        for implication, count in legacy_counts.most_common():
            print(f"  {implication}: {count}")
    print(f"Genes: {len(db['genes'])}")
    print(f"Total records written to {output}: {len(records)}")


if __name__ == "__main__":
    arg_parser = argparse.ArgumentParser(
        prog="Convert moalmanac-db statements",
        description=(
            "Flattens moalmanac-db dereferenced statements into the legacy "
            "molecular-oncology-almanac.json format used by the algorithm"
        ),
    )
    arg_parser.add_argument(
        "--input",
        "-i",
        required=True,
        help="Path to moalmanac-db dereferenced/statements/ directory",
    )
    arg_parser.add_argument(
        "--legacy",
        "-l",
        default=None,
        help=(
            "Optional older molecular-oncology-almanac.json; its non-deprecated "
            f"records not labeled {LEGACY_APPROVAL_IMPLICATION} are appended"
        ),
    )
    arg_parser.add_argument(
        "--release",
        "-r",
        required=True,
        help="Database content release; e.g. v.2026-12-16",
    )
    arg_parser.add_argument(
        "--version",
        "-v",
        default="1.3.0",
        help="Database schema version; e.g. 1.3.0",
    )
    arg_parser.add_argument(
        "--config",
        "-c",
        default="../../moalmanac/config.ini",
        help="MOAlmanac configuration file",
    )
    arg_parser.add_argument(
        "--agencies",
        "-a",
        default=DEFAULT_AGENCIES_INI,
        help="Ini file toggling which agencies are included, agencies.ini by default",
    )
    arg_parser.add_argument(
        "--output",
        "-o",
        default="molecular-oncology-almanac.json",
        help="Output file path",
    )
    args = arg_parser.parse_args()

    main(
        input_directory=args.input,
        release=args.release,
        version=args.version,
        config=create_almanac_db.load_config(args.config),
        output=args.output,
        agencies=load_agencies(args.agencies),
        legacy=args.legacy,
    )
