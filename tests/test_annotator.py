import operator as op
import typing
from pathlib import Path

import pandas as pd
import pytest
import scipy.stats as stats
from annotator import ACMG
from annotator import Almanac
from annotator import Annotator
from annotator import ExAC
from annotator import OverlapValidation
from annotator import PreclinicalEfficacy
from features import Features
from investigator import SensitivityDictionary

from datasources import Preclinical as datasources_Preclinical

TEST_DIR = Path(__file__).parent
ROOT = TEST_DIR.parent / "datasources"


class TestAnnotator:
    def test_compare_ids_true_index(self):
        df1 = pd.DataFrame(
            {"chromosome": [1, 2, 3], "reference_allele": ["C", "A", "T"]},
        )
        df2 = pd.DataFrame(
            {"chromosome": [1, 2, 3], "reference_allele": ["C", "G", "T"]},
        )
        id1 = Annotator.create_id(df1, ["chromosome", "reference_allele"])
        id2 = Annotator.create_id(df2, ["chromosome", "reference_allele"])
        result = Annotator.compare_ids_true_index(id1, id2)
        assert result.tolist() == [0, 2]

    def test_create_id(self):
        df = pd.DataFrame(
            {"chromosome": [1, 2, 3], "reference_allele": ["C", "A", "T"]},
        )
        id1 = Annotator.create_id(df, ["chromosome"])
        id2 = Annotator.create_id(df, ["chromosome", "reference_allele"])
        assert id1.tolist() == ["1", "2", "3"]
        assert id2.tolist() == ["1_C", "2_A", "3_T"]

    def test_create_id_series(self):
        df = pd.Series({"gene_name": "TP53", "chromosome": 1, "start_position": 100})
        id1 = Annotator.create_id_series(
            df,
            ["gene_name", "chromosome", "start_position"],
        )
        id2 = Annotator.create_id_series(df, ["gene_name"])
        id3 = Annotator.create_id_series(df, ["chromosome"])
        assert id1 == "TP53_1_100"
        assert id2 == "TP53"
        assert id3 == "1"

    def test_preallocate_bin(self):
        index = [0, 1, 5, 7]
        column_list = "Column"
        series = pd.Series(0, name=column_list, index=index)
        result = Annotator.preallocate_bin(column_list, index)
        assert series.equals(result)

    def test_preallocate_empty_columns(self):
        index = [0, 1, 5, 7]
        columns = ["Column1", "Column2", "Column3"]
        dataframe1 = pd.DataFrame(None, index=index, columns=columns)
        dataframe2 = pd.DataFrame(None, index=index, columns=columns[0:2])
        result = Annotator.preallocate_empty_columns(dataframe2, [columns[2]])
        assert dataframe1.equals(result)


class TestACMG:
    def test_annotate(self):
        gene = ACMG.gene
        bin_name = ACMG.bin_name
        df = pd.DataFrame({gene: ["TP53", "FOO", "PMS2", "TSC1", "AR"]})

        dbs = {"acmg_handle": ROOT / "acmg" / "acmg.secondaryfindings.v3.txt"}

        annotated = ACMG.annotate(df, dbs)
        expected_result = pd.Series([1, 0, 1, 1, 0], name=bin_name)
        assert annotated[bin_name].equals(expected_result)


class TestAlmanac:
    def test_extract_values_from_list_of_dicts(self):
        dict1 = {"A": 0, "B": 1, "C": 2}
        dict2 = {"A": 1, "B": 2, "C": 3}
        list_dicts = [dict1, dict2]
        for key, value in [("A", 1), ("B", 3), ("C", 5)]:
            values = Almanac.extract_values_from_list_of_dicts(key, list_dicts)
            assert value == sum(values)

    def test_select_better_fusion_match(self):
        list_of_dictionaries = [
            {"bin": -1, "a": 1},
            {"bin": 0, "a": 2},
            {"bin": 1, "a": 3},
            {"bin": 1, "a": 4},
        ]
        better_match = Almanac.select_better_fusion_match(list_of_dictionaries)
        assert better_match["bin"] == 1

    def test_sort_and_subset_matches(self):
        implication_map = Almanac.implication_map
        publication_date = Almanac.publication_date

        table = pd.DataFrame(
            [
                {
                    implication_map: 1,
                    publication_date: 0,
                    "last_updated": 0,
                    "label": "a",
                },
                {
                    implication_map: 2,
                    publication_date: 0,
                    "last_updated": 0,
                    "label": "b",
                },
                {
                    implication_map: 2,
                    publication_date: 1,
                    "last_updated": 0,
                    "label": "c",
                },
                {
                    implication_map: 0,
                    publication_date: 0,
                    "last_updated": 0,
                    "label": "d",
                },
                {
                    implication_map: 2,
                    publication_date: 1,
                    "last_updated": 0,
                    "label": "e",
                },
            ],
        )

        # Each record maps an index of `table` to whether that row matched
        records1 = pd.Series({0: True, 1: True, 2: True, 3: False, 4: False})
        records2 = pd.Series({0: False, 1: False, 2: False, 3: True, 4: True})
        records3 = pd.Series({0: False, 1: False, 2: False, 3: False, 4: False})
        assert (
            Almanac.sort_and_subset_matches(table, records1, records2)[0]["label"]
            == "c"
        )
        assert (
            Almanac.sort_and_subset_matches(table, records3, records2)[0]["label"]
            == "e"
        )

    def test_sort_dictionary_as_dataframe(self):
        records = [
            {"A": 0, "B": 3, "C": 1},
            {"A": 1, "B": 2, "C": 0},
            {"A": 2, "B": 1, "C": 2},
        ]
        result1 = Almanac.sort_dictionary_as_dataframe(
            records,
            ["A", "B", "C"],
            [True, True, True],
        )
        result2 = Almanac.sort_dictionary_as_dataframe(
            records,
            ["A", "B", "C"],
            [False, False, False],
        )
        result3 = Almanac.sort_dictionary_as_dataframe(
            records,
            ["C", "B", "A"],
            [True, True, False],
        )
        answer1 = [
            {"A": 0, "B": 3, "C": 1},
            {"A": 1, "B": 2, "C": 0},
            {"A": 2, "B": 1, "C": 2},
        ]
        answer2 = [
            {"A": 2, "B": 1, "C": 2},
            {"A": 1, "B": 2, "C": 0},
            {"A": 0, "B": 3, "C": 1},
        ]
        answer3 = [
            {"A": 1, "B": 2, "C": 0},
            {"A": 0, "B": 3, "C": 1},
            {"A": 2, "B": 1, "C": 2},
        ]
        for answer, result in [
            (answer1, result1),
            (answer2, result2),
            (answer3, result3),
        ]:
            assert answer == result

    def test_subset_dataframe_by_condition(self):
        df = pd.DataFrame({"A": [-1, 0, 1, 2], "B": ["cat", "dog", "car", "dare"]})
        for answer, condition in [
            ([2, 3], df["A"].gt(0)),
            ([0, 1], df["A"].le(0)),
            ([0, 2, 3], df["B"].str.contains("a")),
            ([0, 2], df["B"].str.contains("ca")),
            ([1, 3], df["B"].str.contains("d")),
            ([1], df["B"].str.match("dog")),
        ]:
            assert answer == list(df[condition].index)

    def test_subset_list_of_dictionaries(self):
        list_of_dicts = [
            {"bin": -1, "a": 1},
            {"bin": 0, "a": 2},
            {"bin": 1, "a": 3},
            {"bin": 1, "a": 4},
        ]
        result1 = Almanac.subset_list_of_dictionaries(list_of_dicts, "bin", op.gt, 0)
        result2 = Almanac.subset_list_of_dictionaries(list_of_dicts, "bin", op.le, 0)
        result3 = Almanac.subset_list_of_dictionaries(list_of_dicts, "a", op.ge, 2)
        answer1 = [{"bin": 1, "a": 3}, {"bin": 1, "a": 4}]
        answer2 = [{"bin": -1, "a": 1}, {"bin": 0, "a": 2}]
        answer3 = [{"bin": 0, "a": 2}, {"bin": 1, "a": 3}, {"bin": 1, "a": 4}]

        for answer, result in [
            (answer1, result1),
            (answer2, result2),
            (answer3, result3),
        ]:
            assert answer == result

    def test_return_best_evidence_level(self):
        implication_map = Almanac.implication_map
        list_of_dicts1 = [
            {implication_map: 1},
            {implication_map: 3},
            {implication_map: 2},
            {implication_map: 1},
        ]
        list_of_dicts2 = [
            {implication_map: 4},
            {implication_map: 4},
            {implication_map: 3},
            {implication_map: 1},
        ]
        list_of_dicts3 = []
        assert Almanac.return_best_evidence_level(list_of_dicts1, list_of_dicts2) == 3
        assert Almanac.return_best_evidence_level(list_of_dicts2, list_of_dicts1) == 4
        assert Almanac.return_best_evidence_level(list_of_dicts1, list_of_dicts3) == 3
        assert Almanac.return_best_evidence_level(list_of_dicts3, list_of_dicts1) == 3

    def test_update_series_with_best_match(self):
        matches = [
            {
                "gene": "ABL1",
                "chromosome": "9",
                "start_position": "133747580",
                "end_position": "133747580",
                "reference_allele": "C",
                "alternate_allele": "T",
                "cdna_change": "c.944C>T",
                "protein_change": "p.T315I",
                "variant_annotation": "Missense",
                "exon": "5",
                "rsid": "",
                "disease": "Chronic Myeloid Leukemia",
                "context": "",
                "oncotree_term": "Chronic Myelogenous Leukemia",
                "oncotree_code": "CML",
                "therapy_name": "Imatinib",
                "therapy_strategy": "BCR-ABL inhibition",
                "therapy_type": "Targeted therapy",
                "therapy_sensitivity": "",
                "therapy_resistance": "1",
                "favorable_prognosis": "",
                "predictive_implication": "Preclinical",
                "description": "the quick fox caught the hen",
                "preferred_assertion": "",
                "source_type": "Journal",
                "citation": "peer reviewed",
                "url": "https://doi.org/10.1126/science.1062538",
                "doi": "10.1126/science.1062538",
                "pmid": "11423618",
                "nct": "",
                "last_updated": "6/13/19",
                "feature_display": "ABL1 p.T315I (Missense)",
                "predictive_implication_map": 1.0,
            },
            {},
        ]
        series = pd.Series(dtype=object)

        for columns in [
            Almanac.column_map_sensitive,
            Almanac.column_map_resistance,
            Almanac.column_map_prognostic,
        ]:
            series = Almanac.update_series_with_best_match(matches, columns, series)
            assert series.loc[columns["feature_display"]] == "ABL1 p.T315I (Missense)"
            assert (
                series.loc[columns["oncotree_term"]] == "Chronic Myelogenous Leukemia"
            )
            assert series.loc[columns["oncotree_code"]] == "CML"
            assert series.loc[columns["context"]] == ""
            assert series.loc[columns["predictive_implication"]] == "Preclinical"
            assert series.loc[columns["predictive_implication_map"]] == 1.0
            assert series.loc[columns["description"]] == "the quick fox caught the hen"
            assert series.loc[columns["source_type"]] == "Journal"
            assert series.loc[columns["citation"]] == "peer reviewed"
            assert (
                series.loc[columns["url"]] == "https://doi.org/10.1126/science.1062538"
            )
            assert series.loc[columns["doi"]] == "10.1126/science.1062538"
            assert series.loc[columns["pmid"]] == "11423618"
            assert series.loc[columns["nct"]] == ""

        for columns in [Almanac.column_map_sensitive, Almanac.column_map_resistance]:
            assert series.loc[columns["therapy_name"]] == "Imatinib"
            assert series.loc[columns["therapy_type"]] == "Targeted therapy"
        assert series.loc[Almanac.column_map_prognostic[Almanac.prognosis]] == ""


class TestExAC:
    def test_append_exac_af(self):
        chr = ExAC.chr
        start = ExAC.start
        ref = ExAC.ref
        alt = ExAC.alt
        af = ExAC.af
        feature_type = Features.feature_type
        somatic = "Somatic Variant"
        germline = "Germline Variant"
        cn = "Copy Number"

        df = pd.DataFrame(
            {
                chr: [1, 2, 3, 1],
                start: [100, 101, 103, 100],
                ref: ["C", "A", "T", "C"],
                alt: ["G", "G", "G", "G"],
                feature_type: [somatic, germline, somatic, cn],
            },
        )
        exac = pd.DataFrame(
            {
                chr: [1, 2, 4],
                start: [100, 99, 103],
                ref: ["C", "A", "T"],
                alt: ["G", "G", "G"],
                af: [1, 0.5, 0.001],
            },
        )
        biomarker_types = [somatic, germline]
        result = ExAC.append_exac_af(
            df=df,
            ds=exac,
            ds_columns=[chr, start, ref, alt, af],
            variant_biomarker_types=biomarker_types,
        )
        assert result[af].tolist() == [1, 0, 0, 0]

    def test_annotate_common_af(self):
        exac_common_threshold = 0.001
        series = pd.Series(
            [float(exac_common_threshold) - 0.01, float(exac_common_threshold) + 0.01],
        )
        result = ExAC.annotate_common_af(series, threshold=exac_common_threshold)
        assert result.loc[0] == 0.0
        assert result.loc[1] == 1.0


class TestValidation:
    columns: typing.ClassVar[list[str]] = [
        "feature",
        "feature_type",
        "alteration_type",
        "alteration",
        "tumor_f",
        "total_coverage",
        "validation_tumor_f",
        "validation_total_coverage",
    ]

    dataframe1 = pd.DataFrame(
        {
            columns[0]: ["BRAF", "KRAS", "NRAS", "TP53"],
            columns[1]: [
                "Somatic Variant",
                "Copy Number",
                "Somatic Variant",
                "Somatic Variant",
            ],
            columns[2]: ["Missense", "Deletion", "Nonsense", "Missense"],
            columns[3]: ["p.V600E", "", "p.Q61*", "p.f00n"],
            columns[4]: [0.40, pd.NA, 0.30, 0.10],
            columns[5]: [152, pd.NA, 50, 111],
            columns[6]: [pd.NA, pd.NA, pd.NA, pd.NA],
            columns[7]: [pd.NA, pd.NA, pd.NA, pd.NA],
        },
    )

    dataframe2 = pd.DataFrame(
        {
            columns[0]: ["BRAF", "KRAS", "NRAS", "EGFR"],
            columns[2]: ["Missense", "Missense", "Nonsense", "Missense"],
            columns[3]: ["p.V600E", "p.o00n", "p.Q61*", "p.f00n"],
            columns[6]: [0.20, 0.54, 0.66, 0.41],
            columns[7]: [8, 32, 29, 222],
        },
    )

    def test_append_validation(self):
        result = OverlapValidation.append_validation(
            TestValidation.dataframe1,
            TestValidation.dataframe2,
            biomarker_type="Somatic Variant",
        )
        result = result.fillna("")
        assert (
            TestValidation.dataframe1["feature"].tolist() == result["feature"].tolist()
        )
        assert result["validation_tumor_f"].tolist() == [0.20, "", 0.66, 0.0]
        assert result["validation_total_coverage"].tolist() == [8.0, "", 29.0, 0.0]
        assert result["validation_detection_power"].tolist() == [
            0.4103,
            "",
            0.9715,
            0.0,
        ]

    def test_calculate_beta_binomial(self):
        assert (
            pytest.approx(
                stats.betabinom.sf(k=3, n=5, a=2.3, b=0.63),
                abs=1e-10,
            )
            == 0.7006851149078945
        )
        assert round(stats.betabinom.sf(k=3, n=5, a=2.3, b=0.63), 4) == 0.7007
        series_n = pd.Series([10, 50, 100])
        series_a = pd.Series([5, 25, 50])
        series_b = pd.Series([15, 40, 100])
        solutions = list(
            stats.betabinom.sf(k=3, n=series_n, a=series_a, b=series_b, loc=0),
        )
        assert pytest.approx(solutions[0], abs=1e-10) == 0.25543941316055174
        assert pytest.approx(solutions[1], abs=1e-10) == 0.9999749071547652
        assert pytest.approx(solutions[2], abs=1e-10) == 0.9999999996130999

    def test_calculate_validation_detection_power(self):
        tumor_f = pd.Series([0, 0.33, 0.5, 1])
        coverage = pd.Series([5, 100, 50, 66])
        validation_coverage = pd.Series([12, 70, 40, 20])
        result = OverlapValidation.calculate_validation_detection_power(
            tumor_f,
            coverage,
            validation_coverage,
        )
        assert pytest.approx(result[0], abs=1e-10) == 0.16176470588235325
        assert pytest.approx(result[1], abs=1e-10) == 0.999998846495356
        assert pytest.approx(result[2], abs=1e-10) == 0.9999945730050155
        assert pytest.approx(result[3], abs=1e-10) == 0.9999999999999977

    def test_drop_validation_columns(self):
        columns = [
            "A",
            "B",
            OverlapValidation.validation_tumor_f,
            OverlapValidation.validation_coverage,
            "C",
        ]
        solution = pd.Index(["A", "B", "C"])
        dataframe = pd.DataFrame(columns=columns)
        result = OverlapValidation.drop_validation_columns(dataframe)
        assert solution.equals(result.columns)

    def test_get_mutation_index(self):
        dataframe = pd.DataFrame(
            ["Somatic Variant", "bar", "foo"],
            columns=[OverlapValidation.feature_type],
        )
        solution = ["Somatic Variant"]
        solution_index = pd.Index([0])
        result = OverlapValidation.get_mutation_index(
            dataframe,
            biomarker_type="Somatic Variant",
        )
        assert solution[0] == dataframe.loc[result[0], OverlapValidation.feature_type]
        assert solution_index[0] == result[0]

    def test_merge_data_frames(self):
        dataframe1 = pd.DataFrame(columns=["A", "B", "C", "D"])
        dataframe2 = pd.DataFrame(columns=["A", "B", "E"])
        dataframe1["A"] = ["a", "b", "c"]
        dataframe1["B"] = [1, 2, 3]
        dataframe1["C"] = ["d", "e", "f"]
        dataframe1["D"] = [4, 5, 6]
        dataframe2["A"] = ["a", "b", "g"]
        dataframe2["B"] = [1, 4, 5]
        dataframe2["E"] = ["hello", "goodbye", "good day"]
        result = OverlapValidation.merge_data_frames(dataframe1, dataframe2, ["A", "B"])
        assert result["E"].iloc[0] == "hello"
        assert pd.isna(result["E"].iloc[1])
        assert pd.isna(result["E"].iloc[2])
        assert result.columns.tolist() == ["A", "B", "C", "D", "E"]

    def test_round_series(self):
        series = pd.Series([0.000000, 0.1111111, 0.66888])
        result = OverlapValidation.round_series(series, 2)
        assert result.loc[0] == 0.00
        assert result.loc[1] == 0.11
        assert result.loc[2] == 0.67


@pytest.fixture(scope="module")
def efficacy_dictionary():
    dbs_dictionary = {
        "almanac_gdsc_mappings": ROOT
        / "preclinical"
        / "formatted"
        / "almanac-gdsc-mappings.json",
        "summary": ROOT / "preclinical" / "formatted" / "cell-lines.summary.txt",
        "variants": ROOT
        / "preclinical"
        / "annotated"
        / "cell-lines.somatic-variants.annotated.txt",
        "copynumbers": ROOT
        / "preclinical"
        / "annotated"
        / "cell-lines.copy-numbers.annotated.txt",
        "fusions": ROOT
        / "preclinical"
        / "annotated"
        / "cell-lines.fusions.annotated.txt",
        "gdsc": ROOT / "preclinical" / "formatted" / "sanger.gdsc.txt",
    }
    config = {
        "feature_types": {
            "mut": "Somatic Variant",
            "cna": "Copy Number",
            "fusion": "Rearrangement",
        },
    }
    dbs_preclinical = datasources_Preclinical.import_dbs(dbs_dictionary)
    efficacy_dictionary = SensitivityDictionary.create(
        dbs_preclinical,
        TestPreclinicalEfficacy.df1,
        config=config,
    )
    return efficacy_dictionary


class TestPreclinicalEfficacy:
    data_dictionary: typing.ClassVar[dict[str, list]] = {
        "feature_type": ["Somatic Variant", "Rearrangement"],
        "feature": ["BRAF", "COL1A1"],
        "alteration_type": ["Missense", "Fusion"],
        "alteration": ["p.V600E", "COL1A1--CITED4"],
        "feature_display": ["BRAF p.V600E", "COL1A1--CITED4 Fusion"],
        "sensitive_therapy_name": ["Dabrafenib + Trametinib", "Imatinib"],
        "preclinical_efficacy_observed": [1, 0],
    }
    df1 = pd.DataFrame(data_dictionary, index=[0, 1])
    data_dictionary: typing.ClassVar[dict[str, list]] = {
        "feature_display": ["BRAF p.V600E", "BRAF p.V600E", "COL1A1--CITED4"],
        "tested_subfeatre": ["BRAF", "BRAF Somatic Variant", "COL1A1"],
        "pvalue_mww": [2.322e-12, 7.627e-17, 0.835],
    }
    df2 = pd.DataFrame(data_dictionary, index=[0, 1, 2])

    def test_annotate(self, efficacy_dictionary):
        result = PreclinicalEfficacy.annotate(
            actionable=self.df1,
            efficacy=self.df2,
            dictionary=efficacy_dictionary,
        )

        result_braf = result.loc[0, "preclinical_efficacy_lookup"][0]
        result_pvalue_index_0 = float(
            result_braf["Dabrafenib"]["BRAF"]["comparison"]["pvalue_mww"],
        )
        result_pvalue_index_1 = float(
            result_braf["Dabrafenib"]["BRAF Somatic Variant"]["comparison"][
                "pvalue_mww"
            ],
        )
        assert result_pvalue_index_0 == float(self.df2.loc[0, "pvalue_mww"])
        assert result_pvalue_index_1 == float(self.df2.loc[1, "pvalue_mww"])

    def test_annotate_no_efficacy_results(self):
        actionable = pd.DataFrame(
            {
                "feature_type": ["Somatic Variant"],
                "feature": ["KRAS"],
                "alteration_type": ["Missense"],
                "alteration": ["p.G12C"],
                "feature_display": ["KRAS p.G12C"],
                "sensitive_therapy_name": ["Unmapped therapy"],
            },
            index=[0],
        )
        efficacy = pd.DataFrame(columns=["feature_display", "pvalue_mww"])
        result = PreclinicalEfficacy.annotate(
            actionable=actionable,
            efficacy=efficacy,
            dictionary={},
        )
        assert result["preclinical_efficacy_observed"].isna().all()
        assert result.loc[0, "preclinical_efficacy_lookup"] == ""

    def test_series_for_significance(self):
        series1 = pd.Series([0, 0.06, pd.NA])
        series2 = pd.Series([0.65, 0.062, pd.NA])
        assert PreclinicalEfficacy.search_for_significance(series1) == 1
        assert PreclinicalEfficacy.search_for_significance(series2) == 0
