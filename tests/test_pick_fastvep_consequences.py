import importlib.util
from pathlib import Path


SCRIPT = Path(__file__).parents[1] / "scripts" / "pick_fastvep_consequences.py"
SPEC = importlib.util.spec_from_file_location("pick_fastvep_consequences", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_picker_key_is_orderable_and_prioritizes_mane():
    rows = [
        {"Feature": "ENST_OTHER", "Consequence": "stop_gained"},
        {"Feature": "ENST_MANE", "Consequence": "missense_variant"},
    ]
    priority = {
        "ENST_OTHER": {},
        "ENST_MANE": {"mane_select": "1"},
    }
    ranks = {"stop_gained": 1, "missense_variant": 10}

    assert min(rows, key=lambda row: MODULE.picker_key(row, priority, ranks)) == rows[1]


def test_alternate_lof_rows_requires_picked_missense_and_other_transcript():
    selected = {
        "Feature": "ENST_SELECTED.1",
        "BIOTYPE": "protein_coding",
        "Consequence": "missense_variant",
    }
    alternate = {
        "Feature": "ENST_ALTERNATE.2",
        "BIOTYPE": "protein_coding",
        "Consequence": "stop_gained",
    }
    same_transcript = {
        "Feature": "ENST_SELECTED.2",
        "BIOTYPE": "protein_coding",
        "Consequence": "splice_donor_variant",
    }
    noncoding = {
        "Feature": "ENST_NONCODING",
        "BIOTYPE": "processed_transcript",
        "Consequence": "frameshift_variant",
    }

    assert MODULE.alternate_lof_rows(
        [selected, alternate, same_transcript, noncoding], selected
    ) == [alternate]


def test_alternate_lof_rows_ignores_nonmissense_picked_row():
    selected = {
        "Feature": "ENST_SELECTED",
        "BIOTYPE": "protein_coding",
        "Consequence": "synonymous_variant",
    }
    alternate = {
        "Feature": "ENST_ALTERNATE",
        "BIOTYPE": "protein_coding",
        "Consequence": "stop_gained",
    }

    assert MODULE.alternate_lof_rows([selected, alternate], selected) == []


RANKS = {"stop_gained": 4, "missense_variant": 11, "intron_variant": 21, "downstream_gene_variant": 25}


def test_pick_record_prefers_coding_gene_over_neighbour_with_better_appris():
    """POGZ/PSMB4 pattern: both MANE + canonical; the neighbour's better APPRIS must not hide the missense."""
    priority = {
        "ENST_POGZ": {"mane_select": "1", "canonical": "1", "appris": "3", "tsl": "1", "protein_coding": "1", "ccds": "1"},
        "ENST_PSMB4": {"mane_select": "1", "canonical": "1", "appris": "1", "tsl": "1", "protein_coding": "1", "ccds": "1"},
    }
    downstream = {"Feature": "ENST_PSMB4", "Gene": "ENSG_PSMB4", "Consequence": "downstream_gene_variant"}
    missense = {"Feature": "ENST_POGZ", "Gene": "ENSG_POGZ", "Consequence": "missense_variant"}

    selected, per_gene = MODULE.pick_record([downstream, missense], priority, RANKS)

    assert selected == missense
    assert {row["Gene"] for row in per_gene} == {"ENSG_POGZ", "ENSG_PSMB4"}


def test_pick_record_keeps_mane_choice_within_a_gene():
    priority = {
        "ENST_MANE": {"mane_select": "1", "canonical": "1", "appris": "1", "protein_coding": "1"},
        "ENST_ALT": {"protein_coding": "1"},
    }
    intron = {"Feature": "ENST_MANE", "Gene": "ENSG1", "Consequence": "intron_variant"}
    alt_missense = {"Feature": "ENST_ALT", "Gene": "ENSG1", "Consequence": "missense_variant"}

    selected, per_gene = MODULE.pick_record([intron, alt_missense], priority, RANKS)

    assert selected == intron
    assert per_gene == [intron]


def test_pick_record_breaks_equal_severity_ties_with_transcript_priority():
    priority = {"ENST_A": {"mane_select": "1"}, "ENST_B": {}}
    a = {"Feature": "ENST_A", "Gene": "ENSG_A", "Consequence": "missense_variant"}
    b = {"Feature": "ENST_B", "Gene": "ENSG_B", "Consequence": "missense_variant"}

    assert MODULE.pick_record([b, a], priority, RANKS)[0] == a


def test_script_output_on_fixture_picks_per_gene(tmp_path):
    import csv
    import subprocess
    import sys

    fixture = Path(__file__).parent / "fixtures" / "fastvep-picker"
    output, by_gene = tmp_path / "picked.tsv", tmp_path / "by_gene.tsv"
    subprocess.run([sys.executable, str(SCRIPT), "--fastvep", str(fixture / "input.vcf"),
                    "--transcript-priority", str(fixture / "transcript-priority.tsv"),
                    "--consequence-ranks", str(fixture / "consequence-ranks.tsv"),
                    "--output", str(output), "--by-gene-output", str(by_gene)], check=True)
    picked = {r["record_id"]: r for r in csv.DictReader(output.open(), delimiter="\t")}
    assert len(picked) == 4
    assert (picked["r3"]["SYMBOL"], picked["r3"]["Consequence"]) == ("GENE3", "missense_variant")
    assert (picked["r4"]["Feature"], picked["r4"]["Consequence"]) == ("ENST_G5", "intron_variant")
    assert picked["r1"]["Feature"] == "ENST_MANE.2"  # unchanged single-gene behaviour
    genes = sorted((r["record_id"], r["SYMBOL"]) for r in csv.DictReader(by_gene.open(), delimiter="\t"))
    assert genes == [("r1", "GENE1"), ("r2", "GENE2"), ("r3", "GENE3"), ("r3", "GENE4"), ("r4", "GENE5")]
