"""bin/build_drop_samplesheet.py: Metamist responses -> DROP sample sheet and SG map. The query is validated
against the schema bundled with the metamist client; responses are hand-built dicts in the shape it returns."""

import csv
import json
import logging
import re
from pathlib import Path

import build_drop_samplesheet
import pytest
from build_drop_samplesheet import (
    SAMPLESHEET_COLUMNS,
    SG_MAP_COLUMNS,
    SamplesheetError,
    build_rows,
    fetch_cohort_sgs,
    main,
)
from conftest import cohort, cram, other_sg, rna_tpm, sg
from metamist.graphql import gql, validate

SCHEMA_INPUT = Path(__file__).parents[2] / 'assets' / 'schema_input.json'


def rows(sgs: list[dict], min_group_size: int = 0, allow_repeats: bool = False) -> tuple[list[dict], list[dict]]:
    return build_rows(sgs, 'exome', min_group_size, allow_repeats)


def analysed_before(sg_id: str, participant: str, *previous: dict) -> dict:
    """An SG whose participant has another RNA SG with rna_tpm analyses: analysed by an earlier run."""
    return sg(
        sg_id,
        participant=participant,
        participant_sgs=[
            other_sg(f'{sg_id}-exome'),
            other_sg(f'{sg_id}-old', sg_type='polyarna', analyses=list(previous)),
        ],
    )


def by_sg(sg_map: list[dict]) -> dict[str, dict]:
    return {row['sg_id']: row for row in sg_map}


def mock_query(monkeypatch: pytest.MonkeyPatch, cohorts: list[dict]) -> None:
    monkeypatch.setattr(build_drop_samplesheet, 'query', lambda *_args, **_kwargs: {'cohorts': cohorts})


def test_query_matches_metamist_schema():
    assert validate(gql(build_drop_samplesheet.COHORT_QUERY), use_local_schema=True)


def test_sheet_rows():
    sheet, _ = rows([sg('CPG1')])
    assert sheet == [
        {
            'RNA_ID': 'CPG1',
            'RNA_BAM_FILE': 'gs://cpg-rdnow-main/transcriptome/cram/CPG1.cram',
            'RNA_BAI_FILE': 'gs://cpg-rdnow-main/transcriptome/cram/CPG1.cram.crai',
            'DROP_GROUP': 'lcl__polyarna',
            'PAIRED_END': 'true',
            'COUNT_MODE': 'IntersectionStrict',
            'COUNT_OVERLAPS': 'true',
            'STRAND': 'reverse',
            'GENOME': 'ucsc',
        },
    ]


def test_sheet_values_pass_drop_input_schema():
    """The patterns and enums DROP's nf-schema validation applies to every row."""
    properties = json.loads(SCHEMA_INPUT.read_text())['items']['properties']
    sheet = rows([sg('CPG1'), sg('CPG2')])[0] + rows([sg('CPG3', sample_type='fibroblast', sg_type='totalrna')])[0]
    for row in sheet:
        for column, value in row.items():
            spec = properties[column]
            if 'pattern' in spec:
                assert re.search(spec['pattern'], value), (column, value)
            if 'enum' in spec:
                assert value in spec['enum'], (column, value)


def test_sg_map_rows():
    _, sg_map = rows([sg('CPG1', participant='P1')])
    assert sg_map == [
        {
            'sg_id': 'CPG1',
            'participant_eid': 'P1',
            'metamist_project': 'rdnow',
            'seqr_project_guid': 'R_rdnow_exome',
            'sample_type': 'lcl',
            'sg_type': 'polyarna',
            'seqr_tissue': 'L',
            'seqr_product': 'P',
            'in_exome_project': 'true',
        },
    ]


@pytest.mark.parametrize(
    ('sample_type', 'sg_type', 'group'),
    [
        ('fibroblast', 'polyarna', 'fibroblast__polyarna'),
        ('fibroblast-chx', 'polyarna', 'fibroblast-chx__polyarna'),
        ('muscle', 'totalrna', 'muscle__totalrna'),
    ],
)
def test_drop_group_is_sample_type_and_sg_type(sample_type, sg_type, group):
    sheet, _ = rows(
        [sg('CPG1', sample_type=sample_type, sg_type=sg_type), sg('CPG2', sample_type=sample_type, sg_type=sg_type)]
    )
    assert {r['DROP_GROUP'] for r in sheet} == {group}


@pytest.mark.parametrize(
    'other',
    [
        sg('CPG3', sample_type='fibroblast'),
        sg('CPG3', sg_type='totalrna'),
    ],
)
def test_mixed_sample_types_or_sg_types_fail(other):
    with pytest.raises(
        SamplesheetError, match='The cohort mixes sample types or SG types, DROP needs one of each'
    ) as error:
        rows([sg('CPG1'), sg('CPG2'), other])
    assert 'lcl polyarna (CPG1, CPG2)' in str(error.value)
    assert 'CPG3)' in str(error.value)


def test_cram_location_is_used_verbatim():
    location = 'gs://cpg-rdnow-test/transcriptome/cram/CPG737320.cram'
    sheet, _ = rows([sg('CPG737320', analyses=[cram(location)])])
    assert sheet[0]['RNA_BAM_FILE'] == location


def test_newest_cram_wins():
    analyses = [
        cram('gs://b/old.cram', analysis_id=9, completed='2025-01-01'),
        cram('gs://b/new.cram', analysis_id=3, completed='2026-06-01'),
    ]
    assert rows([sg('CPG1', analyses=analyses)])[0][0]['RNA_BAM_FILE'] == 'gs://b/new.cram'


def test_crams_from_other_stages_are_ignored():
    analyses = [cram('gs://b/other.cram', stage='SomethingElse'), cram('gs://b/legacy.cram', stage=None)]
    assert rows([sg('CPG1', analyses=analyses)])[0][0]['RNA_BAM_FILE'] == 'gs://b/legacy.cram'


def test_sg_without_cram_fails():
    sgs = [sg('CPG1'), sg('CPG2', analyses=[]), sg('CPG3', analyses=[cram('gs://b/x.bam')])]
    with pytest.raises(SamplesheetError, match='No completed and active TrimAlignRNA CRAM: CPG2, CPG3'):
        rows(sgs)


def test_non_rna_sg_fails():
    with pytest.raises(SamplesheetError, match='Not RNA sequencing groups: CPG2'):
        rows([sg('CPG1'), sg('CPG2', sg_type='genome')])


def test_cohort_at_or_below_the_minimum_fails():
    with pytest.raises(SamplesheetError, match='The cohort has 2 sequencing groups, DROP needs more than 2'):
        rows([sg('CPG1'), sg('CPG2')], min_group_size=2)
    assert len(rows([sg('CPG1'), sg('CPG2')], min_group_size=1)[0]) == 2


def test_every_problem_is_reported_at_once():
    sgs = [sg('CPG1', participant='P1'), sg('CPG2', participant='P1', analyses=[]), sg('CPG3', sg_type='genome')]
    with pytest.raises(SamplesheetError) as error:
        rows(sgs, min_group_size=30)
    message = str(error.value)
    for expected in [
        'mixes sample types or SG types',
        'Not RNA sequencing groups: CPG3',
        'No completed and active TrimAlignRNA CRAM: CPG2',
        'The cohort has 3 sequencing groups, DROP needs more than 30',
        'Participant P1 has several sequencing groups (CPG1, CPG2)',
    ]:
        assert expected in message


def test_sgs_are_deduplicated():
    sheet, sg_map = rows([sg('CPG1'), sg('CPG1')])
    assert len(sheet) == len(sg_map) == 1


def test_participant_twice_fails():
    sgs = [sg('CPG1', participant='P1'), sg('CPG2', participant='P1'), sg('CPG3', participant='P2')]
    with pytest.raises(SamplesheetError, match=r'Participant P1 has several sequencing groups \(CPG1, CPG2\)'):
        rows(sgs)


def test_unmapped_tissue_and_product_stay_in_drop_but_are_flagged(caplog):
    with caplog.at_level(logging.WARNING):
        _, pbmc = rows([sg('CPG1', sample_type='pbmc')])
        _, transcriptome = rows([sg('CPG2', sg_type='transcriptome')])
    assert pbmc[0]['seqr_tissue'] == ''
    assert transcriptome[0]['seqr_product'] == ''
    assert 'exported under its Metamist sample type, seqr has no tissue code for it): CPG1' in caplog.text
    assert 'exported under its Metamist SG type, seqr has no product code for it): CPG2' in caplog.text


def test_exome_project_membership():
    _, sg_map = rows(
        [
            sg('CPG1'),
            sg('CPG2', participant_sgs=[other_sg('CPG20', sg_type='genome')]),
            sg('CPG3', participant_sgs=[other_sg('CPG30', technology='long-read')]),
            sg('CPG4', participant_sgs=[]),
        ],
    )
    assert {k: v['in_exome_project'] for k, v in by_sg(sg_map).items()} == {
        'CPG1': 'true',
        'CPG2': 'false',
        'CPG3': 'false',
        'CPG4': 'false',
    }


def test_seqr_project_comes_from_each_sgs_own_project():
    _, sg_map = rows([sg('CPG1', project='rdnow'), sg('CPG2', project='mito-mdt'), sg('CPG3', project_meta={})])
    assert {k: v['seqr_project_guid'] for k, v in by_sg(sg_map).items()} == {
        'CPG1': 'R_rdnow_exome',
        'CPG2': 'R_mito-mdt_exome',
        'CPG3': '',
    }


def test_seqr_data_type_picks_the_project_meta_key():
    meta = {'seqr-project-exome': 'R_exome', 'seqr-project-genome': 'R_genome'}
    _, sg_map = build_rows([sg('CPG1', project_meta=meta)], 'genome', 0, allow_repeats=False)
    assert sg_map[0]['seqr_project_guid'] == 'R_genome'


def test_sample_without_participant_is_kept_but_flagged(caplog):
    sgs = [sg('CPG1')]
    sgs[0]['sample']['participant'] = None
    with caplog.at_level(logging.WARNING):
        sheet, sg_map = rows(sgs)
    assert len(sheet) == 1
    assert sg_map[0]['participant_eid'] == ''
    assert sg_map[0]['in_exome_project'] == 'false'
    assert 'seqr (skipped by the seqr export, no participant): CPG1' in caplog.text


REPEAT_HINT = 'Allow repeats in the params file (allow_repeats: true) and restart this workflow to continue.'


def test_participant_analysed_before_fails_and_names_every_repeat():
    sgs = [
        analysed_before('CPG1', 'P1', rna_tpm(101, 'COH7')),
        sg('CPG2', participant='P2'),
        analysed_before('CPG3', 'P3', rna_tpm(102, 'COH7'), rna_tpm(103, None)),
    ]
    with pytest.raises(SamplesheetError) as error:
        rows(sgs)
    message = str(error.value)
    assert 'You have analysed these participants before:' in message
    assert 'P1 (CPG1-old: rna_tpm 101 from COH7)' in message
    assert 'P3 (CPG3-old: rna_tpm 102 from COH7, rna_tpm 103)' in message
    assert 'P2' not in message
    assert message.endswith(REPEAT_HINT)


def test_repeats_are_found_on_sgs_that_would_be_skipped():
    """Every SG in the cohort is checked, including ones that fail other checks."""
    no_cram = analysed_before('CPG2', 'P2', rna_tpm(102))
    no_cram['analyses'] = []
    with pytest.raises(SamplesheetError, match=r'P2 \(CPG2-old: rna_tpm 102 from COH0\)'):
        rows([sg('CPG1'), no_cram])


def test_repeats_are_reported_with_the_other_errors():
    sgs = [sg('CPG1', participant='P1'), sg('CPG2', participant='P1'), analysed_before('CPG3', 'P3', rna_tpm())]
    with pytest.raises(SamplesheetError) as error:
        rows(sgs)
    assert 'Participant P1 has several sequencing groups (CPG1, CPG2)' in str(error.value)
    assert 'P3 (CPG3-old: rna_tpm 100 from COH0)' in str(error.value)


def test_allow_repeats_keeps_them_with_a_warning(caplog):
    with caplog.at_level(logging.WARNING):
        sheet, _ = rows([analysed_before('CPG1', 'P1', rna_tpm(101, 'COH7')), sg('CPG2')], allow_repeats=True)
    assert [r['RNA_ID'] for r in sheet] == ['CPG1', 'CPG2']
    assert 'Analysing participants again (allow_repeats): P1 (CPG1-old: rna_tpm 101 from COH7)' in caplog.text


def test_no_previous_analyses_passes():
    assert len(rows([sg('CPG1'), sg('CPG2')])[0]) == 2


def test_previous_analysis_of_another_sample_type_is_not_a_repeat():
    """An lcl cohort isn't blocked by the participant's earlier fibroblast analysis."""
    sheet, _ = rows([analysed_before('CPG1', 'P1', rna_tpm(101, 'COH7', sample_type='fibroblast'))])
    assert len(sheet) == 1


def test_only_the_same_sample_type_counts():
    sgs = [analysed_before('CPG1', 'P1', rna_tpm(101, 'COH7', sample_type='fibroblast'), rna_tpm(102, 'COH8'))]
    with pytest.raises(SamplesheetError) as error:
        rows(sgs)
    assert 'P1 (CPG1-old: rna_tpm 102 from COH8)' in str(error.value)
    assert '101' not in str(error.value)


def test_same_sample_type_with_another_sg_type_is_not_a_repeat():
    """lcl totalrna before doesn't block lcl polyarna now: a repeat needs both types to match."""
    sheet, _ = rows([analysed_before('CPG1', 'P1', rna_tpm(101, 'COH7', sg_type='totalrna'))])
    assert len(sheet) == 1


def test_same_sample_type_and_sg_type_is_a_repeat():
    with pytest.raises(SamplesheetError, match=r'P1 \(CPG1-old: rna_tpm 101 from COH7\)'):
        rows([analysed_before('CPG1', 'P1', rna_tpm(101, 'COH7', sample_type='lcl', sg_type='polyarna'))])


@pytest.mark.parametrize(
    ('missing', 'note'),
    [
        ({'sample_type': None}, 'no sample_type in meta'),
        ({'sg_type': None}, 'no sg_type in meta'),
        ({'sample_type': None, 'sg_type': None}, 'no sample_type, sg_type in meta'),
    ],
)
def test_previous_analysis_without_its_types_counts_as_a_repeat(missing, note):
    """Registration must record both types; without them the analysis can't be ruled out, so it blocks."""
    with pytest.raises(SamplesheetError, match=rf'P1 \(CPG1-old: rna_tpm 101 from COH7, {note}\)'):
        rows([analysed_before('CPG1', 'P1', rna_tpm(101, 'COH7', **missing))])


def test_a_known_type_that_differs_rules_out_a_missing_one():
    """Another sample type is enough to rule it out, even without an sg_type."""
    sheet, _ = rows([analysed_before('CPG1', 'P1', rna_tpm(101, 'COH7', sample_type='fibroblast', sg_type=None))])
    assert len(sheet) == 1


@pytest.mark.parametrize(
    ('cohorts', 'message'),
    [
        ([], 'Cohort COH1 not found'),
        ([cohort([sg('CPG1')], status='archived')], 'Cohort COH1 is archived, not active'),
        ([cohort([])], 'Cohort COH1 has no sequencing groups'),
    ],
)
def test_unusable_cohort_fails(monkeypatch, cohorts, message):
    mock_query(monkeypatch, cohorts)
    with pytest.raises(SamplesheetError, match=message):
        fetch_cohort_sgs('COH1')


def test_main_writes_both_files(monkeypatch, tmp_path):
    mock_query(monkeypatch, [cohort([sg('CPG1', participant='P1'), sg('CPG2', participant='P2')])])
    main('COH1', 'exome', str(tmp_path / 'out'), 1)

    with (tmp_path / 'out' / 'samplesheet.tsv').open() as handle:
        sheet = list(csv.DictReader(handle, delimiter='\t'))
    with (tmp_path / 'out' / 'sg_map.tsv').open() as handle:
        sg_map = list(csv.DictReader(handle, delimiter='\t'))

    assert list(sheet[0].keys()) == SAMPLESHEET_COLUMNS
    assert [r['RNA_ID'] for r in sheet] == ['CPG1', 'CPG2']
    assert sheet[0]['DNA_ID'] == ''
    assert list(sg_map[0].keys()) == SG_MAP_COLUMNS
    assert [r['participant_eid'] for r in sg_map] == ['P1', 'P2']
