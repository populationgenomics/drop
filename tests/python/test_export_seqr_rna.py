"""bin/export_seqr_rna.py on the T0.4 DROP test outputs (tests/python/fixtures): every output must pass seqr's own
header check, copied below from cardinal-seqr seqr/views/utils/dataset_utils.py:48-155."""

import csv
import gzip
from pathlib import Path

import export_seqr_rna
import pytest
from export_seqr_rna import ExportError, export, read_gene_names, write_report

FIXTURES = Path(__file__).parent / 'fixtures'
SAMPLES = ['HG00106', 'HG00111', 'HG00116', 'HG00126', 'HG00132', 'HG00149', 'HG00150', 'HG00176']

# --- seqr's header check (dataset_utils.py), so the exported files are judged the way seqr will judge them ---
SEQR_EXPRESSION = {
    'geneID': 'gene_id',
    'pValue': 'p_value',
    'padjust': 'p_adjust',
    'zScore': 'z_score',
    'sampleID': 'sample_id',
}
SEQR_TPM = {'sample_id': 'sample_id', 'gene_id': 'gene_id', 'Name': 'gene_id', 'TPM': 'tpm'}
_SPLICE_COLS = [
    'chrom',
    'start',
    'end',
    'strand',
    'type',
    'p_value',
    'p_adjust',
    'delta_intron_jaccard_index',
    'counts',
    'mean_counts',
    'total_counts',
    'mean_total_counts',
    'rare_disease_samples_with_this_junction',
    'rare_disease_samples_total',
]


def _camel(name: str) -> str:
    converted = name.replace('_', ' ').title().replace(' ', '')
    return converted[0].lower() + converted[1:]


SEQR_SPLICE = {_camel(c): c for c in _SPLICE_COLS} | {
    'sampleID': 'sample_id',
    'geneID': 'gene_id',
    'hgncSymbol': 'gene_id',
    'seqnames': 'chrom',
    'padjust': 'p_adjust',
    'deltaPsi': 'delta_intron_jaccard_index',
}
SEQR_SPLICE_OPTIONAL = {'rare_disease_samples_with_this_junction', 'rare_disease_samples_total'}


def seqr_missing_columns(header: list[str], allowed: dict, optional=frozenset()) -> set[str]:
    expected = set(allowed.values()) - set(optional)
    mapped = {allowed[c] for c in header if c in allowed}
    return expected - mapped


# --- fixtures ---
def sg_map_row(sg_id: str, **fields) -> dict:
    return {
        'sg_id': sg_id,
        'participant_eid': f'P-{sg_id}',
        'metamist_project': 'rdnow',
        'seqr_project_guid': 'R0001_test',
        'sample_type': 'fibroblast',
        'sg_type': 'polyarna',
        'seqr_tissue': 'F',
        'seqr_product': 'P',
        'in_exome_project': 'true',
    } | fields


@pytest.fixture
def sg_map() -> dict[str, dict]:
    return {s: sg_map_row(s) for s in SAMPLES}


@pytest.fixture
def tpm_file(tmp_path: Path) -> Path:
    path = tmp_path / 'tpm.tsv.gz'
    with gzip.open(path, 'wt') as handle:
        handle.write('sample_id\tgene_id\tTPM\n')
        for sample in SAMPLES:
            handle.write(f'{sample}\tENSG00000142149.8_3\t343.127\n{sample}\tENSG00000142156.14_2\t301.8\n')
    return path


@pytest.fixture
def gene_names() -> dict[str, str]:
    return read_gene_names(FIXTURES / 'gene_name_mapping.tsv')


def read_out(path: Path) -> tuple[list[str], list[dict]]:
    with gzip.open(path, 'rt') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        return list(reader.fieldnames), list(reader)


def run(tmp_path, sg_map, tpm_file, gene_names, **kwargs):
    out = tmp_path / 'seqr_export'
    report, skipped = export(
        sg_map,
        'COH1',
        'guid',
        out,
        outrider=FIXTURES / 'OUTRIDER_results.tsv',
        fraser=FIXTURES / 'results_per_junction.tsv',
        tpm=tpm_file,
        gene_names=gene_names,
        **kwargs,
    )
    return out, report, skipped


# --- tests ---
def test_writes_three_files_per_destination(tmp_path, sg_map, tpm_file, gene_names):
    out, report, skipped = run(tmp_path, sg_map, tpm_file, gene_names)
    assert skipped == {}
    folder = out / 'rdnow' / 'F-P'
    assert sorted(p.name for p in folder.iterdir()) == [
        'expression_outliers_-_COH1_guid.tsv.gz',
        'splice_outliers_-_COH1_guid.tsv.gz',
        'tpm_-_COH1_guid.tsv.gz',
    ]
    assert {r['data_type'] for r in report} == {'expression_outliers', 'splice_outliers', 'tpm'}


def test_outputs_pass_seqrs_header_check(tmp_path, sg_map, tpm_file, gene_names):
    out, _, _ = run(tmp_path, sg_map, tpm_file, gene_names)
    folder = out / 'rdnow' / 'F-P'
    assert (
        seqr_missing_columns(read_out(folder / 'expression_outliers_-_COH1_guid.tsv.gz')[0], SEQR_EXPRESSION) == set()
    )
    assert seqr_missing_columns(read_out(folder / 'tpm_-_COH1_guid.tsv.gz')[0], SEQR_TPM) == set()
    splice_header = read_out(folder / 'splice_outliers_-_COH1_guid.tsv.gz')[0]
    assert seqr_missing_columns(splice_header, SEQR_SPLICE, SEQR_SPLICE_OPTIONAL) == set()


def test_sample_ids_become_participants(tmp_path, sg_map, tpm_file, gene_names):
    out, _, _ = run(tmp_path, sg_map, tpm_file, gene_names)
    folder = out / 'rdnow' / 'F-P'
    for name, column in [('expression_outliers', 'sampleID'), ('splice_outliers', 'sampleID'), ('tpm', 'sample_id')]:
        _, rows = read_out(folder / f'{name}_-_COH1_guid.tsv.gz')
        assert rows
        assert {r[column] for r in rows} <= {f'P-{s}' for s in SAMPLES}


def test_gene_ids_lose_version_suffixes(tmp_path, sg_map, tpm_file, gene_names):
    out, _, _ = run(tmp_path, sg_map, tpm_file, gene_names)
    folder = out / 'rdnow' / 'F-P'
    _, expression = read_out(folder / 'expression_outliers_-_COH1_guid.tsv.gz')
    _, tpm = read_out(folder / 'tpm_-_COH1_guid.tsv.gz')
    assert all('.' not in r['geneID'] and '_' not in r['geneID'] for r in expression)
    assert {r['gene_id'] for r in tpm} == {'ENSG00000142149', 'ENSG00000142156'}


def test_splice_symbols_map_to_gene_ids(tmp_path, sg_map, tpm_file, gene_names):
    out, _, _ = run(tmp_path, sg_map, tpm_file, gene_names)
    _, rows = read_out(out / 'rdnow' / 'F-P' / 'splice_outliers_-_COH1_guid.tsv.gz')
    gene_ids = [g for r in rows for g in r['geneID'].split(';') if g != 'NA']
    assert gene_ids
    assert all(g.startswith('ENSG') for g in gene_ids)
    # FRASER's "A;B" symbols stay ;-joined, as seqr splits them
    assert any(';' in r['geneID'] for r in rows)
    assert {'chrom', 'pAdjust', 'deltaIntronJaccardIndex'} <= set(rows[0])


def test_splits_by_dataset_tissue_and_product(tmp_path, sg_map, tpm_file, gene_names):
    sg_map['HG00106'] = sg_map_row('HG00106', metamist_project='mito', seqr_project_guid='R0002_other')
    sg_map['HG00111'] = sg_map_row('HG00111', seqr_tissue='M')
    out, report, _ = run(tmp_path, sg_map, tpm_file, gene_names)
    _, other = read_out(out / 'mito' / 'F-P' / 'tpm_-_COH1_guid.tsv.gz')
    _, muscle = read_out(out / 'rdnow' / 'M-P' / 'tpm_-_COH1_guid.tsv.gz')
    assert {r['sample_id'] for r in other} == {'P-HG00106'}
    assert {r['sample_id'] for r in muscle} == {'P-HG00111'}
    assert {(r['dataset'], r['seqr_project_guid']) for r in report} == {
        ('mito', 'R0002_other'),
        ('rdnow', 'R0001_test'),
    }


def test_dataset_without_seqr_project_is_still_exported(tmp_path, sg_map, tpm_file, gene_names):
    for s in SAMPLES:
        sg_map[s] = sg_map_row(s, seqr_project_guid='')
    out, report, skipped = run(tmp_path, sg_map, tpm_file, gene_names)
    assert skipped == {}
    assert (out / 'rdnow' / 'F-P' / 'tpm_-_COH1_guid.tsv.gz').exists()
    assert {r['seqr_project_guid'] for r in report} == {''}


def test_dataset_with_several_seqr_projects_fails(tmp_path, sg_map, tpm_file, gene_names):
    sg_map['HG00106'] = sg_map_row('HG00106', seqr_project_guid='R0002_other')
    with pytest.raises(ExportError, match='several seqr project GUIDs'):
        run(tmp_path, sg_map, tpm_file, gene_names)


@pytest.mark.parametrize(
    ('fields', 'reason'),
    [
        ({'metamist_project': ''}, 'no Metamist dataset'),
        ({'participant_eid': ''}, 'no participant'),
        ({'in_exome_project': 'false'}, 'not in the seqr exome project'),
    ],
)
def test_unexportable_sgs_are_skipped_with_a_reason(tmp_path, sg_map, tpm_file, gene_names, fields, reason):  # noqa: PLR0913, PLR0917
    sg_map['HG00106'] = sg_map_row('HG00106', **fields)
    out, _, skipped = run(tmp_path, sg_map, tpm_file, gene_names)
    assert reason in skipped['HG00106']
    _, rows = read_out(out / 'rdnow' / 'F-P' / 'tpm_-_COH1_guid.tsv.gz')
    assert 'P-HG00106' not in {r['sample_id'] for r in rows}


def test_sg_types_without_a_seqr_code_are_exported_under_their_metamist_types(tmp_path, sg_map, tpm_file, gene_names):
    sg_map['HG00106'] = sg_map_row('HG00106', sample_type='pbmc', seqr_tissue='')
    sg_map['HG00111'] = sg_map_row('HG00111', sg_type='transcriptome', seqr_product='')
    out, _, skipped = run(tmp_path, sg_map, tpm_file, gene_names)
    assert skipped == {}
    _, pbmc = read_out(out / 'rdnow' / 'pbmc-P' / 'tpm_-_COH1_guid.tsv.gz')
    _, transcriptome = read_out(out / 'rdnow' / 'F-transcriptome' / 'tpm_-_COH1_guid.tsv.gz')
    assert {r['sample_id'] for r in pbmc} == {'P-HG00106'}
    assert {r['sample_id'] for r in transcriptome} == {'P-HG00111'}


def test_testing_switches_keep_test_participants(tmp_path, sg_map, tpm_file, gene_names):
    for s in SAMPLES:
        sg_map[s] = sg_map_row(s, seqr_project_guid='', in_exome_project='false')
    _, report, skipped = run(
        tmp_path, sg_map, tpm_file, gene_names, project_override='R0099_dev', ignore_exome_check=True
    )
    assert skipped == {}
    assert {r['seqr_project_guid'] for r in report} == {'R0099_dev'}


def test_unknown_gene_fails_and_writes_nothing(tmp_path, sg_map, tpm_file, gene_names):
    with pytest.raises(ExportError, match="not in seqr's gene table"):
        run(tmp_path, sg_map, tpm_file, gene_names, seqr_gene_ids={'ENSG00000142149'})
    assert not list((tmp_path / 'seqr_export').rglob('*.tsv.gz'))


def test_empty_drop_results_write_nothing(tmp_path, sg_map):
    """DROP writes header-only tables when nothing passes its cutoffs (FRASER's then has just 5 columns)."""
    outrider = tmp_path / 'OUTRIDER_results.tsv'
    outrider.write_text('geneID\tsampleID\tpValue\tpadjust\tzScore\n')
    fraser = tmp_path / 'results_per_junction.tsv'
    fraser.write_text('seqnames\tstart\tend\twidth\tstrand\n')
    report, skipped = export(sg_map, 'COH1', 'guid', tmp_path / 'out', outrider=outrider, fraser=fraser)
    assert report == []
    assert skipped == {}


def test_report_files(tmp_path, sg_map, tpm_file, gene_names):
    sg_map['HG00106'] = sg_map_row('HG00106', participant_eid='')
    out, report, skipped = run(tmp_path, sg_map, tpm_file, gene_names)
    write_report(report, skipped, out)
    with (out / 'export_report.tsv').open() as handle:
        lines = list(csv.DictReader(handle, delimiter='\t'))
    assert {line['data_type'] for line in lines} == {'expression_outliers', 'splice_outliers', 'tpm'}
    assert all(int(line['samples']) == len(SAMPLES) - 1 for line in lines if line['data_type'] == 'tpm')
    assert 'HG00106' in (out / 'export_skipped.tsv').read_text()


def test_main_fails_cleanly_on_export_error(tmp_path, monkeypatch, sg_map, tpm_file):
    sg_map_path = tmp_path / 'sg_map.tsv'
    with sg_map_path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, list(sg_map_row('x')), delimiter='\t')
        writer.writeheader()
        writer.writerows(sg_map.values())
    ids = tmp_path / 'ids.txt'
    ids.write_text('ENSG00000142149\n')
    monkeypatch.setattr(
        'sys.argv',
        [
            'export_seqr_rna.py',
            '--sg-map',
            str(sg_map_path),
            '--cohort',
            'COH1',
            '--tpm',
            str(tpm_file),
            '--seqr-gene-ids',
            str(ids),
            '--output-dir',
            str(tmp_path / 'out'),
        ],
    )
    with pytest.raises(SystemExit) as exit_info:
        export_seqr_rna.main()
    assert exit_info.value.code == 1
