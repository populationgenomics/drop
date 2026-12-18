"""bin/store_drop_results.py on the T0.4 DROP test outputs (tests/python/fixtures). Uploads and Metamist are
replaced by recorders; the registration calls are checked against cpg_utils.metamist_registration.create_new."""

import csv
import gzip
from pathlib import Path

import pytest
import store_drop_results
from store_drop_results import Dataset, StoreError, cohort_types, dataset_files, plan_datasets, store_dataset

FIXTURES = Path(__file__).parent / 'fixtures'
OUTRIDER = FIXTURES / 'OUTRIDER_results.tsv'
FRASER = FIXTURES / 'results_per_junction.tsv'


def sg_map_row(sg_id: str, project: str = 'rdnow', **fields) -> dict:
    return {
        'sg_id': sg_id,
        'participant_eid': f'P-{sg_id}',
        'metamist_project': project,
        'sample_type': 'fibroblast',
        'sg_type': 'polyarna',
    } | fields


def samples(path: Path, column: str = 'sampleID') -> set[str]:
    with open(path, newline='') as handle:
        return {row[column] for row in csv.DictReader(handle, delimiter='\t')}


def read_gz(path: Path) -> list[dict]:
    with gzip.open(path, 'rt', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


@pytest.fixture
def tpm(tmp_path: Path) -> Path:
    path = tmp_path / 'tpm.tsv.gz'
    with gzip.open(path, 'wt') as handle:
        handle.write('sample_id\tgene_id\tTPM\n')
        for sample in sorted(samples(OUTRIDER)):
            handle.write(f'{sample}\tENSG00000142149\t343.1\n{sample}\tENSG00000142156\t301.8\n')
    return path


@pytest.fixture
def seqr_export(tmp_path: Path) -> Path:
    root = tmp_path / 'seqr_export'
    for project in ['rdnow', 'mito']:
        folder = root / project / 'F-P'
        folder.mkdir(parents=True)
        (folder / 'tpm_-_COH1_guid.tsv.gz').write_text(project)
    (root / 'export_report.tsv').write_text('report')
    return root


@pytest.fixture
def calls(monkeypatch: pytest.MonkeyPatch) -> list[tuple]:
    """Records uploads and registrations, in order; nothing is registered already."""
    recorded: list[tuple] = []
    monkeypatch.setattr(store_drop_results, 'upload', lambda _local, remote: recorded.append(('upload', remote)))
    monkeypatch.setattr(store_drop_results, 'registered_paths', lambda _project, _analysis_type: set())
    monkeypatch.setattr(store_drop_results, 'register', lambda **kwargs: recorded.append(('register', kwargs)))
    return recorded


def test_datasets_and_buckets_follow_the_access_level():
    sg_map = {'CPG1': sg_map_row('CPG1', 'rdnow'), 'CPG2': sg_map_row('CPG2', 'mito'), 'CPG3': sg_map_row('CPG3')}
    main = plan_datasets(sg_map, 'COH1', 'guid', 'standard')
    assert main == [
        Dataset('mito', 'mito', 'gs://cpg-mito-main/transcriptome/drop/COH1/guid', ['CPG2']),
        Dataset('rdnow', 'rdnow', 'gs://cpg-rdnow-main/transcriptome/drop/COH1/guid', ['CPG1', 'CPG3']),
    ]


def test_test_access_level_uses_test_buckets_and_projects():
    """At the test level sg_map.tsv already names the -test project; the dataset is the same either way."""
    for project in ['rdnow', 'rdnow-test']:
        [dataset] = plan_datasets({'CPG1': sg_map_row('CPG1', project)}, 'COH1', 'guid', 'test')
        assert dataset == Dataset('rdnow', 'rdnow-test', 'gs://cpg-rdnow-test/transcriptome/drop/COH1/guid', ['CPG1'])


def test_cohort_must_have_one_sample_type_and_sg_type():
    assert cohort_types({'CPG1': sg_map_row('CPG1')}) == ('fibroblast', 'polyarna')
    with pytest.raises(StoreError, match='one sample type and SG type'):
        cohort_types({'CPG1': sg_map_row('CPG1'), 'CPG2': sg_map_row('CPG2', sg_type='totalrna')})


def test_dataset_files_hold_only_the_datasets_rows(tmp_path, tpm, seqr_export):
    dataset = Dataset('rdnow', 'rdnow', 'gs://x', ['HG00106', 'HG00111'])
    files = dataset_files(dataset, OUTRIDER, FRASER, tpm, seqr_export, tmp_path / 'store')
    assert sorted(files) == [
        'fraser_results.tsv.gz',
        'outrider_results.tsv.gz',
        'seqr/F-P/tpm_-_COH1_guid.tsv.gz',
        'tpm/HG00106.tpm.tsv.gz',
        'tpm/HG00111.tpm.tsv.gz',
    ]
    assert {r['sampleID'] for r in read_gz(files['outrider_results.tsv.gz'])} == {'HG00106', 'HG00111'}
    assert {r['sampleID'] for r in read_gz(files['fraser_results.tsv.gz'])} <= {'HG00106', 'HG00111'}
    assert {r['sample_id'] for r in read_gz(files['tpm/HG00106.tpm.tsv.gz'])} == {'HG00106'}
    assert files['seqr/F-P/tpm_-_COH1_guid.tsv.gz'].read_text() == 'rdnow'


def test_dataset_files_keep_the_full_drop_columns(tmp_path, tpm, seqr_export):
    files = dataset_files(
        Dataset('rdnow', 'rdnow', 'gs://x', ['HG00106']), OUTRIDER, FRASER, tpm, seqr_export, tmp_path
    )
    with open(OUTRIDER, newline='') as handle:
        header = next(csv.reader(handle, delimiter='\t'))
    assert list(read_gz(files['outrider_results.tsv.gz'])[0]) == header


def test_a_dataset_without_outliers_still_gets_its_files(tmp_path, tpm, seqr_export):
    sg = 'HG00106'
    empty_outrider = tmp_path / 'OUTRIDER_results.tsv'
    with open(OUTRIDER) as handle:
        empty_outrider.write_text(handle.readline())
    files = dataset_files(Dataset('rdnow', 'rdnow', 'gs://x', [sg]), empty_outrider, FRASER, tpm, seqr_export, tmp_path)
    assert read_gz(files['outrider_results.tsv.gz']) == []


def test_an_sg_without_tpm_fails(tmp_path, tpm, seqr_export):
    with pytest.raises(StoreError, match='rdnow: no TPM for CPG404'):
        dataset_files(
            Dataset('rdnow', 'rdnow', 'gs://x', ['CPG404', 'HG00106']), OUTRIDER, FRASER, tpm, seqr_export, tmp_path
        )


META = {'cohort': 'COH1', 'sample_type': 'fibroblast', 'sg_type': 'polyarna'}
ROOT = 'gs://cpg-rdnow-main/transcriptome/drop/COH1/guid'


def stored(tmp_path, tpm, seqr_export) -> tuple[Dataset, dict[str, Path]]:
    dataset = Dataset('rdnow', 'rdnow', ROOT, ['HG00106', 'HG00111'])
    return dataset, dataset_files(dataset, OUTRIDER, FRASER, tpm, seqr_export, tmp_path / 'store')


def test_files_are_copied_before_anything_is_registered(tmp_path, tpm, seqr_export, calls):
    dataset, files = stored(tmp_path, tpm, seqr_export)
    store_dataset(dataset, files, cohort='COH1', meta=META)
    kinds = [kind for kind, _ in calls]
    assert kinds == ['upload'] * len(files) + ['register'] * 3
    assert {remote for kind, remote in calls if kind == 'upload'} == {f'{ROOT}/{relative}' for relative in files}


def test_registrations(tmp_path, tpm, seqr_export, calls):
    dataset, files = stored(tmp_path, tpm, seqr_export)
    store_dataset(dataset, files, cohort='COH1', meta=META)
    registered = [kwargs for kind, kwargs in calls if kind == 'register']
    assert registered == [
        {
            'project': 'rdnow',
            'output': f'{ROOT}/tpm/HG00106.tpm.tsv.gz',
            'analysis_type': 'rna_tpm',
            'meta': META,
            'sgs': ['HG00106'],
        },
        {
            'project': 'rdnow',
            'output': f'{ROOT}/tpm/HG00111.tpm.tsv.gz',
            'analysis_type': 'rna_tpm',
            'meta': META,
            'sgs': ['HG00111'],
        },
        # OUTRIDER and FRASER together, last
        {
            'project': 'rdnow',
            'output': f'{ROOT}/outrider_results.tsv.gz',
            'analysis_type': 'drop',
            'meta': META,
            'secondary': {'fraser': f'{ROOT}/fraser_results.tsv.gz'},
            'cohorts': ['COH1'],
        },
    ]


@pytest.mark.usefixtures('calls')
def test_already_registered_outputs_are_skipped(tmp_path, tpm, seqr_export, monkeypatch):
    """A retried task, after the first attempt registered some of its analyses."""
    done = {'rna_tpm': {f'{ROOT}/tpm/HG00106.tpm.tsv.gz'}, 'drop': {f'{ROOT}/outrider_results.tsv.gz'}}
    monkeypatch.setattr(store_drop_results, 'registered_paths', lambda _project, analysis_type: done[analysis_type])
    dataset, files = stored(tmp_path, tpm, seqr_export)
    assert store_dataset(dataset, files, cohort='COH1', meta=META) == [f'rna_tpm {ROOT}/tpm/HG00111.tpm.tsv.gz']


def test_registration_kwargs_match_create_new():
    """The keyword arguments passed to register() are create_new()'s parameters."""
    create_new = pytest.importorskip('cpg_utils.metamist_registration').create_new
    import inspect  # noqa: PLC0415

    parameters = set(inspect.signature(create_new).parameters)
    assert {'project', 'output', 'analysis_type', 'meta', 'sgs', 'secondary', 'cohorts'} <= parameters


def test_existing_query_matches_metamist_schema():
    from metamist.graphql import gql, validate  # noqa: PLC0415

    assert validate(gql(store_drop_results.EXISTING_QUERY), use_local_schema=True)
