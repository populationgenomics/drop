#!/usr/bin/env python3

"""
Store a cohort's DROP results in each Metamist dataset's own bucket, and register them in its Metamist project.

Run by the STORE_DROP_RESULTS process at the end of main.nf, after the seqr export. A cohort is one DROP group
(prepare.nf), and may span datasets. For each dataset with SGs in the cohort:
- its rows of OUTRIDER_results.tsv and FRASER's results_per_junction.tsv, one TPM file per SG, and its seqr export
  folder are copied under gs://cpg-<dataset>-<main|test>/transcriptome/drop/<cohort>/<arGuid>_attempt<N>/, so an
  attempt never overwrites an earlier one (subworkflows/cpg/runs)
- each SG's TPM is registered as an rna_tpm analysis, linked to the SG
- OUTRIDER and FRASER are registered together as one drop analysis, linked to the cohort: OUTRIDER is the primary
  output, FRASER the secondary output 'fraser'
- both carry meta cohort, sample_type, sg_type, drop_group, annotation, ar-guid, fraser_version, cpg_version, and
  the attempt: attempt, run_id, forced (stages rerun), replaces (the attempt it supersedes). prepare.nf's repeat
  gate reads sample_type and sg_type from rna_tpm
Files are copied before anything is registered, and an output already registered as an active analysis of its type
in the project is skipped, so a retried task registers nothing twice. Once the attempt is registered, the cohort's
earlier active analyses (same cohort, and for rna_tpm the same SG, outside this attempt's folder) are deactivated:
replaced, never left without one. A forced attempt fails first if the attempt it replaces isn't registered.

    store_drop_results.py --sg-map sg_map.tsv --cohort COH0001 --ar-guid <guid> --run-id <guid>_attempt1 \\
        --attempt 1 --forced '' --replaces '' --cpg-version 0.1.0 --access-level standard \\
        --annotation ensembl105 --drop-group lcl__polyarna --fraser-version FRASER2 \\
        --outrider OUTRIDER_results.tsv --fraser results_per_junction.tsv --tpm tpm.tsv.gz --seqr-export seqr_export
"""

import csv
import gzip
import logging
from argparse import ArgumentParser
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

logger = logging.getLogger(__name__)

TPM_TYPE = 'rna_tpm'
DROP_TYPE = 'drop'

EXISTING_QUERY = """
query ExistingDropAnalyses($project: String!, $type: String!) {
    project(name: $project) {
        analyses(type: {eq: $type}, active: {eq: true}) {
            id
            outputs
            meta
            sequencingGroups {
                id
            }
        }
    }
}
"""

DEACTIVATE_MUTATION = """
mutation DeactivateDropAnalysis($id: Int!) {
    analysis {
        updateAnalysis(analysisId: $id, analysis: {status: COMPLETED, active: false}) {
            id
            active
        }
    }
}
"""


class StoreError(Exception):
    """Results that can't be stored or registered as they are."""


@dataclass
class Dataset:
    """Where one dataset's share of the cohort goes."""

    name: str
    metamist_project: str
    root: str
    sgs: list[str]


def dataset_of(project: str) -> str:
    """A Metamist project's dataset: the project name without any -test suffix."""
    return project.removesuffix('-test')


def plan_datasets(sg_map: dict[str, dict], cohort: str, run_id: str, access_level: str) -> list[Dataset]:
    """One entry per dataset with SGs in the cohort, at the run's access level, in the attempt's folder."""
    test = access_level == 'test'
    sgs: dict[str, list[str]] = defaultdict(list)
    for sg_id, row in sg_map.items():
        sgs[dataset_of(row['metamist_project'])].append(sg_id)
    return [
        Dataset(
            name=name,
            metamist_project=f'{name}-test' if test else name,
            root=f'gs://cpg-{name}-{"test" if test else "main"}/transcriptome/drop/{cohort}/{run_id}',
            sgs=sorted(ids),
        )
        for name, ids in sorted(sgs.items())
    ]


def cohort_types(sg_map: dict[str, dict]) -> tuple[str, str]:
    """The cohort's one sample type and SG type (prepare.nf fails a cohort with more)."""
    types = {(row['sample_type'], row['sg_type']) for row in sg_map.values()}
    if len(types) != 1:
        raise StoreError(f'sg_map.tsv must have one sample type and SG type, found {sorted(types)}')
    return types.pop()


def read_rows(path: Path) -> tuple[list[str], list[dict]]:
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        return list(reader.fieldnames or []), list(reader)


def write_rows(path: Path, header: list[str], rows: list[dict]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, 'wt', newline='') as handle:
        writer = csv.DictWriter(handle, header, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    return path


def dataset_files(  # noqa: PLR0913, PLR0917
    dataset: Dataset, outrider: Path, fraser: Path, tpm: Path, seqr_export: Path, work: Path
) -> dict[str, Path]:
    """Writes the dataset's files under work/; returns remote path (relative to its root) -> local file."""
    sgs = set(dataset.sgs)
    files: dict[str, Path] = {}
    for name, path, column in [('outrider_results', outrider, 'sampleID'), ('fraser_results', fraser, 'sampleID')]:
        header, rows = read_rows(path)
        local = work / dataset.name / f'{name}.tsv.gz'
        files[local.name] = write_rows(local, header, [row for row in rows if row.get(column) in sgs])

    files.update(split_tpm(dataset, tpm, work))

    # the seqr export's folder for this dataset, named by its Metamist project
    for folder in sorted(seqr_export.glob('*/')):
        if folder.is_dir() and dataset_of(folder.name) == dataset.name:
            for local in sorted(p for p in folder.rglob('*') if p.is_file()):
                files[f'seqr/{local.relative_to(folder)}'] = local
    return files


def split_tpm(dataset: Dataset, tpm: Path, work: Path) -> dict[str, Path]:
    """One TPM file per SG, streamed: the cohort's table can be millions of rows."""
    sgs = set(dataset.sgs)
    folder = work / dataset.name / 'tpm'
    folder.mkdir(parents=True, exist_ok=True)
    handles, writers = {}, {}
    try:
        with gzip.open(tpm, 'rt', newline='') as source:
            reader = csv.DictReader(source, delimiter='\t')
            for row in reader:
                sg_id = row['sample_id']
                if sg_id not in sgs:
                    continue
                if sg_id not in writers:
                    # kept open across rows and closed below; a context manager can't span the writes
                    handles[sg_id] = gzip.open(folder / f'{sg_id}.tpm.tsv.gz', 'wt', newline='')  # noqa: SIM115
                    writers[sg_id] = csv.DictWriter(
                        handles[sg_id], reader.fieldnames, delimiter='\t', lineterminator='\n'
                    )
                    writers[sg_id].writeheader()
                writers[sg_id].writerow(row)
    finally:
        for handle in handles.values():
            handle.close()
    if missing := sorted(sgs - set(writers)):
        raise StoreError(f'{dataset.name}: no TPM for {", ".join(missing)}')
    return {f'tpm/{sg_id}.tpm.tsv.gz': folder / f'{sg_id}.tpm.tsv.gz' for sg_id in sorted(writers)}


def upload(local: Path, remote: str) -> None:
    from cpg_utils import to_path  # noqa: PLC0415 (only in the task container)

    to_path(remote).write_bytes(local.read_bytes())


def analysis_path(analysis: dict) -> str | None:
    outputs = analysis.get('outputs')
    if not isinstance(outputs, dict):
        return None
    return outputs.get('path') or outputs.get('basename')


def active_analyses(project: str, analysis_type: str) -> list[dict]:
    """The project's active analyses of this type, with their outputs, meta and SGs."""
    from metamist.graphql import gql, query  # noqa: PLC0415 (only in the task container)

    result = query(gql(EXISTING_QUERY), variables={'project': project, 'type': analysis_type})
    return result['project']['analyses']


def deactivate(analysis_id: int) -> None:
    from metamist.graphql import gql, query  # noqa: PLC0415 (only in the task container)

    query(gql(DEACTIVATE_MUTATION), variables={'id': analysis_id})


def register(**kwargs) -> None:
    from cpg_utils.metamist_registration import create_new  # noqa: PLC0415 (only in the task container)

    create_new(**kwargs)


def under(path: str | None, root: str) -> bool:
    return bool(path) and path.startswith(f'{root}/')


def check_replaced(dataset: Dataset, existing: dict[str, list[dict]], replaced_root: str) -> None:
    """A forced attempt replaces a registered one: each SG's rna_tpm and the drop analysis, under its folder."""
    tpm = {analysis_path(a) for a in existing[TPM_TYPE]}
    missing = [sg_id for sg_id in dataset.sgs if f'{replaced_root}/tpm/{sg_id}.tpm.tsv.gz' not in tpm]
    if f'{replaced_root}/outrider_results.tsv.gz' not in {analysis_path(a) for a in existing[DROP_TYPE]}:
        missing.append('drop')
    if missing:
        raise StoreError(
            f'{dataset.metamist_project}: the attempt being replaced ({replaced_root}) has no active registration '
            f'for {", ".join(missing)}, so --force has nothing safe to replace'
        )


def superseded(dataset: Dataset, existing: dict[str, list[dict]], cohort: str) -> list[dict]:
    """The cohort's earlier active analyses this attempt replaces: same cohort (and for rna_tpm one of these SGs),
    outside this attempt's folder."""
    sgs = set(dataset.sgs)
    return [
        analysis
        for analysis_type, analyses in existing.items()
        for analysis in analyses
        if (analysis.get('meta') or {}).get('cohort') == cohort
        and not under(analysis_path(analysis), dataset.root)
        and (analysis_type == DROP_TYPE or sgs & {sg['id'] for sg in analysis.get('sequencingGroups') or []})
    ]


def store_dataset(
    dataset: Dataset, files: dict[str, Path], *, cohort: str, meta: dict[str, str], replaced_root: str = ''
) -> tuple[list[str], list[int]]:
    """Copies the dataset's files to its bucket, registers them, then deactivates what they replace.
    Returns what was registered, and the IDs deactivated. replaced_root: the folder of the attempt a forced run
    replaces, which must be registered."""
    existing = {t: active_analyses(dataset.metamist_project, t) for t in (TPM_TYPE, DROP_TYPE)}
    if replaced_root:
        check_replaced(dataset, existing, replaced_root)

    for relative, local in files.items():
        remote = f'{dataset.root}/{relative}'
        logger.info(f'{local} -> {remote}')
        upload(local, remote)

    done = {analysis_path(a) for analyses in existing.values() for a in analyses}
    registered = []
    for sg_id in dataset.sgs:
        output = f'{dataset.root}/tpm/{sg_id}.tpm.tsv.gz'
        if output in done:
            logger.info(f'{sg_id}: {output} is already registered')
            continue
        register(project=dataset.metamist_project, output=output, analysis_type=TPM_TYPE, meta=meta, sgs=[sg_id])
        registered.append(f'{TPM_TYPE} {output}')

    # last, so a dataset with its drop analysis registered has every rna_tpm too
    output = f'{dataset.root}/outrider_results.tsv.gz'
    if output in done:
        logger.info(f'{dataset.name}: {output} is already registered')
    else:
        register(
            project=dataset.metamist_project,
            output=output,
            analysis_type=DROP_TYPE,
            meta=meta,
            secondary={'fraser': f'{dataset.root}/fraser_results.tsv.gz'},
            cohorts=[cohort],
        )
        registered.append(f'{DROP_TYPE} {output}')

    # only now, so the cohort is never without an active registration
    replaced = superseded(dataset, existing, cohort)
    for analysis in replaced:
        logger.info(f'{dataset.metamist_project}: deactivating {analysis["id"]} ({analysis_path(analysis)}), replaced')
        deactivate(analysis['id'])
    return registered, [analysis['id'] for analysis in replaced]


def read_sg_map(path: Path) -> dict[str, dict]:
    with path.open(newline='') as handle:
        return {row['sg_id']: row for row in csv.DictReader(handle, delimiter='\t')}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--sg-map', required=True, type=Path, help='sg_map.tsv from prepare.nf')
    parser.add_argument('--cohort', required=True, help='Metamist cohort ID')
    parser.add_argument('--ar-guid', required=True, help='analysis-runner GUID')
    parser.add_argument('--run-id', required=True, help="<arGuid>_attempt<N>: the attempt's folder")
    parser.add_argument('--attempt', required=True, type=int)
    parser.add_argument('--forced', default='', help='comma-separated stages this attempt reran (--force)')
    parser.add_argument('--replaces', default='', help='run ID of the attempt this one replaces')
    parser.add_argument('--cpg-version', required=True, help='the CPG version (conf/cpg.config cpg_version)')
    parser.add_argument('--access-level', required=True, help='test writes to -test buckets and projects')
    parser.add_argument('--annotation', required=True, help='gene annotation name, e.g. ensembl105')
    parser.add_argument('--drop-group', required=True, help="the cohort's DROP group")
    parser.add_argument('--fraser-version', required=True)
    parser.add_argument('--outrider', required=True, type=Path, help='OUTRIDER_results.tsv')
    parser.add_argument('--fraser', required=True, type=Path, help='FRASER results_per_junction.tsv')
    parser.add_argument('--tpm', required=True, type=Path, help='tpm.tsv.gz')
    parser.add_argument('--seqr-export', required=True, type=Path, help='the seqr export folder')
    args = parser.parse_args()

    sg_map = read_sg_map(args.sg_map)
    sample_type, sg_type = cohort_types(sg_map)
    meta = {
        'cohort': args.cohort,
        'sample_type': sample_type,
        'sg_type': sg_type,
        'drop_group': args.drop_group,
        'annotation': args.annotation,
        'ar-guid': args.ar_guid,
        'fraser_version': args.fraser_version,
        'attempt': str(args.attempt),
        'run_id': args.run_id,
        'forced': args.forced,
        'replaces': args.replaces,
        'cpg_version': args.cpg_version,
    }
    work = Path('store')
    replaced_roots = (
        {d.name: d.root for d in plan_datasets(sg_map, args.cohort, args.replaces, args.access_level)}
        if args.forced and args.replaces
        else {}
    )
    for dataset in plan_datasets(sg_map, args.cohort, args.run_id, args.access_level):
        files = dataset_files(dataset, args.outrider, args.fraser, args.tpm, args.seqr_export, work)
        registered, deactivated = store_dataset(
            dataset, files, cohort=args.cohort, meta=meta, replaced_root=replaced_roots.get(dataset.name, '')
        )
        for line in registered:
            logger.info(f'{dataset.metamist_project}: registered {line}')
        if deactivated:
            logger.info(f'{dataset.metamist_project}: deactivated {deactivated}')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    main()
