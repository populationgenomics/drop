#!/usr/bin/env python3

"""
Build the DROP sample sheet for one Metamist RNA cohort, plus the SG map the seqr export needs.

Run by the BUILD_DROP_SAMPLESHEET process in prepare.nf (see docs/CPG_METAMIST_SEQR_DESIGN.md, T2.1):
- the cohort is looked up directly, so it may span projects; missing, inactive and empty cohorts fail the run
- a cohort is built on purpose to reach DROP's minimum size, so nothing is skipped or split off. The run fails,
  naming every problem at once, unless every SG in it:
  - has the same sample type and SG type, so the cohort is one DROP group (as cpg-flow-rdrnaseq requires)
  - is an RNA SG, with a completed, active CRAM analysis from cpg-flow-rdrnaseq (the newest is used, at the
    location recorded in Metamist)
  - and the cohort has more than --min-cohort-size SGs (conf/modules.config: 30, or 1 at the test access level)
- RNA_ID is the SG ID; DROP_GROUP is <sample type>__<SG type>, e.g. lcl__polyarna
- a participant with two SGs in the cohort fails the run, as seqr can hold only one of them
- a participant analysed before in the same sample type and SG type (any of their SGs has an active rna_tpm analysis
  whose meta.sample_type and meta.sg_type match, a missing one counting as a match) fails the run unless
  --allow-repeats is given; every SG in the cohort is checked first, so the error names every repeat at once

Writes into --output-dir:
    samplesheet.tsv   DROP input (assets/schema_input.json)
    sg_map.tsv        SG -> participant, seqr project, seqr tissue / product codes, exome project membership

    build_drop_samplesheet.py --cohort COH0001 --seqr-data-type exome --output-dir .
"""

import csv
import logging
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path

from metamist.graphql import gql, query

logger = logging.getLogger(__name__)

SAMPLESHEET_COLUMNS = [
    'RNA_ID',
    'RNA_BAM_FILE',
    'RNA_BAI_FILE',
    'DNA_VCF_FILE',
    'DNA_TBI_FILE',
    'DNA_ID',
    'DROP_GROUP',
    'PAIRED_END',
    'COUNT_MODE',
    'COUNT_OVERLAPS',
    'STRAND',
    'HPO_TERMS',
    'GENE_COUNTS_FILE',
    'GENE_ANNOTATION',
    'GENOME',
    'SPLICE_COUNTS_DIR',
]
SG_MAP_COLUMNS = [
    'sg_id',
    'participant_eid',
    'metamist_project',
    'seqr_project_guid',
    'sample_type',
    'sg_type',
    'seqr_tissue',
    'seqr_product',
    'in_exome_project',
]

RNA_SG_TYPES = {'polyarna', 'totalrna', 'transcriptome'}
# CRAMs registered by cpg-flow-rdrnaseq's TrimAlignRNA; older registrations carry no stage
CRAM_STAGES = {'TrimAlignRNA', None}
# Metamist sample type -> seqr RnaSample.tissue_type; anything else (pbmc, *-chx) isn't exported
SEQR_TISSUES = {'fibroblast': 'F', 'muscle': 'M', 'lcl': 'L'}
# Metamist SG type -> seqr RnaSample.sequencing_type, added on cardinal-seqr dev (T7.1)
SEQR_PRODUCTS = {'polyarna': 'P', 'totalrna': 'R'}

# fixed for every cpg-flow-rdrnaseq CRAM: paired FASTQs only, reverse-stranded libraries, chr-prefixed contigs
STRAND = 'reverse'
PAIRED_END = 'true'
COUNT_MODE = 'IntersectionStrict'
COUNT_OVERLAPS = 'true'
GENOME = 'ucsc'

COHORT_QUERY = """
query DropSamplesheet($cohort: String!) {
    cohorts(id: {eq: $cohort}) {
        id
        status
        sequencingGroups {
            id
            type
            analyses(type: {eq: "cram"}, status: {eq: COMPLETED}, active: {eq: true}) {
                id
                output
                meta
                timestampCompleted
            }
            sample {
                type
                project {
                    name
                    meta
                }
                participant {
                    externalId
                    samples {
                        sequencingGroups {
                            id
                            type
                            technology
                            analyses(type: {eq: "rna_tpm"}, active: {eq: true}) {
                                id
                                meta
                            }
                        }
                    }
                }
            }
        }
    }
}
"""


class SamplesheetError(Exception):
    """An unusable cohort, or sequencing groups DROP or seqr can't take."""


def fetch_cohort_sgs(cohort_id: str) -> list[dict]:
    """The cohort's SGs. Fails if the cohort is missing, inactive, or empty."""
    cohorts = query(gql(COHORT_QUERY), variables={'cohort': cohort_id})['cohorts']
    if not cohorts:
        raise SamplesheetError(f'Cohort {cohort_id} not found')
    cohort = cohorts[0]
    if cohort['status'] != 'active':
        raise SamplesheetError(f'Cohort {cohort_id} is {cohort["status"]}, not active')
    if not cohort['sequencingGroups']:
        raise SamplesheetError(f'Cohort {cohort_id} has no sequencing groups')
    return cohort['sequencingGroups']


def latest_cram(sg: dict) -> str | None:
    """The newest completed, active TrimAlignRNA CRAM, or None."""
    crams = [
        a
        for a in sg['analyses']
        if (a.get('output') or '').endswith('.cram') and (a.get('meta') or {}).get('stage') in CRAM_STAGES
    ]
    if not crams:
        return None
    return max(crams, key=lambda a: (a.get('timestampCompleted') or '', a['id']))['output']


def has_exome_sg(participant: dict) -> bool:
    """The seqr exome project is built from short-read exome SGs, so only these participants are in it."""
    return any(
        other['type'] == 'exome' and other['technology'] == 'short-read'
        for sample in participant.get('samples') or []
        for other in sample['sequencingGroups']
    )


REPEAT_HINT = 'Allow repeats in the params file (allow_repeats: true) and restart this workflow to continue.'


def previous_analyses(sgs: list[dict]) -> dict[str, list[str]]:
    """Participants analysed before in the same sample type and SG type, from every SG in the cohort.

    rna_tpm is registered once per analysed SG, with the SG's sample_type and sg_type in its meta. Any of a
    participant's SGs having one with the same sample type and SG type as their SG here means DROP has analysed them
    this way before; another sample type or SG type doesn't count. A type the rna_tpm doesn't record can't rule it
    out, so it counts. Checks all of the cohort's SGs, including ones the sample sheet will skip.
    Returns participant -> one description per earlier SG.
    """
    # participant -> earlier SG -> {analysis ID: description}; a participant reached from two cohort SGs counts once
    found: dict[str, dict[str, dict[int, str]]] = defaultdict(lambda: defaultdict(dict))
    for sg in sgs:
        participant = sg['sample'].get('participant') or {}
        if eid := participant.get('externalId'):
            for other_id, analysis in participant_rna_tpms(participant):
                if counts_as_repeat(analysis, sg['sample']['type'], sg['type']):
                    found[eid][other_id][analysis['id']] = describe_previous(analysis)
    # one entry per earlier SG: 'CPG1-old: rna_tpm 101 from COH7, rna_tpm 102'
    return {
        eid: [f'{sg_id}: {", ".join(texts.values())}' for sg_id, texts in sorted(by_sg.items())]
        for eid, by_sg in sorted(found.items())
    }


def participant_rna_tpms(participant: dict) -> list[tuple[str, dict]]:
    """(SG ID, rna_tpm analysis) for every active rna_tpm on any of the participant's SGs."""
    return [
        (other['id'], analysis)
        for sample in participant.get('samples') or []
        for other in sample['sequencingGroups']
        for analysis in other.get('analyses') or []
    ]


REPEAT_TYPE_KEYS = ('sample_type', 'sg_type')


def counts_as_repeat(analysis: dict, sample_type: str, sg_type: str) -> bool:
    """Same sample type and SG type as the SG here. A type that isn't recorded can't rule it out, so it matches;
    one recorded type that differs is enough to rule it out."""
    meta = analysis.get('meta') or {}
    here = {'sample_type': sample_type, 'sg_type': sg_type}
    return all(not meta.get(key) or meta[key] == here[key] for key in REPEAT_TYPE_KEYS)


def describe_previous(analysis: dict) -> str:
    meta = analysis.get('meta') or {}
    text = f'rna_tpm {analysis["id"]}'
    if cohort := meta.get('cohort'):
        text += f' from {cohort}'
    if missing := [key for key in REPEAT_TYPE_KEYS if not meta.get(key)]:
        text += f', no {", ".join(missing)} in meta'
    return text


def describe_repeats(repeats: dict[str, list[str]]) -> str:
    return ', '.join(f'{eid} ({"; ".join(sgs)})' for eid, sgs in repeats.items())


def unique_sgs(sgs: list[dict]) -> list[dict]:
    """Each SG once, in the cohort's order."""
    first: dict[str, dict] = {}
    for sg in sgs:
        first.setdefault(sg['id'], sg)
    return list(first.values())


def cohort_errors(sgs: list[dict], min_cohort_size: int) -> list[str]:
    """Why the cohort can't be DROP's input as it is. A cohort is built on purpose to reach DROP's minimum size,
    so nothing is skipped or split off: every problem fails the run, all of them reported together."""
    errors = []
    by_type: dict[str, list[str]] = defaultdict(list)
    for sg in sgs:
        by_type[f'{sg["sample"]["type"]} {sg["type"]}'].append(sg['id'])
    if len(by_type) > 1:
        types = '; '.join(f'{types} ({", ".join(sorted(ids))})' for types, ids in sorted(by_type.items()))
        errors.append(f'The cohort mixes sample types or SG types, DROP needs one of each: {types}')
    if non_rna := sorted(sg['id'] for sg in sgs if sg['type'] not in RNA_SG_TYPES):
        errors.append(f'Not RNA sequencing groups: {", ".join(non_rna)}')
    if no_cram := sorted(sg['id'] for sg in sgs if sg['type'] in RNA_SG_TYPES and not latest_cram(sg)):
        errors.append(f'No completed and active TrimAlignRNA CRAM: {", ".join(no_cram)}')
    if len(sgs) <= min_cohort_size:
        errors.append(f'The cohort has {len(sgs)} sequencing groups, DROP needs more than {min_cohort_size}')
    return errors


def build_rows(
    sgs: list[dict], seqr_data_type: str, min_cohort_size: int, allow_repeats: bool
) -> tuple[list[dict], list[dict]]:
    """Sample sheet and SG map rows, each SG once. Checks every SG first and reports every problem at once."""
    sgs = unique_sgs(sgs)
    errors = cohort_errors(sgs, min_cohort_size)
    repeats = previous_analyses(sgs)
    sheet: list[dict] = []
    sg_map: list[dict] = []
    sgs_by_participant: dict[str, list[str]] = defaultdict(list)

    for sg in sgs:
        sg_id = sg['id']
        sample = sg['sample']
        participant = sample.get('participant') or {}
        participant_eid = participant.get('externalId') or ''
        if participant_eid:
            sgs_by_participant[participant_eid].append(sg_id)
        cram = latest_cram(sg) or ''

        sheet.append(
            {
                'RNA_ID': sg_id,
                'RNA_BAM_FILE': cram,
                'RNA_BAI_FILE': f'{cram}.crai',
                'DROP_GROUP': f'{sample["type"]}__{sg["type"]}',
                'PAIRED_END': PAIRED_END,
                'COUNT_MODE': COUNT_MODE,
                'COUNT_OVERLAPS': COUNT_OVERLAPS,
                'STRAND': STRAND,
                'GENOME': GENOME,
            },
        )
        project = sample['project']
        sg_map.append(
            {
                'sg_id': sg_id,
                'participant_eid': participant_eid,
                'metamist_project': project['name'],
                'seqr_project_guid': (project.get('meta') or {}).get(f'seqr-project-{seqr_data_type}') or '',
                'sample_type': sample['type'],
                'sg_type': sg['type'],
                'seqr_tissue': SEQR_TISSUES.get(sample['type'], ''),
                'seqr_product': SEQR_PRODUCTS.get(sg['type'], ''),
                'in_exome_project': str(has_exome_sg(participant)).lower(),
            },
        )

    errors += [
        f'Participant {eid} has several sequencing groups ({", ".join(sorted(sg_ids))}): seqr can hold only one'
        for eid, sg_ids in sorted(sgs_by_participant.items())
        if len(sg_ids) > 1
    ]
    if repeats and allow_repeats:
        logger.warning(f'Analysing participants again (allow_repeats): {describe_repeats(repeats)}')
    elif repeats:
        errors.append(f'You have analysed these participants before: {describe_repeats(repeats)}. {REPEAT_HINT}')
    if errors:
        raise SamplesheetError('\n'.join(errors))

    warn_about_seqr_mapping(sg_map, seqr_data_type)
    return sheet, sg_map


def warn_about_seqr_mapping(sg_map: list[dict], seqr_data_type: str) -> None:
    """These SGs still go through DROP and are registered, but the seqr export skips them or seqr may reject them."""
    checks = {
        'skipped by the seqr export, no participant': lambda row: not row['participant_eid'],
        'skipped by the seqr export, participant has no exome sequencing group': lambda row: (
            row['in_exome_project'] != 'true'
        ),
        f'no seqr-project-{seqr_data_type} in project meta': lambda row: not row['seqr_project_guid'],
        'exported under its Metamist sample type, seqr has no tissue code for it': lambda row: not row['seqr_tissue'],
        'exported under its Metamist SG type, seqr has no product code for it': lambda row: not row['seqr_product'],
    }
    for reason, check in checks.items():
        if sg_ids := sorted(row['sg_id'] for row in sg_map if check(row)):
            logger.warning(f'seqr ({reason}): {", ".join(sg_ids)}')


def write_tsv(rows: list[dict], columns: list[str], path: Path) -> None:
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t', restval='', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main(
    cohort_id: str, seqr_data_type: str, output_dir: str, min_cohort_size: int, allow_repeats: bool = False
) -> None:
    sheet, sg_map = build_rows(fetch_cohort_sgs(cohort_id), seqr_data_type, min_cohort_size, allow_repeats)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(sheet, SAMPLESHEET_COLUMNS, out / 'samplesheet.tsv')
    write_tsv(sg_map, SG_MAP_COLUMNS, out / 'sg_map.tsv')
    groups = sorted({row['DROP_GROUP'] for row in sheet})
    logger.info(f'{cohort_id}: {len(sheet)} SGs in {len(groups)} DROP groups ({", ".join(groups)}) -> {out}')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--cohort', required=True, help='Metamist cohort ID')
    parser.add_argument(
        '--seqr-data-type',
        default='exome',
        choices=['exome', 'genome'],
        help='which seqr project the RNA attaches to: project meta seqr-project-<type>',
    )
    parser.add_argument('--output-dir', default='.', help='where samplesheet.tsv and sg_map.tsv are written')
    parser.add_argument(
        '--min-cohort-size', type=int, required=True, help='fail unless the cohort has more SGs than this'
    )
    parser.add_argument(
        '--allow-repeats',
        action='store_true',
        help='analyse participants DROP has analysed before in the same sample type and SG type (rna_tpm meta)',
    )
    args = parser.parse_args()
    main(args.cohort, args.seqr_data_type, args.output_dir, args.min_cohort_size, args.allow_repeats)
