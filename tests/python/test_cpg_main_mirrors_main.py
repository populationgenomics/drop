"""cpg_main.nf runs the core pipeline exactly as main.nf does. After an nf-core sync that changes main.nf's setup,
this fails until cpg_main.nf is brought into step."""

import difflib
import re
from pathlib import Path

ROOT = Path(__file__).parents[2]


def setup(path: Path, end: str) -> list[str]:
    """The workflow's setup, from PIPELINE_INITIALISATION to `end`, without comments or blank lines."""
    text = path.read_text()
    text = text[text.index('PIPELINE_INITIALISATION (') : text.index(end)]
    text = re.sub(r'//[^\n]*', '', text)
    return [line.strip() for line in text.splitlines() if line.strip()]


# the only intended differences: cpg_main.nf names the cohort's one DROP group, as DROP's aberrant expression drops
# every sample when ae_groups is empty
CPG_LINES = {
    'def ae_groups = params.ae_groups ? params.ae_groups.tokenize(",") : []': 'def ae_groups = cpgDropGroups()',
    'def as_groups = params.as_groups ? params.as_groups.tokenize(",") : []': 'def as_groups = cpgDropGroups()',
}


def test_cpg_main_runs_drop_as_main_does():
    upstream = [CPG_LINES.get(line, line) for line in setup(ROOT / 'main.nf', 'PIPELINE_COMPLETION (')]
    cpg = setup(ROOT / 'cpg_main.nf', '// CPG: results to seqr and Metamist')
    assert upstream == cpg, '\n'.join(difflib.unified_diff(upstream, cpg, 'main.nf', 'cpg_main.nf', lineterm=''))


def test_main_still_has_the_lines_cpg_main_replaces():
    """If upstream rewrites these lines, CPG_LINES (and cpg_main.nf) need another look."""
    upstream = setup(ROOT / 'main.nf', 'PIPELINE_COMPLETION (')
    assert set(CPG_LINES) <= set(upstream)
