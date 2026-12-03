"""The manuscript scoring preset renders exactly the recorded commands.

``tests/expected/scoring/manuscript_scoring_jobs.json`` was generated from
commit 197f597 (before user cohorts existed) with ``render_scoring`` on every
AG1 and Cerberus route in ``workflow/rules/scoring.smk``. Any change to a
manuscript rule's inputs, outputs, wildcards, resources or shell command fails
here. On a mismatch the rendered record is written beside the test's
temporary tree; replace the expected file only for a deliberate change to a
manuscript route.
"""

from __future__ import annotations

import json
import re
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
EXPECTED = REPO / "tests/expected/scoring/manuscript_scoring_jobs.json"


def test_manuscript_preset_renders_recorded_jobs(check_manuscript_preset):
    check_manuscript_preset()


def test_recorded_jobs_cover_every_manuscript_scoring_rule():
    """Every non-cohort inference_/scoring_prepare_ rule has recorded jobs."""
    text = (REPO / "workflow/rules/scoring.smk").read_text()
    rules = set(re.findall(r"^rule ((?:inference|scoring_prepare)_\w+):", text, re.MULTILINE))
    manuscript = {r for r in rules if "cohort" not in r}
    recorded = {job["rule"] for job in json.loads(EXPECTED.read_text())["jobs"]}
    assert manuscript == recorded
    counts = {}
    for job in json.loads(EXPECTED.read_text())["jobs"]:
        counts[job["rule"]] = counts.get(job["rule"], 0) + 1
    assert counts["inference_alphagenome_permutation"] == 10
    assert counts["inference_alphagenome_gradient"] == 9
    assert counts["inference_cerberus_scores"] == 10
