"""
Workflow registry: a single dict of available workflows plus the helpers the
generic endpoints use to list and run them.

Adding a new analysis = define one ``Workflow`` subclass and ``register()`` it
(done by importing its module in ``analysis/workflows/__init__.py``). No routing
or frontend changes are required.
"""

from __future__ import annotations

from typing import Any

from . import common
from .base import Workflow, WorkflowResult

WORKFLOWS: dict[str, Workflow] = {}


def register(wf: Workflow) -> Workflow:
    """Register a workflow instance under its ``name``."""
    if not wf.name:
        raise ValueError(f"Workflow {wf!r} has no name")
    if wf.name in WORKFLOWS:
        raise ValueError(f"Duplicate workflow name: {wf.name!r}")
    WORKFLOWS[wf.name] = wf
    return wf


def _describe(wf: Workflow) -> dict[str, Any]:
    """Public description of one workflow, with its input schema as titled groups.

    A workflow's ``get_input_schema()`` may return either ``{"groups": [...]}``
    (preferred) or a flat ``{"params": [...]}`` (wrapped into one group). The
    shared "Samples" filter group is prepended when ``uses_sample_filters``.
    """
    raw = wf.get_input_schema() or {}
    groups = raw.get("groups")
    if groups is None:
        params = raw.get("params", [])
        groups = [{"title": "Parameters", "fields": params}] if params else []
    groups = list(groups)
    if wf.uses_sample_filters:
        groups = [{"title": "Samples", "fields": common.sample_filter_fields()}] + groups
    return {
        "name": wf.name,
        "label": wf.label,
        "description": wf.description,
        "badge": wf.badge,
        "chart_kind": wf.chart_kind,
        "schema": {"groups": groups},
    }


def list_workflows() -> list[dict[str, Any]]:
    """All registered workflows, in registration order."""
    return [_describe(wf) for wf in WORKFLOWS.values()]


def run_workflow(name: str, inputs: dict[str, Any]) -> WorkflowResult:
    """Run a workflow by name (caller validates that ``name`` exists)."""
    return WORKFLOWS[name].run(inputs or {})
