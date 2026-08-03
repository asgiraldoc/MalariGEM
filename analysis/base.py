"""
Workflow plugin contract for the Pf8 analysis engine.

Every analysis is a self-contained ``Workflow`` subclass with a consistent
contract:

* ``get_input_schema()`` declares the analysis-specific parameters. The shared
  sample-filter block (country / population / year / region / QC / sample IDs)
  is added automatically by the registry, so workflows only declare what is
  unique to them.
* ``run(inputs)`` executes the analysis and returns a :class:`WorkflowResult`.

A :class:`WorkflowResult` always exposes BOTH a chartable JSON payload (for the
frontend) and a downloadable data file (CSV / TSV / eigenvec / ...).
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any


@dataclass
class WorkflowResult:
    """The dual output every workflow must produce."""

    # (a) JSON shaped for charting in the frontend. For Plotly this is a figure
    #     spec: ``{"data": [...traces...], "layout": {...}}``.
    chart: dict[str, Any] = field(default_factory=dict)

    # A small preview of the result table rendered inline (list of row dicts).
    table_preview: list[dict[str, Any]] = field(default_factory=list)

    # Free-form summary metadata (n_samples, variance explained, timings, ...).
    meta: dict[str, Any] = field(default_factory=dict)

    # (b) The downloadable artifact.
    file_name: str = ""
    file_mime: str = "text/csv"
    file_bytes: bytes = b""


class Workflow(ABC):
    """Base class for a registered analysis workflow."""

    # Registry key, e.g. "pcoa". Must be unique and URL-safe.
    name: str = ""
    # Human-readable title shown in the picker.
    label: str = ""
    # One-line description shown under the picker.
    description: str = ""
    # Which existing badge class to show, e.g. "badge-blue" / "badge-green".
    badge: str = "badge-blue"
    # How the frontend should render the chart: "scatter" | "box" | "tree".
    chart_kind: str = "scatter"
    # Whether the shared sample-filter UI block applies to this workflow.
    uses_sample_filters: bool = True

    @abstractmethod
    def get_input_schema(self) -> dict[str, Any]:
        """Return ``{"params": [field, ...]}`` for the workflow-specific inputs.

        A field is a dict: ``{"name", "type", "label", "default", ...}`` where
        ``type`` is one of ``select | int | float | text | bool``. Optional keys:
        ``options`` (for select), ``min``/``max``/``step`` (numeric), ``hint``.
        """

    @abstractmethod
    def run(self, inputs: dict[str, Any]) -> WorkflowResult:
        """Execute the analysis and return a :class:`WorkflowResult`.

        Raise ``ValueError`` for bad/over-large inputs (mapped to HTTP 422).
        """
