"""
Pf8 analysis engine: a workflow registry driven by two generic endpoints.

``app.py`` wires this in with::

    import analysis
    analysis.init_context(pf8=..., df_meta=..., resolve_target_samples=...,
                          smart_parse_region=...)
    app.include_router(analysis.router)
"""

from __future__ import annotations

import base64
from typing import Any

from fastapi import APIRouter, Body, HTTPException

from . import common, registry
from .base import WorkflowResult

router = APIRouter(prefix="/api/v1/analysis", tags=["Analysis"])


def init_context(**kwargs: Any) -> None:
    """Inject app.py's live objects/helpers, then import (register) workflows."""
    common.init_context(**kwargs)
    # Importing the workflows package self-registers each workflow. Done after
    # the context is set so workflow modules may use it at import time if needed.
    from . import workflows  # noqa: F401


@router.get("/workflows")
def list_workflows_endpoint() -> dict[str, Any]:
    """List every registered workflow together with its input schema."""
    return {"workflows": registry.list_workflows()}


@router.post("/run/{name}")
def run_workflow_endpoint(name: str, inputs: dict[str, Any] = Body(default={})) -> dict[str, Any]:
    """Run a workflow by name and return chart JSON + an inline downloadable."""
    if name not in registry.WORKFLOWS:
        raise HTTPException(status_code=404, detail=f"Unknown workflow '{name}'")
    try:
        result: WorkflowResult = registry.run_workflow(name, inputs)
    except ValueError as exc:                       # bad / over-large inputs
        raise HTTPException(status_code=422, detail=str(exc))
    except HTTPException:
        raise
    except Exception as exc:                         # noqa: BLE001 (surface message)
        raise HTTPException(status_code=500, detail=str(exc))

    return {
        "chart": result.chart,
        "table_preview": result.table_preview,
        "meta": result.meta,
        "download": {
            "filename": result.file_name,
            "mime": result.file_mime,
            "content_b64": (
                base64.b64encode(result.file_bytes).decode("ascii")
                if result.file_bytes else ""
            ),
        },
    }
