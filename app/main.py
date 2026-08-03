"""Application factory and wiring.

Assembles the FastAPI app from the modular pieces:
  - mounts /static and the Jinja2 template-backed home page
  - includes the extraction / metadata / genes routers
  - wires the bundled ``analysis`` (pop-gen workflows) and ``browser`` (IGV.js +
    PLINK2) packages via their dependency-injection ``init_context`` entry points,
    reusing the single data layer in :mod:`app.data` (no duplicate cloud loads)

Run with::

    uvicorn app.main:app --host 0.0.0.0 --port 9000

or simply ``bash run.sh`` from the project root.
"""
from __future__ import annotations

import threading

from fastapi import Depends, FastAPI
from fastapi.staticfiles import StaticFiles

from app import data
from app.config import settings
from app.routers import extraction, genes, metadata, pages
from app.services.filters import resolve_target_samples
from app.services.regions import smart_parse_region


def create_app() -> FastAPI:
    app = FastAPI(
        title=settings.title,
        description=(
            "REST API and interactive explorer for the MalariaGEN Pf8 "
            "*Plasmodium falciparum* genomic dataset. Modular fork."
        ),
        version=settings.version,
        docs_url="/docs",
        redoc_url="/redoc",
    )

    # Static assets (CSS/JS extracted from the former inline frontend).
    app.mount("/static", StaticFiles(directory=str(settings.static_dir)), name="static")

    # Per-request data-source selector (?source=local|cloud). Applied to every
    # router that touches variant data so the choice flows through uniformly.
    src_dep = [Depends(data.source_dependency)]

    # Core routers.
    app.include_router(pages.router)
    app.include_router(extraction.router, dependencies=src_dep)
    app.include_router(metadata.router)
    app.include_router(genes.router)

    # ── Analysis engine (pop-gen workflows) ──────────────────────────────────
    import analysis
    analysis.init_context(
        get_pf8=data.get_pf8,
        df_meta=data.df_meta,
        resolve_target_samples=resolve_target_samples,
        smart_parse_region=smart_parse_region,
    )
    app.include_router(analysis.router, dependencies=src_dep)

    # ── Genome browser (IGV.js + PLINK2 pipeline) ────────────────────────────
    import browser
    from analysis import common as _acommon
    browser.init_context(
        get_pf8=data.get_pf8,
        df_meta=data.df_meta,
        variant_index_fn=_acommon._variant_index,
        smart_parse_region=smart_parse_region,
    )
    threading.Thread(target=browser.ensure_static_files, daemon=True).start()
    app.include_router(browser.router, dependencies=src_dep)

    return app


app = create_app()
