"""HTML page routes (the single-page explorer)."""
from __future__ import annotations

from fastapi import APIRouter, Request
from fastapi.responses import HTMLResponse
from fastapi.templating import Jinja2Templates

from app import frontend
from app.config import settings

router = APIRouter(include_in_schema=False)
templates = Jinja2Templates(directory=str(settings.templates_dir))


@router.get("/", response_class=HTMLResponse)
def serve_frontend(request: Request):
    # Starlette >=0.29 signature: (request, name, context).
    return templates.TemplateResponse(
        request, "index.html", frontend.index_context()
    )
