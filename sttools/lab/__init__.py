"""Project B Research Lab: reproducible experiments and diagnostics."""

from .models import MODEL_REGISTRY, ModelSpec, get_model, list_models, model_from_dict
from .diagnostics import (
    KernelEvaluator,
    evaluate_model,
    scan_r4_threshold,
    sweep_physical_ring,
)
from .artifacts import list_runs, save_run

__all__ = [
    "MODEL_REGISTRY",
    "ModelSpec",
    "get_model",
    "list_models",
    "model_from_dict",
    "KernelEvaluator",
    "evaluate_model",
    "scan_r4_threshold",
    "sweep_physical_ring",
    "save_run",
    "list_runs",
]
