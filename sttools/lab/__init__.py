"""Project B Research Lab: reproducible experiments and diagnostics."""

from .models import MODEL_REGISTRY, ModelSpec, get_model, list_models
from .diagnostics import (
    KernelEvaluator,
    evaluate_model,
    scan_r4_threshold,
)

__all__ = [
    "MODEL_REGISTRY",
    "ModelSpec",
    "get_model",
    "list_models",
    "KernelEvaluator",
    "evaluate_model",
    "scan_r4_threshold",
]
