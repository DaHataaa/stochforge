"""Project B Research Lab: reproducible experiments and diagnostics."""

from .models import MODEL_REGISTRY, ModelSpec, get_model, list_models, model_from_dict
from .diagnostics import (
    KernelEvaluator,
    evaluate_model,
    scan_r4_threshold,
    sweep_physical_ring,
)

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
]
