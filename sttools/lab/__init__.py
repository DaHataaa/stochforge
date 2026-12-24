"""Local stochastic-thermodynamics research platform with Project B diagnostics."""

from .models import MODEL_REGISTRY, ModelSpec, get_model, list_models, model_from_dict
from .diagnostics import (
    KernelEvaluator,
    evaluate_model,
    scan_r4_threshold,
    sweep_physical_ring,
)
from .artifacts import list_runs, save_run
from .updater import (
    check_for_update,
    current_version,
    download_update,
    status_payload,
)
from .platform import (
    evaluate_custom_ctmc,
    evaluate_system,
    list_methods,
    list_systems,
    sweep_system,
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
    "save_run",
    "list_runs",
    "check_for_update",
    "current_version",
    "download_update",
    "status_payload",
    "evaluate_custom_ctmc",
    "evaluate_system",
    "list_methods",
    "list_systems",
    "sweep_system",
]
