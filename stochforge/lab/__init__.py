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
from .observables import (
    evaluate_current_fluctuations,
    evaluate_dtmc,
    evaluate_first_passage,
)
from .r4_lab import (
    cm_log_convexity_check,
    copositive_witness_analysis,
    cycle_copositive_witness,
    evaluate_spectral_model,
    evaluate_spectral_values,
    horn_principal_analysis,
    load_r4_counterexample_certificate,
    scan_r4_spectral,
    threshold_status,
    verify_r2_counterexample,
    verify_r3_counterexample,
    verify_r4_counterexample,
)
from .platform import (
    evaluate_custom_ctmc,
    evaluate_system,
    list_methods,
    list_systems,
    sweep_system,
)
from .studio import (
    build_network,
    compare_systems,
    evaluate_network,
    list_templates,
    list_workspaces,
    load_workspace,
    run_experiment,
    save_workspace,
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
    "evaluate_current_fluctuations",
    "evaluate_dtmc",
    "evaluate_first_passage",
    "cm_log_convexity_check",
    "copositive_witness_analysis",
    "cycle_copositive_witness",
    "evaluate_spectral_model",
    "evaluate_spectral_values",
    "horn_principal_analysis",
    "load_r4_counterexample_certificate",
    "scan_r4_spectral",
    "threshold_status",
    "verify_r2_counterexample",
    "verify_r3_counterexample",
    "verify_r4_counterexample",
    "evaluate_custom_ctmc",
    "evaluate_system",
    "list_methods",
    "list_systems",
    "sweep_system",
    "build_network",
    "compare_systems",
    "evaluate_network",
    "list_templates",
    "list_workspaces",
    "load_workspace",
    "run_experiment",
    "save_workspace",
]
