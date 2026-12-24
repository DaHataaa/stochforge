"""Model registry for the Project B Research Lab.

Every model is a finite phase-type block ``H_ac(t) = v_a exp(t Q) r_c``
specified by rational matrices ``Q``, ``V`` and ``R``.  The registry also
contains a few physically interpreted presets and stable identifiers that the
web interface and experiment runner use.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = Path(__file__).resolve().parent / "data"


def artifact_path(name: str) -> Path:
    """Locate a Project B artifact in the repository or packaged data."""
    repo_path = ROOT / "results" / "project_b" / name
    if repo_path.exists():
        return repo_path
    data_path = DATA_DIR / name
    if data_path.exists():
        return data_path
    raise FileNotFoundError(f"Project B artifact not found: {name}")


def _frac(x: Any) -> Fraction:
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    return Fraction(str(x))


def _mat_to_float(rows: list[list[Fraction]]) -> list[list[float]]:
    return [[float(x) for x in row] for row in rows]


@dataclass
class ModelSpec:
    id: str
    name: str
    description: str
    Q: list[list[Fraction]]
    V: list[list[Fraction]]
    R: list[list[Fraction]]
    port_labels: list[str] = field(default_factory=list)
    fluxes: list[float] | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def n_ports(self) -> int:
        return len(self.V)

    @property
    def n_hidden(self) -> int:
        return len(self.Q)

    def to_public_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "name": self.name,
            "description": self.description,
            "n_ports": self.n_ports,
            "n_hidden": self.n_hidden,
            "port_labels": self.port_labels,
            "fluxes": self.fluxes,
            "Q": _mat_to_float(self.Q),
            "V": _mat_to_float(self.V),
            "R": _mat_to_float(self.R),
            "metadata": self.metadata,
        }


def _physical_ring(eps: Fraction = Fraction(1, 20)) -> ModelSpec:
    A = [
        [8, 6, 0, 0, 4],
        [6, 6, 2, 0, 2],
        [0, 2, 3, 2, 0],
        [0, 0, 2, 12, 8],
        [4, 2, 0, 8, 8],
    ]
    rs = [sum(row) for row in A]
    V = [[Fraction(0) for _ in range(5)] for _ in range(5)]
    R = [[Fraction(0) for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for k in range(5):
            if A[a][k] > 0:
                V[a][k] = Fraction(A[a][k], rs[a])
                R[k][a] = Fraction(1) + eps if k == a else eps
    q = [sum(R[k]) for k in range(5)]
    Q = [[-q[i] if i == j else Fraction(0) for j in range(5)] for i in range(5)]
    fluxes = None
    metrics = {}
    try:
        art = artifact_path("physical_ring.json")
        data = json.loads(art.read_text(encoding="utf-8"))
        fluxes = [float(x) for x in data.get("fluxes_J_aD", [])]
        metrics = {
            "epsilon": data.get("epsilon"),
            "true_sigma_hidden": data.get("true_sigma_hidden"),
            "observed_R_obs": data.get("observed_R_obs"),
            "true_sigma_cond": data.get("true_sigma_cond"),
            "B4i_sigma_cond_lower_bound": data.get("B4i_sigma_cond_lower_bound"),
        }
    except FileNotFoundError:
        pass
    return ModelSpec(
        id="physical_ring",
        name="Finite-affinity five-site ring",
        description=(
            "Five observed ports and five hidden mediator states; every active "
            "edge has reverse rate epsilon=0.05, hence finite affinity."
        ),
        Q=Q,
        V=V,
        R=R,
        port_labels=["1", "2", "3", "4", "5"],
        fluxes=fluxes,
        metadata={
            "family": "physical",
            "epsilon": float(eps),
            "observed_metrics": metrics,
        },
    )


def _load_artifact_model(
    model_id: str,
    artifact: str,
    name: str,
    description: str,
    *,
    family: str,
) -> ModelSpec:
    data = json.loads(artifact_path(artifact).read_text(encoding="utf-8"))
    qdiag = [_frac(x) for x in data["Q_diagonal"]]
    n = len(qdiag)
    Q = [[qdiag[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    V = [[_frac(x) for x in row] for row in data["V"]]
    R = [[_frac(x) for x in row] for row in data["R"]]
    # Uniform observed weights are a convenient default for the lab's B4i
    # display; for physical_ring the true fluxes are used instead.
    return ModelSpec(
        id=model_id,
        name=name,
        description=description,
        Q=Q,
        V=V,
        R=R,
        port_labels=[str(i + 1) for i in range(len(V))],
        fluxes=[1.0] * len(V),
        metadata={
            "family": family,
            "artifact": f"results/project_b/{artifact}",
            "embedded_artifact": f"sttools/lab/data/{artifact}",
            "note": "fluxes shown as uniform placeholder; use physical_ring for true fluxes",
        },
    )


def _b4h() -> ModelSpec:
    return _load_artifact_model(
        "b4h",
        "multitime_cp_counterexample.json",
        "B4h: multi-time CP beyond all-time pointwise CP",
        "M(t) is pointwise CP for all t, but the two-test-function moment matrix is not CP.",
        family="counterexample",
    )


def _b4f() -> ModelSpec:
    return _load_artifact_model(
        "b4f",
        "alltime_counterexample.json",
        "B4f: all-time CP counterexample",
        "M(0) is CP and diagonally dominant, but M(t) loses CP at large t.",
        family="counterexample",
    )


def _canonical_default() -> ModelSpec:
    a, b, c, d, rho = (
        Fraction(9, 10),
        Fraction(1, 10),
        Fraction(1),
        Fraction(1),
        Fraction(1, 10000),
    )
    Q = [
        [-(c + rho * b), c],
        [rho * c, -(rho * c + rho * a + d)],
    ]
    V = [[b / (a + b), a / (a + b)], [Fraction(0), Fraction(1)]]
    R = [[rho * b, Fraction(0)], [rho * a, d]]
    return ModelSpec(
        id="canonical_default",
        name="Canonical blind-cycle D-block (default)",
        description="Two-state hidden D-block with ports A,B; default canonical parameters.",
        Q=Q,
        V=V,
        R=R,
        port_labels=["A", "B"],
        fluxes=None,
        metadata={"family": "canonical", "parameters": {"a": str(a), "b": str(b), "rho": str(rho)}},
    )


def _three_port() -> ModelSpec:
    Q = [[Fraction(-1), Fraction(1, 4)], [Fraction(1, 4), Fraction(-1)]]
    V = [
        [Fraction(1, 2), Fraction(1, 2)],
        [Fraction(1, 8), Fraction(7, 8)],
        [Fraction(1, 4), Fraction(3, 4)],
    ]
    R = [
        [Fraction(1, 4), Fraction(1, 4), Fraction(1, 4)],
        [Fraction(1, 16), Fraction(5, 16), Fraction(3, 8)],
    ]
    return ModelSpec(
        id="three_port",
        name="Three-port non-canonical example",
        description="All diagonal kernels are CM, but det M_{1,2}(0) = -1/512 < 0.",
        Q=Q,
        V=V,
        R=R,
        port_labels=["1", "2", "3"],
        fluxes=[1.0, 1.0, 1.0],
        metadata={"family": "counterexample"},
    )


MODEL_REGISTRY: dict[str, ModelSpec] = {
    m.id: m
    for m in (
        _physical_ring(),
        _b4h(),
        _b4f(),
        _canonical_default(),
        _three_port(),
    )
}


def list_models() -> list[dict[str, Any]]:
    return [
        {
            "id": m.id,
            "name": m.name,
            "description": m.description,
            "n_ports": m.n_ports,
            "n_hidden": m.n_hidden,
            "family": m.metadata.get("family"),
        }
        for m in MODEL_REGISTRY.values()
    ]


def get_model(model_id: str) -> ModelSpec:
    if model_id not in MODEL_REGISTRY:
        raise KeyError(f"unknown model: {model_id}")
    return MODEL_REGISTRY[model_id]


def model_from_dict(payload: dict[str, Any], model_id: str = "custom") -> ModelSpec:
    """Build a ModelSpec from a user-supplied JSON dictionary.

    Expected keys: ``Q``, ``V``, ``R`` (rectangular numeric arrays), optional
    ``port_labels``, ``fluxes``, ``name``, ``description``.
    """
    Q = [[_frac(x) for x in row] for row in payload["Q"]]
    V = [[_frac(x) for x in row] for row in payload["V"]]
    R = [[_frac(x) for x in row] for row in payload["R"]]
    n = len(Q)
    if n == 0 or any(len(row) != n for row in Q):
        raise ValueError("Q must be a nonempty square matrix")
    if any(len(row) != n for row in V):
        raise ValueError("V must have one column per hidden state")
    if len(R) != n:
        raise ValueError("R must have one row per hidden state")
    r = len(V)
    if any(len(row) != r for row in R):
        raise ValueError("R must have one column per port")
    fluxes = payload.get("fluxes")
    if fluxes is not None:
        fluxes = [float(x) for x in fluxes]
        if len(fluxes) != r:
            raise ValueError("fluxes length must equal number of ports")
    return ModelSpec(
        id=str(payload.get("id", model_id)),
        name=str(payload.get("name", "Custom model")),
        description=str(payload.get("description", "User-supplied Q, V, R model")),
        Q=Q,
        V=V,
        R=R,
        port_labels=[str(x) for x in payload.get("port_labels", [str(i + 1) for i in range(r)])],
        fluxes=fluxes,
        metadata={"family": "custom", **payload.get("metadata", {})},
    )
