"""Physical finite-affinity benchmark for Project B.

A driven five-site catalytic ring with five observed port states and five
hidden mediator states.  Every nonzero forward edge has a positive reverse
edge (rate epsilon), so the model has finite affinity and finite entropy
production.  As epsilon -> 0 the observed entropy production tends to zero
while the certified hidden gap stays positive.

The computation is a numerical illustration of the inference protocol of
Section 8 of the Project B paper.  The rigorous version of the estimate is
Theorem B4i; here the integrals and sup-ratios are evaluated with Gaussian
quadrature on a dense grid.

Output: ``results/project_b/physical_ring.json``.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from sttools.semimarkov import observed_kl_rate_semimarkov
from sttools.thermodynamics import entropy_production_rate

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "project_b" / "physical_ring.json"

A = np.array(
    [
        [8, 6, 0, 0, 4],
        [6, 6, 2, 0, 2],
        [0, 2, 3, 2, 0],
        [0, 0, 2, 12, 8],
        [4, 2, 0, 8, 8],
    ],
    dtype=float,
)
HORN = np.array(
    [
        [1, -1, 1, 1, -1],
        [-1, 1, -1, 1, 1],
        [1, -1, 1, -1, 1],
        [1, 1, -1, 1, -1],
        [-1, 1, 1, -1, 1],
    ],
    dtype=float,
)


def builder(eps: float):
    row_sums = A.sum(axis=1)
    c = 1.0 / row_sums
    W = np.zeros((10, 10))
    for a in range(5):
        for k in range(5):
            if A[a, k] > 0:
                W[a, 5 + k] = c[a] * A[a, k]
                W[5 + k, a] = (1.0 if k == a else 0.0) + eps
    for i in range(10):
        W[i, i] = -W[i].sum()
    return W


def analyse(eps: float = 0.05) -> dict:
    W = builder(eps)
    mapping = [0, 1, 2, 3, 4, 5, 5, 5, 5, 5]
    sigma_hidden = entropy_production_rate(W)
    detail = observed_kl_rate_semimarkov(W, mapping)
    R_obs = float(detail["rate"])
    sigma_cond_true = sigma_hidden - R_obs

    # stationary distribution of W
    vals, vecs = np.linalg.eig(W.T)
    idx = int(np.argmin(np.abs(vals)))
    pi = np.real(vecs[:, idx])
    pi = pi / pi.sum()
    assert np.all(pi > 0)

    # hidden block
    Q = W[5:, 5:]
    V = W[:5, 5:]
    R = W[5:, :5]
    J = pi[:5] * V.sum(axis=1)

    def Hmat(t: float) -> np.ndarray:
        ex = np.exp(np.diag(Q) * t)
        return (V * ex[None, :]) @ R

    def Mmat(t: float) -> np.ndarray:
        H = Hmat(t)
        M = H.copy()
        for a in range(5):
            for b in range(a + 1, 5):
                val = np.sqrt(max(H[a, b] * H[b, a], 0.0))
                M[a, b] = M[b, a] = val
        return M

    M0 = Mmat(0.0)
    min_eig_M0 = float(np.linalg.eigvalsh(M0)[0])
    horn_M0 = float(np.sum(HORN * M0))

    # B4i witness: phi = 1_[0,1], K(M) = int_0^1 int_0^1 M(s+t) ds dt.
    nodes, weights = np.polynomial.legendre.leggauss(60)
    s = 0.5 * (nodes + 1.0)
    ws = 0.5 * weights
    K = np.zeros((5, 5))
    for i, si in enumerate(s):
        for j, tj in enumerate(s):
            K += ws[i] * ws[j] * Mmat(si + tj)
    delta = float(-np.sum(HORN * K))

    # Conservative sup of M_ab/H_ab on the support u in [0,2] of phi*phi.
    grid = np.linspace(1e-7, 2.0, 4000)
    sup_ratio = np.ones((5, 5))
    for t in grid:
        H = Hmat(float(t))
        M = Mmat(float(t))
        for a in range(5):
            for b in range(5):
                if a != b and H[a, b] > 1e-15:
                    sup_ratio[a, b] = max(sup_ratio[a, b], M[a, b] / H[a, b])
    gamma = float(
        max(
            sum(
                abs(HORN[a, b]) * sup_ratio[a, b] * 1.0
                for b in range(5)
            )
            / J[a]
            for a in range(5)
        )
    )
    bound = delta / gamma if gamma > 0 else float("nan")

    return {
        "description": (
            "Finite-affinity five-site allosteric ring with reversible edges; "
            "physical numerical benchmark for the Project B diagnostic."
        ),
        "epsilon": eps,
        "stationary_port_probabilities": [float(x) for x in pi[:5]],
        "fluxes_J_aD": [float(x) for x in J],
        "true_sigma_hidden": float(sigma_hidden),
        "observed_R_obs": R_obs,
        "observed_R_edge": float(detail.get("edge_kl_rate", 0.0)),
        "observed_R_time": float(detail.get("timing_kl_rate", 0.0)),
        "true_sigma_cond": float(sigma_cond_true),
        "M0_min_eigenvalue": min_eig_M0,
        "Horn_inner_product_M0": horn_M0,
        "B4i_delta": delta,
        "B4i_gamma": gamma,
        "B4i_sigma_cond_lower_bound": bound,
        "certified_hidden_lower_bound": R_obs + bound,
        "relative_improvement_over_R_obs": (bound / R_obs if R_obs > 0 else None),
        "notes": (
            "Numerical illustration: Gaussian quadrature and a dense ratio "
            "grid; rigorous interval certification is obtained by the same "
            "Taylor/rational method as Theorems B4e and B4g."
        ),
    }


def main() -> None:
    data = analyse(0.05)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(data, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
