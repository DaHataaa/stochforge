"""CLI for the local StochForge quantum-computing toolkit."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .benchmarks import qiskit_status, run_all
from .obstructions import kernel_diagnostic
from .circuits import bell_circuit, ghz_circuit
from .linalg import I2, X, Z, kron_all


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m stochforge.quantum")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("info", help="show optional Qiskit/Qiskit-Aer status")
    bench = sub.add_parser("bench", help="run the local quantum benchmark suite")
    bench.add_argument("--output", default="results/quantum/quantum_benchmark.json")
    sub.add_parser("demo", help="print a small Bell/GHZ/Lindblad diagnostic")
    args = parser.parse_args(argv)

    if args.command == "info":
        print(json.dumps(qiskit_status(), ensure_ascii=False, indent=2))
        return 0
    if args.command == "bench":
        payload = run_all(write_path=args.output)
        print(json.dumps({"output": str(Path(args.output)), "qiskit": payload["qiskit"], "channels": len(payload["channels"]), "bell": len(payload["bell"]), "qec": len(payload["qec_repetition3"])}, ensure_ascii=False, indent=2))
        return 0
    if args.command == "demo":
        from .lindblad import amplitude_damping_model
        from .linalg import density_from_bloch, fidelity, trace_distance
        import numpy as np

        bell = bell_circuit().statevector()
        ghz = ghz_circuit(3).statevector()
        model = amplitude_damping_model(0.2)
        rho0 = density_from_bloch((1.0, 0.0, 0.0))
        rho1 = model.propagate(rho0, 1.0)
        steady = np.diag([1.0, 0.0]).astype(complex)
        print(json.dumps({
            "bell_probabilities": bell.real.round(6).tolist(),
            "ghz_probabilities": ghz.real.round(6).tolist(),
            "amplitude_damping_fidelity_to_ground": float(fidelity(rho1, steady)),
            "amplitude_damping_trace_distance": float(trace_distance(rho1, steady)),
            "spohn_entropy_production": float(model.spohn_entropy_production(rho0, steady)),
        }, ensure_ascii=False, indent=2))
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
