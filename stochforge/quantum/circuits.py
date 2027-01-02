"""A compact local quantum-circuit simulator with optional noise channels.

Qubit ``0`` is the leftmost tensor factor in the statevector
``|q_0 q_1 ... q_{n-1}>``.  The simulator is exact dense statevector /
density-matrix arithmetic for small circuits and supports Kraus noise models.
An optional Qiskit adapter is provided when ``qiskit`` is installed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Sequence

import numpy as np

from .channels import QuantumChannel
from .linalg import I2, X, Y, Z, H as H_GATE, S as S_GATE, T as T_GATE, dagger, is_density_matrix


@dataclass(frozen=True)
class GateSpec:
    name: str
    num_qubits: int
    matrix: np.ndarray


def _rx(theta: float) -> np.ndarray:
    c, s = np.cos(theta / 2.0), np.sin(theta / 2.0)
    return np.array([[c, -1.0j * s], [-1.0j * s, c]], dtype=complex)


def _ry(theta: float) -> np.ndarray:
    c, s = np.cos(theta / 2.0), np.sin(theta / 2.0)
    return np.array([[c, -s], [s, c]], dtype=complex)


def _rz(theta: float) -> np.ndarray:
    e = np.exp(-0.5j * theta)
    return np.array([[e, 0.0], [0.0, e.conj()]], dtype=complex)


def _u3(theta: float, phi: float, lam: float) -> np.ndarray:
    c, s = np.cos(theta / 2.0), np.sin(theta / 2.0)
    return np.array(
        [
            [c, -np.exp(1.0j * lam) * s],
            [np.exp(1.0j * phi) * s, np.exp(1.0j * (phi + lam)) * c],
        ],
        dtype=complex,
    )


FIXED_GATES: dict[str, GateSpec] = {
    "id": GateSpec("id", 1, I2),
    "i": GateSpec("id", 1, I2),
    "h": GateSpec("h", 1, H_GATE),
    "x": GateSpec("x", 1, X),
    "y": GateSpec("y", 1, Y),
    "z": GateSpec("z", 1, Z),
    "s": GateSpec("s", 1, S_GATE),
    "sdg": GateSpec("sdg", 1, dagger(S_GATE)),
    "t": GateSpec("t", 1, T_GATE),
    "tdg": GateSpec("tdg", 1, dagger(T_GATE)),
    "cx": GateSpec("cx", 2, np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)),
    "cnot": GateSpec("cx", 2, np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)),
    "cz": GateSpec("cz", 2, np.diag([1.0, 1.0, 1.0, -1.0]).astype(complex)),
    "cy": GateSpec(
        "cy",
        2,
        np.array(
            [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, -1.0j], [0, 0, 1.0j, 0]],
            dtype=complex,
        ),
    ),
    "swap": GateSpec(
        "swap",
        2,
        np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex),
    ),
    "ccx": GateSpec(
        "ccx",
        3,
        np.array(
            [
                [1, 0, 0, 0, 0, 0, 0, 0],
                [0, 1, 0, 0, 0, 0, 0, 0],
                [0, 0, 1, 0, 0, 0, 0, 0],
                [0, 0, 0, 1, 0, 0, 0, 0],
                [0, 0, 0, 0, 1, 0, 0, 0],
                [0, 0, 0, 0, 0, 1, 0, 0],
                [0, 0, 0, 0, 0, 0, 0, 1],
                [0, 0, 0, 0, 0, 0, 1, 0],
            ],
            dtype=complex,
        ),
    ),
}


def gate_matrix(name: str, params: Sequence[float] = ()) -> np.ndarray:
    key = name.lower()
    if key in ("rx", "ry", "rz"):
        if len(params) != 1:
            raise ValueError(f"{name} takes one parameter")
        return {"rx": _rx, "ry": _ry, "rz": _rz}[key](float(params[0]))
    if key in ("u", "u3"):
        if len(params) != 3:
            raise ValueError(f"{name} takes three parameters (theta, phi, lam)")
        return _u3(*(float(x) for x in params))
    if key in ("u1",):
        if len(params) != 1:
            raise ValueError("u1 takes one parameter")
        return _rz(float(params[0]))
    if key in ("u2",):
        if len(params) != 2:
            raise ValueError("u2 takes two parameters")
        return _u3(np.pi / 2.0, float(params[0]), float(params[1]))
    if key in ("p", "phase"):
        if len(params) != 1:
            raise ValueError("phase gate takes one parameter")
        return np.diag([1.0, np.exp(1.0j * float(params[0]))]).astype(complex)
    if key in ("rxx",):
        if len(params) != 1:
            raise ValueError("rxx takes one parameter")
        theta = float(params[0])
        c, s = np.cos(theta / 2.0), -1.0j * np.sin(theta / 2.0)
        return np.array([[c, 0, 0, s], [0, c, s, 0], [0, s, c, 0], [s, 0, 0, c]], dtype=complex)
    if key in FIXED_GATES:
        if params:
            raise ValueError(f"gate {name} takes no parameters")
        return FIXED_GATES[key].matrix.copy()
    raise ValueError(f"unknown gate: {name}")


def _bits(index: int, n: int) -> list[int]:
    return [(index >> (n - 1 - q)) & 1 for q in range(n)]


def embed_operator(local_op: np.ndarray, qubits: Sequence[int], n: int) -> np.ndarray:
    """Embed a k-qubit operator into the n-qubit register.

    ``qubits`` lists the register qubits in the order matching the local
    operator's tensor factors (first entry = leftmost local factor).
    """
    qubits = [int(q) for q in qubits]
    if len(set(qubits)) != len(qubits) or any(q < 0 or q >= n for q in qubits):
        raise ValueError("invalid qubit list")
    k = len(qubits)
    local_op = np.asarray(local_op, dtype=complex)
    if local_op.shape != (2**k, 2**k):
        raise ValueError("local operator dimension does not match qubit count")
    dim = 1 << n
    out = np.zeros((dim, dim), dtype=complex)
    for col in range(dim):
        bits = _bits(col, n)
        local_in = 0
        for q in qubits:
            local_in = (local_in << 1) | bits[q]
        for local_out in range(1 << k):
            amp = local_op[local_out, local_in]
            if amp == 0:
                continue
            new_bits = bits.copy()
            for pos, q in enumerate(qubits):
                new_bits[q] = (local_out >> (k - 1 - pos)) & 1
            row = 0
            for bit in new_bits:
                row = (row << 1) | bit
            out[row, col] += amp
    return out


def _apply_local_unitary(state: np.ndarray, local_op: np.ndarray, qubits: Sequence[int], n: int) -> np.ndarray:
    return embed_operator(local_op, qubits, n) @ state


@dataclass
class NoiseModel:
    """Gate-level Kraus noise model."""

    rules: list[tuple[str | None, QuantumChannel, tuple[int, ...] | None]] = field(default_factory=list)

    def add_gate_noise(self, gate_name: str, channel: QuantumChannel, qubits: Sequence[int] | None = None) -> "NoiseModel":
        gate_name = gate_name.lower()
        if gate_name in ("cnot",):
            gate_name = "cx"
        qtuple = None if qubits is None else tuple(int(q) for q in qubits)
        if qtuple is not None and len(qtuple) != int(round(np.log2(channel.dim))):
            raise ValueError("channel dimension must match the number of specified qubits")
        self.rules.append((gate_name, channel, qtuple))
        return self

    def add_all_single_qubit_noise(self, channel: QuantumChannel) -> "NoiseModel":
        if channel.dim != 2:
            raise ValueError("single-qubit noise needs a dim=2 channel")
        self.rules.append((None, channel, None))
        return self

    def add_all_two_qubit_noise(self, channel: QuantumChannel) -> "NoiseModel":
        if channel.dim != 4:
            raise ValueError("two-qubit noise needs a dim=4 channel")
        self.rules.append(("__two__", channel, None))
        return self

    def channels_after(self, gate_name: str, qubits: Sequence[int]) -> list[tuple[QuantumChannel, tuple[int, ...]]]:
        gate_name = gate_name.lower()
        if gate_name == "cnot":
            gate_name = "cx"
        qtuple = tuple(int(q) for q in qubits)
        result: list[tuple[QuantumChannel, tuple[int, ...]]] = []
        for name, channel, fixed in self.rules:
            if name is None:
                if len(qtuple) == 1:
                    result.append((channel, qtuple))
            elif name == "__two__":
                if len(qtuple) == 2:
                    result.append((channel, qtuple))
            elif name == gate_name:
                result.append((channel, fixed if fixed is not None else qtuple))
        return result


def apply_channel_to_qubits(
    rho: np.ndarray, channel: QuantumChannel, qubits: Sequence[int], n: int
) -> np.ndarray:
    qubits = tuple(int(q) for q in qubits)
    if len(qubits) != int(round(np.log2(channel.dim))):
        raise ValueError("channel dimension does not match the selected qubit subset")
    out = np.zeros_like(rho, dtype=complex)
    for k in channel.kraus_ops:
        k_full = embed_operator(k, qubits, n)
        out += k_full @ rho @ dagger(k_full)
    return out


class QuantumCircuit:
    def __init__(self, n_qubits: int, name: str | None = None):
        if n_qubits <= 0:
            raise ValueError("n_qubits must be positive")
        self.n_qubits = int(n_qubits)
        self.name = name or f"circuit_{self.n_qubits}q"
        self.ops: list[tuple[str, tuple[int, ...], tuple[float, ...]]] = []

    def _add(self, name: str, qubits: Sequence[int], params: Sequence[float] = ()) -> "QuantumCircuit":
        key = name.lower()
        if key == "cnot":
            key = "cx"
        qs = tuple(int(q) for q in qubits)
        if any(q < 0 or q >= self.n_qubits for q in qs) or len(set(qs)) != len(qs):
            raise ValueError("invalid qubit indices")
        mat = gate_matrix(key, params)
        expected = int(round(np.log2(mat.shape[0])))
        if len(qs) != expected:
            raise ValueError(f"gate {name} acts on {expected} qubits, got {len(qs)}")
        self.ops.append((key, qs, tuple(float(p) for p in params)))
        return self

    def h(self, q: int): return self._add("h", [q])
    def x(self, q: int): return self._add("x", [q])
    def y(self, q: int): return self._add("y", [q])
    def z(self, q: int): return self._add("z", [q])
    def s(self, q: int): return self._add("s", [q])
    def sdg(self, q: int): return self._add("sdg", [q])
    def t(self, q: int): return self._add("t", [q])
    def tdg(self, q: int): return self._add("tdg", [q])
    def id(self, q: int): return self._add("id", [q])
    def rx(self, q: int, theta: float): return self._add("rx", [q], [theta])
    def ry(self, q: int, theta: float): return self._add("ry", [q], [theta])
    def rz(self, q: int, theta: float): return self._add("rz", [q], [theta])
    def u3(self, q: int, theta: float, phi: float, lam: float): return self._add("u3", [q], [theta, phi, lam])
    def p(self, q: int, phi: float): return self._add("p", [q], [phi])
    def cx(self, control: int, target: int): return self._add("cx", [control, target])
    def cnot(self, control: int, target: int): return self._add("cx", [control, target])
    def cz(self, control: int, target: int): return self._add("cz", [control, target])
    def cy(self, control: int, target: int): return self._add("cy", [control, target])
    def swap(self, a: int, b: int): return self._add("swap", [a, b])
    def ccx(self, c1: int, c2: int, target: int): return self._add("ccx", [c1, c2, target])
    def barrier(self): return self
    def compose(self, other: "QuantumCircuit", inplace: bool = False) -> "QuantumCircuit":
        if other.n_qubits != self.n_qubits:
            raise ValueError("circuits must have the same number of qubits")
        target = self if inplace else QuantumCircuit(self.n_qubits, f"{self.name}+{other.name}")
        target.ops = list(self.ops) + list(other.ops)
        return target

    def copy(self) -> "QuantumCircuit":
        copy = QuantumCircuit(self.n_qubits, self.name)
        copy.ops = list(self.ops)
        return copy

    def depth(self) -> int:
        if not self.ops:
            return 0
        qubit_time = [0] * self.n_qubits
        for _, qs, _ in self.ops:
            t = max(qubit_time[q] for q in qs) + 1
            for q in qs:
                qubit_time[q] = t
        return max(qubit_time)

    def count_ops(self) -> dict[str, int]:
        counts: dict[str, int] = {}
        for name, _, _ in self.ops:
            counts[name] = counts.get(name, 0) + 1
        return counts

    def statevector(self, initial_state: np.ndarray | None = None) -> np.ndarray:
        dim = 1 << self.n_qubits
        if initial_state is None:
            state = np.zeros(dim, dtype=complex)
            state[0] = 1.0
        else:
            state = np.asarray(initial_state, dtype=complex).reshape(-1)
            if state.size != dim:
                raise ValueError("initial_state has the wrong dimension")
            state = state / np.linalg.norm(state)
        for name, qs, params in self.ops:
            state = _apply_local_unitary(state, gate_matrix(name, params), qs, self.n_qubits)
        return state

    def density_matrix(self, noise: NoiseModel | None = None, initial_state: np.ndarray | None = None) -> np.ndarray:
        if noise is None:
            psi = self.statevector(initial_state)
            return np.outer(psi, psi.conj())
        psi = np.zeros(1 << self.n_qubits, dtype=complex)
        psi[0] = 1.0 if initial_state is None else np.asarray(initial_state, dtype=complex).reshape(-1)
        psi = psi / np.linalg.norm(psi)
        rho = np.outer(psi, psi.conj())
        for name, qs, params in self.ops:
            rho = embed_operator(gate_matrix(name, params), qs, self.n_qubits) @ rho @ dagger(
                embed_operator(gate_matrix(name, params), qs, self.n_qubits)
            )
            for channel, target_qubits in noise.channels_after(name, qs):
                rho = apply_channel_to_qubits(rho, channel, target_qubits, self.n_qubits)
        return rho

    def probabilities(self, statevector: np.ndarray | None = None, density_matrix: np.ndarray | None = None) -> np.ndarray:
        if density_matrix is not None:
            return np.real(np.diag(np.asarray(density_matrix, dtype=complex)))
        psi = self.statevector() if statevector is None else np.asarray(statevector, dtype=complex)
        return np.abs(psi) ** 2

    def sample_counts(
        self,
        shots: int = 1024,
        noise: NoiseModel | None = None,
        seed: int | None = None,
    ) -> dict[str, int]:
        rng = np.random.default_rng(seed)
        if noise is None:
            probs = self.probabilities(statevector=self.statevector())
        else:
            probs = self.probabilities(density_matrix=self.density_matrix(noise=noise))
        probs = np.maximum(probs, 0.0)
        probs = probs / probs.sum()
        samples = rng.choice(len(probs), size=int(shots), p=probs)
        counts: dict[str, int] = {}
        for s in samples:
            key = format(int(s), f"0{self.n_qubits}b")
            counts[key] = counts.get(key, 0) + 1
        return counts

    def expectation(self, operator: np.ndarray, noise: NoiseModel | None = None) -> complex:
        op = np.asarray(operator, dtype=complex)
        if op.shape != (1 << self.n_qubits, 1 << self.n_qubits):
            raise ValueError("operator dimension does not match circuit")
        if noise is None:
            psi = self.statevector()
            return complex(psi.conj() @ op @ psi)
        rho = self.density_matrix(noise=noise)
        return complex(np.trace(op @ rho))

    def to_qiskit(self):
        """Return an equivalent Qiskit circuit when Qiskit is installed.

        Register qubit ``q`` maps to Qiskit qubit ``n - 1 - q`` so that the
        printed basis-state order matches our leftmost-qubit convention.
        """
        try:
            from qiskit import QuantumCircuit as QiskitCircuit
        except ImportError as exc:  # pragma: no cover - optional dependency
            raise ImportError("qiskit is not installed; install stochforge[quantum]") from exc
        qc = QiskitCircuit(self.n_qubits, name=self.name)
        for name, qs, params in self.ops:
            idx = [self.n_qubits - 1 - q for q in qs]
            key = "id" if name == "id" else name
            if key == "cx":
                qc.cx(idx[0], idx[1])
            elif key == "cz":
                qc.cz(idx[0], idx[1])
            elif key == "cy":
                qc.cy(idx[0], idx[1])
            elif key == "swap":
                qc.swap(idx[0], idx[1])
            elif key == "ccx":
                qc.ccx(idx[0], idx[1], idx[2])
            elif key == "rx":
                qc.rx(params[0], idx[0])
            elif key == "ry":
                qc.ry(params[0], idx[0])
            elif key == "rz":
                qc.rz(params[0], idx[0])
            elif key in ("u", "u3"):
                qc.u(params[0], params[1], params[2], idx[0])
            elif key in ("p", "phase"):
                qc.p(params[0], idx[0])
            elif key == "id":
                qc.id(idx[0])
            else:
                getattr(qc, key)(idx[0])
        return qc

    @classmethod
    def from_qiskit(cls, qc) -> "QuantumCircuit":
        circuit = cls(qc.num_qubits, name=getattr(qc, "name", None))
        n = qc.num_qubits
        for instruction in qc.data:
            name = instruction.operation.name
            qs = [n - 1 - qc.find_bit(qubit).index for qubit in instruction.qubits]
            params = [float(p) for p in instruction.operation.params]
            if name in ("u", "u3"):
                circuit._add("u3", qs, params)
            elif name in ("p", "phase"):
                circuit._add("p", qs, params)
            else:
                circuit._add(name, qs, params)
        return circuit


def bell_circuit() -> QuantumCircuit:
    return QuantumCircuit(2, "bell").h(0).cx(0, 1)


def ghz_circuit(n_qubits: int) -> QuantumCircuit:
    if n_qubits < 2:
        raise ValueError("GHZ circuit needs at least two qubits")
    circuit = QuantumCircuit(n_qubits, f"ghz_{n_qubits}q")
    circuit.h(0)
    for q in range(1, n_qubits):
        circuit.cx(q - 1, q)
    return circuit
