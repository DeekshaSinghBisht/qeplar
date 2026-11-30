"""Exporters: pass results → CSV, Qiskit NoiseModel, Stim schedule.

Qiskit and Stim are *optional* dependencies. If they are not
installed, the exporters still produce valid JSON / text output
that the respective tools can consume, and raise a clear error
only when a live Python object is explicitly requested.
"""

from __future__ import annotations

import csv
import json
from datetime import datetime
from pathlib import Path
from typing import Any

from orbitq.models import PassResult

CSV_COLUMNS = [
    "time_utc",
    "elevation_deg",
    "azimuth_deg",
    "slant_range_km",
    "doppler_khz",
    "transmittance_eta",
    "background_rate_hz",
    "depolarizing_prob",
    "fried_parameter_m",
    "scintillation_index",
    "geometric_transmittance",
    "atmospheric_transmittance",
    "sun_elevation_deg",
    "coupling_efficiency",
]


# ---------------------------------------------------------------------------
# CSV
# ---------------------------------------------------------------------------

def write_pass_csv(results: list[PassResult], path: str | Path) -> Path:
    """Write pass results to CSV. Returns the path written."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        for r in results:
            row = r.model_dump()
            row["time_utc"] = r.time_utc.isoformat()
            if row.get("sun_elevation_deg") is None:
                row["sun_elevation_deg"] = ""
            writer.writerow({k: row.get(k, "") for k in CSV_COLUMNS})
    return path


def load_pass_csv(path: str | Path) -> list[PassResult]:
    """Load pass results previously written by :func:`write_pass_csv`."""
    results: list[PassResult] = []
    with Path(path).open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            results.append(
                PassResult(
                    time_utc=datetime.fromisoformat(row["time_utc"]),
                    elevation_deg=float(row["elevation_deg"]),
                    azimuth_deg=float(row["azimuth_deg"]),
                    slant_range_km=float(row["slant_range_km"]),
                    doppler_khz=float(row.get("doppler_khz") or 0.0),
                    transmittance_eta=float(row["transmittance_eta"]),
                    background_rate_hz=float(row["background_rate_hz"]),
                    depolarizing_prob=float(row["depolarizing_prob"]),
                    fried_parameter_m=float(row.get("fried_parameter_m") or 0.0),
                    scintillation_index=float(row.get("scintillation_index") or 0.0),
                    geometric_transmittance=float(row.get("geometric_transmittance") or 0.0),
                    atmospheric_transmittance=float(row.get("atmospheric_transmittance") or 0.0),
                    sun_elevation_deg=(
                        float(row["sun_elevation_deg"]) if row.get("sun_elevation_deg") else None
                    ),
                    coupling_efficiency=float(row.get("coupling_efficiency") or 1.0),
                )
            )
    return results


def results_to_dicts(results: list[PassResult]) -> list[dict]:
    """Convert results to plain dicts (JSON-serialisable)."""
    out = []
    for r in results:
        d = r.model_dump()
        d["time_utc"] = r.time_utc.isoformat()
        out.append(d)
    return out


# ---------------------------------------------------------------------------
# Qiskit NoiseModel
# ---------------------------------------------------------------------------

def qiskit_noise_model_dict(
    results: list[PassResult],
    basis_gates: list[str] | None = None,
    summary_stat: str = "mean",
) -> dict:
    """Build a Qiskit-Aer-compatible NoiseModel JSON dict.

    The depolarizing probability is aggregated over the pass
    (``mean`` / ``max`` / ``median``) and applied as a single-qubit
    depolarizing channel on the standard basis gates — the usual
    way to inject a satellite-link noise model into a Qiskit Aer
    simulation.

    The returned dict follows the schema accepted by
    ``qiskit.providers.aer.noise.NoiseModel.from_backend_properties``
    / ``NoiseModel.from_dict``-style JSON (``basis_gates``,
    ``local_noise_properties``, ``mitigation``).
    """
    if not results:
        raise ValueError("Cannot build a noise model from an empty pass")
    if basis_gates is None:
        basis_gates = ["id", "x", "y", "z", "h", "s", "sdg", "t", "tdg", "rx", "ry", "rz", "cx", "cy", "cz"]
    probs = [r.depolarizing_prob for r in results]
    if summary_stat == "mean":
        p = sum(probs) / len(probs)
    elif summary_stat == "max":
        p = max(probs)
    elif summary_stat == "median":
        s = sorted(probs)
        p = s[len(s) // 2]
    else:
        raise ValueError(f"summary_stat must be mean/max/median, got {summary_stat!r}")
    p = float(min(max(p, 0.0), 1.0))
    # Qiskit depolarizing error: Kraus probs [p/3, p/3, p/3] for X/Y/Z
    # (Qiskit convention: depolarizing_error(p) applies p/3 to each Pauli).
    local_props = []
    for gate in basis_gates:
        n_qubits = 2 if gate in ("cx", "cy", "cz") else 1
        # For 2-qubit gates, scale per-qubit error to keep total comparable
        p_gate = p if n_qubits == 1 else min(1.0, 2.0 * p)
        local_props.append(
            {
                "gate_names": [gate],
                "qubits": list(range(n_qubits)),
                "instructions": [
                    {
                        "name": "depolarizing_error",
                        "parameters": [p_gate / 3.0, p_gate / 3.0, p_gate / 3.0],
                    }
                ],
            }
        )
    return {
        "basis_gates": basis_gates,
        "local_noise_properties": local_props,
        "mitigation": False,
        "orbitq": {
            "summary_stat": summary_stat,
            "depolarizing_prob": p,
            "n_steps": len(results),
            "mean_transmittance": sum(r.transmittance_eta for r in results) / len(results),
            "mean_background_rate_hz": sum(r.background_rate_hz for r in results) / len(results),
        },
    }


TWO_QUBIT_GATES = frozenset({"cx", "cy", "cz", "ecr", "swap", "iswap", "rzz", "rxx"})


def _import_aer_noise():  # pragma: no cover - depends on optional install
    """Import Aer noise primitives from modern (``qiskit_aer``) or legacy path."""
    try:
        from qiskit_aer.noise import NoiseModel, depolarizing_error
    except ImportError:
        try:
            from qiskit.providers.aer.noise import (
                NoiseModel,
                depolarizing_error,
            )
        except ImportError as exc:
            raise ImportError(
                "qiskit-aer is required to build a live NoiseModel. "
                "Install with: pip install 'orbitq[qiskit]'"
            ) from exc
    return NoiseModel, depolarizing_error


def build_qiskit_noise_model(model_dict: dict[str, Any]) -> Any:
    """Construct a live ``qiskit_aer.noise.NoiseModel`` from an OrbitQ dict.

    Single-qubit gates receive ``depolarizing_error(p, 1)`` — Qiskit's
    convention ``rho -> (1-p) rho + p I/2`` matches OrbitQ's ``p_err``
    exactly. Two-qubit gates receive the tensor product of two
    independent single-qubit channels (each qubit traverses the link).
    """
    NoiseModel, depolarizing_error = _import_aer_noise()
    p = float(model_dict["orbitq"]["depolarizing_prob"])
    basis = list(model_dict["basis_gates"])
    nm = NoiseModel(basis_gates=basis)
    one_q = [g for g in basis if g not in TWO_QUBIT_GATES]
    two_q = [g for g in basis if g in TWO_QUBIT_GATES]
    if p > 0:
        err1 = depolarizing_error(min(p, 1.0), 1)
        if one_q:
            nm.add_all_qubit_quantum_error(err1, one_q)
        if two_q:
            nm.add_all_qubit_quantum_error(err1.tensor(err1), two_q)
    return nm


def export_qiskit_noise_model(
    results: list[PassResult],
    path: str | Path | None = None,
    basis_gates: list[str] | None = None,
    summary_stat: str = "mean",
    return_object: bool = False,
) -> dict | Path:
    """Export a Qiskit NoiseModel JSON file (and optionally the object).

    Parameters
    ----------
    results:
        Pass results from :func:`~orbitq.propagation.simulate_pass`.
    path:
        Output JSON path. If None, only the dict/object is returned.
    return_object:
        If True and ``qiskit-aer`` is installed, also construct and
        return a live ``NoiseModel`` object. If Qiskit is not
        installed, a clear ``ImportError`` is raised for this flag
        (JSON export still works without Qiskit).
    """
    model_dict = qiskit_noise_model_dict(results, basis_gates, summary_stat)
    if path is not None:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(model_dict, indent=2), encoding="utf-8")
    if return_object:
        return build_qiskit_noise_model(model_dict)
    if path is not None:
        return path
    return model_dict


# ---------------------------------------------------------------------------
# Stim schedule
# ---------------------------------------------------------------------------

#: Stim's ``DEPOLARIZE1(p)`` applies X, Y, Z each with prob ``p/3``; the
#: fully mixing channel corresponds to ``p = 3/4``. OrbitQ's ``p_err`` is
#: the probability of full randomisation, so ``p_stim = 0.75 * p_err``.
STIM_FULL_DEPOLARIZATION: float = 0.75


def stim_schedule_text(
    results: list[PassResult],
    num_qubits: int = 1,
    qubit_index: int = 0,
) -> str:
    """Generate a valid Stim circuit with per-step depolarizing noise.

    Each time step becomes ``DEPOLARIZE1(p) q`` on the target qubit
    followed by ``TICK``, preceded by a comment with the UTC timestamp,
    elevation and transmittance. ``p = 0.75 * p_err`` converts OrbitQ's
    full-randomisation probability to Stim's Pauli parametrisation.
    The text parses directly with ``stim.Circuit(text)`` and can be
    spliced into a memory-experiment circuit to replay the channel.
    ``num_qubits`` is only used to validate ``qubit_index``.
    """
    if not results:
        raise ValueError("Cannot build a Stim schedule from an empty pass")
    if not (0 <= qubit_index < num_qubits):
        raise ValueError(f"qubit_index {qubit_index} out of range for {num_qubits} qubits")
    lines = [
        f"# OrbitQ Stim schedule: {len(results)} time steps, {num_qubits} qubit(s)",
        f"# Target qubit: {qubit_index}",
        "# p_stim = 0.75 * depolarizing_prob (Stim Pauli parametrisation)",
        "",
    ]
    for i, r in enumerate(results):
        p_err = float(min(max(r.depolarizing_prob, 0.0), 1.0))
        p = STIM_FULL_DEPOLARIZATION * p_err
        lines.append(
            f"# step {i}  {r.time_utc.isoformat()}  "
            f"eta={r.transmittance_eta:.6g}  elev={r.elevation_deg:.2f}deg  p_err={p_err:.6g}"
        )
        lines.append(f"DEPOLARIZE1({p:.8g}) {qubit_index}")
        lines.append("TICK")
    lines.append("")
    return "\n".join(lines)


def export_stim_schedule(
    results: list[PassResult],
    path: str | Path | None = None,
    num_qubits: int = 1,
    qubit_index: int = 0,
) -> str | Path:
    """Write a Stim schedule file (or return the text if path is None)."""
    text = stim_schedule_text(results, num_qubits, qubit_index)
    if path is None:
        return text
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def inject_stim_schedule(
    circuit: Any,
    results: list[PassResult],
    qubits: list[int],
    ticks_per_step: int = 1,
    scale: float = 1.0,
    on_exhausted: str = "error",
    once_per_step: bool = False,
) -> Any:
    """Insert the pass's time-varying depolarizing noise into a Stim circuit.

    After the ``k``-th ``TICK`` of the (flattened) circuit, a
    ``DEPOLARIZE1(0.75 · scale · p_err[k // ticks_per_step])`` instruction
    is applied to ``qubits``. This replays the satellite channel round by
    round inside an arbitrary experiment, e.g. a QEC memory whose qubits
    are refreshed over the link each round.

    Parameters
    ----------
    circuit:
        A ``stim.Circuit``. ``REPEAT`` blocks are flattened first.
    qubits:
        Qubit indices that receive the channel noise.
    ticks_per_step:
        Number of circuit ``TICK``s that share one pass time step.
    scale:
        Multiplier on ``p_err`` (e.g. to convert per-pass to per-round noise).
    on_exhausted:
        ``"error"`` (default) raises if the circuit has more steps than the
        pass; ``"hold"`` keeps the last value; ``"cycle"`` wraps around.
    once_per_step:
        Apply noise only at the first ``TICK`` of each step instead of after
        every ``TICK``. With ``ticks_per_step`` equal to the ticks per QEC
        round this reproduces Stim's ``before_round_data_depolarization``
        placement, one noise layer per round.

    Returns
    -------
    stim.Circuit
        A new circuit; the input is not modified.
    """
    try:
        import stim
    except ImportError as exc:  # pragma: no cover - optional dependency
        raise ImportError("stim is required: pip install 'orbitq[stim]'") from exc
    if not results:
        raise ValueError("Cannot inject an empty pass")
    if ticks_per_step < 1:
        raise ValueError("ticks_per_step must be >= 1")
    if on_exhausted not in ("error", "hold", "cycle"):
        raise ValueError("on_exhausted must be 'error', 'hold' or 'cycle'")
    if not qubits:
        raise ValueError("qubits must be non-empty")
    if scale < 0:
        raise ValueError("scale must be non-negative")

    p_steps = [min(max(r.depolarizing_prob, 0.0), 1.0) for r in results]
    out = stim.Circuit()
    tick = 0
    for inst in circuit.flattened():
        out.append(inst)
        if inst.name != "TICK":
            continue
        step = tick // ticks_per_step
        first_tick_of_step = tick % ticks_per_step == 0
        tick += 1
        if once_per_step and not first_tick_of_step:
            continue
        if step >= len(p_steps):
            if on_exhausted == "error":
                raise ValueError(
                    f"circuit needs more than {len(p_steps)} pass steps "
                    f"(ticks_per_step={ticks_per_step}); use on_exhausted='hold' or 'cycle'"
                )
            step = len(p_steps) - 1 if on_exhausted == "hold" else step % len(p_steps)
        p = min(STIM_FULL_DEPOLARIZATION * scale * p_steps[step], STIM_FULL_DEPOLARIZATION)
        if p > 0:
            out.append("DEPOLARIZE1", qubits, p)
    return out
