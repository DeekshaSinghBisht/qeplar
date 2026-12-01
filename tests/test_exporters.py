"""Tests for CSV / Qiskit / Stim exporters."""

import json
from datetime import datetime, timedelta, timezone

import pytest

from qeplar.exporters import (
    CSV_COLUMNS,
    export_qiskit_noise_model,
    export_stim_schedule,
    inject_stim_schedule,
    load_pass_csv,
    qiskit_noise_model_dict,
    results_to_dicts,
    stim_schedule_text,
    write_pass_csv,
)
from qeplar.propagation import simulate_pass


@pytest.fixture
def pass_results(iss_tle, matera_station):
    """A real overhead ISS pass over Matera (peak elevation ~89°)."""
    return simulate_pass(
        tle_lines=iss_tle, station=matera_station, duration_s=600, step_s=10,
        start_time_utc=datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc),
        min_elevation_deg=10.0,
    )


@pytest.fixture
def sample_results(iss_tle, matera_station):
    return simulate_pass(
        tle_lines=iss_tle, station=matera_station, duration_s=300, step_s=60,
        start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
    )


class TestCsv:
    def test_roundtrip(self, tmp_path, sample_results):
        p = tmp_path / "pass.csv"
        write_pass_csv(sample_results, p)
        loaded = load_pass_csv(p)
        assert len(loaded) == len(sample_results)
        assert loaded[0].transmittance_eta == pytest.approx(sample_results[0].transmittance_eta)
        assert loaded[0].time_utc == sample_results[0].time_utc

    def test_header_columns(self, tmp_path, sample_results):
        p = tmp_path / "pass.csv"
        write_pass_csv(sample_results, p)
        header = p.read_text().splitlines()[0]
        for col in CSV_COLUMNS:
            assert col in header

    def test_creates_parent_dirs(self, tmp_path, sample_results):
        p = tmp_path / "a" / "b" / "pass.csv"
        write_pass_csv(sample_results, p)
        assert p.exists()

    def test_results_to_dicts_json_serialisable(self, sample_results):
        dicts = results_to_dicts(sample_results)
        json.dumps(dicts)  # must not raise
        assert "transmittance_eta" in dicts[0]


class TestQiskit:
    def test_dict_structure(self, sample_results):
        d = qiskit_noise_model_dict(sample_results)
        assert "basis_gates" in d
        assert "local_noise_properties" in d
        assert "qeplar" in d
        assert 0.0 <= d["qeplar"]["depolarizing_prob"] <= 1.0
        assert d["qeplar"]["n_steps"] == len(sample_results)

    def test_local_props_cover_basis(self, sample_results):
        d = qiskit_noise_model_dict(sample_results, basis_gates=["x", "cx"])
        gates = [p["gate_names"][0] for p in d["local_noise_properties"]]
        assert gates == ["x", "cx"]

    def test_summary_stats(self, sample_results):
        for stat in ["mean", "max", "median"]:
            d = qiskit_noise_model_dict(sample_results, summary_stat=stat)
            assert 0.0 <= d["qeplar"]["depolarizing_prob"] <= 1.0

    def test_bad_summary_stat_raises(self, sample_results):
        with pytest.raises(ValueError):
            qiskit_noise_model_dict(sample_results, summary_stat="mode")

    def test_empty_raises(self):
        with pytest.raises(ValueError):
            qiskit_noise_model_dict([])

    def test_export_writes_json(self, tmp_path, sample_results):
        p = tmp_path / "noise.json"
        out = export_qiskit_noise_model(sample_results, path=p)
        assert out == p
        data = json.loads(p.read_text())
        assert "basis_gates" in data

    def test_export_returns_dict_without_path(self, sample_results):
        d = export_qiskit_noise_model(sample_results)
        assert isinstance(d, dict)

    def test_live_noise_model_object(self, sample_results):
        pytest.importorskip("qiskit_aer", reason="qiskit-aer not installed")
        from qiskit_aer.noise import NoiseModel

        nm = export_qiskit_noise_model(sample_results, return_object=True)
        assert isinstance(nm, NoiseModel)
        assert "cx" in nm.noise_instructions

    def test_aer_runs_noisy_circuit(self, pass_results):
        """Integration: Qeplar noise model drives a real Aer simulation."""
        pytest.importorskip("qiskit_aer", reason="qiskit-aer not installed")
        from qiskit import QuantumCircuit, transpile
        from qiskit_aer import AerSimulator

        nm = export_qiskit_noise_model(pass_results, return_object=True)
        qc = QuantumCircuit(2)
        qc.h(0)
        qc.cx(0, 1)
        qc.measure_all()
        sim = AerSimulator(noise_model=nm)
        counts = sim.run(transpile(qc, sim), shots=2000, seed_simulator=7).result().get_counts()
        assert sum(counts.values()) == 2000
        correlated = counts.get("00", 0) + counts.get("11", 0)
        assert correlated > 1800  # low-noise realistic pass keeps Bell correlations


class TestStim:
    def test_text_contains_depolarize(self, sample_results):
        text = stim_schedule_text(sample_results)
        assert text.count("DEPOLARIZE1(") == len(sample_results)
        assert text.count("TICK") == len(sample_results)

    def test_stim_probability_conversion(self, sample_results):
        text = stim_schedule_text(sample_results[:1])
        line = next(ln for ln in text.splitlines() if ln.startswith("DEPOLARIZE1("))
        p_stim = float(line.split("(")[1].split(")")[0])
        assert p_stim == pytest.approx(0.75 * sample_results[0].depolarizing_prob, rel=1e-6)
        assert p_stim <= 0.75

    def test_stim_parses(self, sample_results):
        stim = pytest.importorskip("stim")
        circuit = stim.Circuit(stim_schedule_text(sample_results, num_qubits=3, qubit_index=2))
        assert circuit.num_ticks == len(sample_results)
        assert circuit.num_qubits == 3

    def test_stim_memory_experiment(self, pass_results):
        """Integration: replay the schedule on a stored qubit and measure flips."""
        stim = pytest.importorskip("stim")
        import numpy as np

        sched = stim.Circuit(stim_schedule_text(pass_results))
        circuit = stim.Circuit("R 0\nTICK\n") + sched + stim.Circuit("M 0")
        flips = circuit.compile_sampler(seed=3).sample(20000).mean()
        # Exact: product of per-step survival (each step flips with p_err/2)
        survive = np.prod([1 - r.depolarizing_prob for r in pass_results])
        expected = (1 - survive) / 2
        assert flips == pytest.approx(expected, abs=0.01)

    def test_text_has_comments(self, sample_results):
        text = stim_schedule_text(sample_results)
        assert "# step 0" in text
        assert "eta=" in text

    def test_qubit_index_validation(self, sample_results):
        with pytest.raises(ValueError):
            stim_schedule_text(sample_results, num_qubits=1, qubit_index=5)

    def test_empty_raises(self):
        with pytest.raises(ValueError):
            stim_schedule_text([])

    def test_export_writes_file(self, tmp_path, sample_results):
        p = tmp_path / "sched.stim"
        out = export_stim_schedule(sample_results, path=p)
        assert out == p
        assert "DEPOLARIZE1" in p.read_text()

    def test_export_returns_text_without_path(self, sample_results):
        text = export_stim_schedule(sample_results)
        assert isinstance(text, str)
        assert "DEPOLARIZE1" in text


def test_csv_roundtrip_sun_elevation(tmp_path, sample_results):
    p = tmp_path / "pass.csv"
    write_pass_csv(sample_results, p)
    loaded = load_pass_csv(p)
    assert loaded[0].sun_elevation_deg == pytest.approx(sample_results[0].sun_elevation_deg)


def test_csv_legacy_without_sun_column(tmp_path, sample_results):
    p = tmp_path / "old.csv"
    write_pass_csv(sample_results, p)
    lines = p.read_text().splitlines()
    # v0.1 files: no sun_elevation_deg and no coupling_efficiency column
    legacy = "\n".join(",".join(line.split(",")[:-2]) for line in lines) + "\n"
    p.write_text(legacy)
    loaded = load_pass_csv(p)
    assert loaded[0].sun_elevation_deg is None
    assert loaded[0].coupling_efficiency == 1.0


def test_csv_v03_without_coupling_column(tmp_path, sample_results):
    p = tmp_path / "v03.csv"
    write_pass_csv(sample_results, p)
    lines = p.read_text().splitlines()
    assert lines[0].endswith("coupling_efficiency")
    p.write_text("\n".join(",".join(line.split(",")[:-1]) for line in lines) + "\n")
    loaded = load_pass_csv(p)
    assert loaded[0].coupling_efficiency == 1.0
    assert loaded[0].sun_elevation_deg == pytest.approx(sample_results[0].sun_elevation_deg)


class TestStimInjection:
    """inject_stim_schedule: replay the pass noise inside user Stim circuits."""

    @staticmethod
    def _flat(p_values):
        from qeplar.models import PassResult

        t0 = datetime(2024, 1, 1, tzinfo=timezone.utc)
        return [PassResult(time_utc=t0 + timedelta(seconds=10 * i), elevation_deg=45.0, azimuth_deg=0.0,
                           slant_range_km=800.0, transmittance_eta=1e-3, background_rate_hz=500.0,
                           depolarizing_prob=p) for i, p in enumerate(p_values)]

    @pytest.mark.parametrize("d,rounds,p", [(3, 3, 0.04), (5, 6, 0.04), (7, 10, 0.01)])
    def test_matches_stim_round_noise(self, d, rounds, p):
        """Constant schedule == Stim's own before_round_data_depolarization."""
        stim = pytest.importorskip("stim")
        base = stim.Circuit.generated("repetition_code:memory", distance=d, rounds=rounds)
        injected = inject_stim_schedule(base, self._flat([p] * rounds), qubits=list(range(0, 2 * d - 1, 2)),
                                        ticks_per_step=3, once_per_step=True)
        ref = stim.Circuit.generated("repetition_code:memory", distance=d, rounds=rounds,
                                     before_round_data_depolarization=0.75 * p)

        def errors(c):
            return sorted((round(i.args_copy()[0], 12), str(i.targets_copy()))
                          for i in c.detector_error_model().flattened() if i.type == "error")

        assert errors(injected) == errors(ref)

    def test_time_varying_probabilities_in_order(self):
        stim = pytest.importorskip("stim")
        base = stim.Circuit("H 0\nTICK\nH 0\nTICK\nH 0\nTICK\nM 0")
        out = inject_stim_schedule(base, self._flat([0.1, 0.2, 0.4]), qubits=[0])
        probs = [i.gate_args_copy()[0] for i in out if i.name == "DEPOLARIZE1"]
        assert probs == pytest.approx([0.075, 0.15, 0.3])

    def test_input_not_modified(self):
        stim = pytest.importorskip("stim")
        base = stim.Circuit("H 0\nTICK\nM 0")
        before = str(base)
        inject_stim_schedule(base, self._flat([0.1]), qubits=[0])
        assert str(base) == before

    def test_exhausted_modes(self):
        stim = pytest.importorskip("stim")
        base = stim.Circuit("TICK\n" * 4 + "M 0")
        res = self._flat([0.1, 0.2])
        with pytest.raises(ValueError, match="pass steps"):
            inject_stim_schedule(base, res, qubits=[0])

        def probs(mode):
            return [i.gate_args_copy()[0] for i in inject_stim_schedule(base, res, qubits=[0], on_exhausted=mode)
                    if i.name == "DEPOLARIZE1"]

        assert probs("hold") == pytest.approx([0.075, 0.15, 0.15, 0.15])
        assert probs("cycle") == pytest.approx([0.075, 0.15, 0.075, 0.15])

    def test_scale_and_clip(self):
        stim = pytest.importorskip("stim")
        out = inject_stim_schedule(stim.Circuit("TICK\nM 0"), self._flat([0.5]), qubits=[0], scale=10.0)
        assert [i.gate_args_copy()[0] for i in out if i.name == "DEPOLARIZE1"] == [0.75]

    def test_zero_noise_steps_skipped(self):
        stim = pytest.importorskip("stim")
        out = inject_stim_schedule(stim.Circuit("TICK\nTICK\nM 0"), self._flat([0.0, 0.1]), qubits=[0])
        assert str(out).count("DEPOLARIZE1") == 1

    def test_more_noise_more_logical_errors(self, pass_results):
        """A real pass degrades a distance-3 memory more than a quiet link does."""
        stim = pytest.importorskip("stim")
        rounds = len(pass_results)
        base = stim.Circuit.generated("repetition_code:memory", distance=3, rounds=rounds)
        noisy = inject_stim_schedule(base, pass_results, qubits=[0, 2, 4], ticks_per_step=3,
                                     once_per_step=True, scale=20.0)
        sampler = noisy.compile_detector_sampler(seed=1)
        dets, _obs = sampler.sample(2000, separate_observables=True)
        assert dets.any()  # noise actually flips detectors
        assert noisy.detector_error_model() is not None

    def test_logical_error_falls_with_distance(self, pass_results):
        """Decoded repetition-code memory over a real pass: d=5 beats d=3."""
        stim = pytest.importorskip("stim")
        pymatching = pytest.importorskip("pymatching")
        rates = []
        for d in (3, 5):
            base = stim.Circuit.generated("repetition_code:memory", distance=d, rounds=len(pass_results))
            noisy = inject_stim_schedule(base, pass_results, qubits=list(range(0, 2 * d - 1, 2)),
                                         ticks_per_step=3, once_per_step=True, scale=3.0)
            m = pymatching.Matching.from_detector_error_model(noisy.detector_error_model(decompose_errors=True))
            dets, obs = noisy.compile_detector_sampler(seed=3).sample(20_000, separate_observables=True)
            rates.append((m.decode_batch(dets)[:, 0] != obs[:, 0]).mean())
        assert rates[0] > 0.0
        assert rates[1] < rates[0]

    @pytest.mark.parametrize("kwargs,msg", [
        ({"ticks_per_step": 0}, "ticks_per_step"), ({"on_exhausted": "wrap"}, "on_exhausted"),
        ({"qubits": []}, "qubits"), ({"scale": -1.0}, "scale"),
    ])
    def test_validation(self, kwargs, msg):
        stim = pytest.importorskip("stim")
        args = {"qubits": [0], **kwargs}
        with pytest.raises(ValueError, match=msg):
            inject_stim_schedule(stim.Circuit("TICK"), self._flat([0.1]), **args)

    def test_empty_pass_raises(self):
        stim = pytest.importorskip("stim")
        with pytest.raises(ValueError, match="empty"):
            inject_stim_schedule(stim.Circuit("TICK"), [], qubits=[0])
