import numpy as np

from goose.backend_property_optimization import optimize_disorder as disorder


def test_within_class_scores_individual_swaps(monkeypatch):
    initial = 'AINQGCPH'
    improved = 'IANQGCPH'
    profiles = {
        initial: [0.10, 0.20, 0.25, 0.30],
        improved: [0.10, 0.42, 0.41, 0.45],
        'AIQNGCPH': [0.09, 0.49, 0.49, 0.49],
        'IAQNGCPH': [0.09, 0.10, 0.10, 0.10],
    }

    def predict(sequences, version, device):
        assert version == 2

        def profile(sequence):
            return np.array(profiles[sequence] + [0.70] * 4)

        if isinstance(sequences, str):
            return profile(sequences)
        return [(sequence, profile(sequence)) for sequence in sequences]

    monkeypatch.setattr(disorder.meta, 'predict_disorder', predict)
    assert disorder.optimize_disorder_within_class(initial, metapredict_version=2) == improved


def test_within_class_can_improve_prediction_at_fixed_residue(monkeypatch):
    def predict(sequences, version, device):
        profiles = {
            'AGI': np.array([0.6, 0.2, 0.7]),
            'IGA': np.array([0.6, 0.5, 0.7]),
        }
        if isinstance(sequences, str):
            return profiles[sequences]
        return [(sequence, profiles[sequence]) for sequence in sequences]

    monkeypatch.setattr(disorder.meta, 'predict_disorder', predict)
    assert disorder.optimize_disorder_within_class('AGI') == 'IGA'


def test_within_class_does_not_retry_swaps_on_plateau(monkeypatch):
    initial = 'A' * 9 + 'I' * 9
    profile = np.full(len(initial), 0.2)
    scored_batches = []

    def predict(sequences, version, device):
        if isinstance(sequences, str):
            assert sequences == initial
            return profile
        scored_batches.append(sequences)
        return [(sequence, profile) for sequence in sequences]

    monkeypatch.setattr(disorder.meta, 'predict_disorder', predict)
    result = disorder.optimize_disorder_within_class(
        initial, num_iter_without_improvement_stop=2
    )

    assert result == initial
    assert len(scored_batches) == 2
    first_batch, second_batch = scored_batches
    assert set(first_batch).isdisjoint(second_batch)
