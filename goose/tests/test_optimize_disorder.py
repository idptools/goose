import random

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


# The first three residues of the sequences with this end can be moved, and the charged residues of the end can not.
CHARGED_END = 'KEKEK'


def use_profiles(monkeypatch, profiles):
    """Predict the disorder of the first three positions from the order of the first three residues."""
    predicted = []

    def predict(sequences, version, device):
        assert isinstance(sequences, str) and sequences.endswith(CHARGED_END)
        predicted.append(sequences)
        return np.array(profiles[sequences[:3]] + [0.9] * len(CHARGED_END))

    monkeypatch.setattr(disorder.meta, 'predict_disorder', predict)
    return predicted


def record_choices(monkeypatch):
    """The positions that every call of np.random.choice chooses from, in order."""
    chosen_from = []
    choice = np.random.choice

    def record(options, **kwargs):
        chosen_from.append([int(option) for option in sorted(options)])
        return choice(options, **kwargs)

    monkeypatch.setattr(np.random, 'choice', record)
    return chosen_from


def test_optimize_disorder_uses_the_disorder_of_the_sequence_that_it_kept(monkeypatch):
    # One tryptophan in 20 residues. Its disorder depends on where it is: 0.2 at position 2 (the input), 0.3 at
    # position 12, 0.9 at position 19 and 0.1 anywhere else. All other residues are above the cutoff.
    tryptophan_disorder = {2: 0.2, 12: 0.3, 19: 0.9}

    def predict(sequences, version, device):
        position = sequences.index('W')
        scores = 0.6 + 0.01 * np.arange(len(sequences))
        # position 19 is only one of the 10 most disordered positions when the tryptophan is at position 12
        scores[19] = 0.95 if position == 12 else 0.55
        scores[position] = tryptophan_disorder.get(position, 0.1)
        return scores

    monkeypatch.setattr(disorder.meta, 'predict_disorder', predict)
    for seed in range(5):
        random.seed(seed)
        np.random.seed(seed)
        # The tryptophan first has to go to position 12 (that sequence is kept, because 0.3 is above 0.2). From
        # there it only gets to position 19 if the residues around position 12 are the ones that are moved, and
        # if position 19 is one of the positions that they are swapped with. Both come from the disorder of the
        # sequence that was kept, and not from the disorder of the input.
        assert disorder.optimize_disorder('GGWGGGGGGGGGGGGGGGGG', max_iterations=300).index('W') == 19


def test_optimize_disorder_moves_residues_next_to_a_position_below_the_cutoff(monkeypatch):
    use_profiles(monkeypatch, {
        'AGS': [0.2, 0.9, 0.8],  # the input: position 0 is below the cutoff
        'GAS': [0.6, 0.4, 0.8],  # better than the input: position 1 is the only one below the cutoff now
        'SAG': [0.9, 0.7, 0.6],  # disordered, one swap of positions 0 and 2 away from 'GAS'
        'GSA': [0.3, 0.3, 0.3],
        'SGA': [0.1, 0.9, 0.8],
        'ASG': [0.2, 0.2, 0.2],
    })
    for seed in range(5):
        random.seed(seed)
        np.random.seed(seed)
        # 'SAG' is only found if positions 0 and 2 of 'GAS' are swapped. Neither is below the cutoff
        # in 'GAS', so the residues next to a position that is below the cutoff have to be moved too.
        assert disorder.optimize_disorder('AGS' + CHARGED_END, max_iterations=100) == 'SAG' + CHARGED_END


def test_optimize_disorder_chooses_residues_within_four_positions_of_low_disorder(monkeypatch):
    # A tryptophan is below the cutoff wherever it is, so no swap raises the lowest score and no sequence is kept.
    def predict(sequences, version, device):
        return np.array([0.2 if residue == 'W' else 0.9 for residue in sequences])

    monkeypatch.setattr(disorder.meta, 'predict_disorder', predict)
    chosen_from = record_choices(monkeypatch)
    sequence = 'GGWGKGGGGGGGGGGGGGGGWGGGGGGGGG'
    assert [position for position, residue in enumerate(sequence) if residue == 'W'] == [2, 20]
    random.seed(0)
    np.random.seed(0)
    assert disorder.optimize_disorder(sequence, max_iterations=12) == sequence
    # Every iteration makes two choices: the residues to move, and the positions to swap them with. The residues
    # to move are up to 4 positions away from a tryptophan of the input (which stays the best sequence), and not
    # near a tryptophan of a sequence that was tried and not kept. The lysine at position 4 is charged and stays.
    near_tryptophans = [0, 1, 2, 3, 5, 6] + list(range(16, 25))
    assert disorder.RESIDUES_AROUND_LOW_DISORDER == 4
    assert len(chosen_from) == 24
    assert chosen_from[0::2] == [near_tryptophans] * 12

    # if charged residues can be moved as well, the lysine is one of the residues to choose from
    del chosen_from[:]
    disorder.optimize_disorder(sequence, max_iterations=3, preserve_charge_placement=False)
    assert chosen_from[0::2] == [sorted(near_tryptophans + [4])] * 3


def test_optimize_disorder_returns_the_best_sequence_if_none_is_disordered(monkeypatch):
    # no order of the residues is disordered, and 'GAS' has the highest lowest score (0.4)
    predicted = use_profiles(monkeypatch, {
        'AGS': [0.2, 0.9, 0.8],
        'GAS': [0.9, 0.4, 0.8],
        'GSA': [0.9, 0.3, 0.3],
        'SGA': [0.1, 0.9, 0.8],
        'SAG': [0.3, 0.3, 0.8],
        'ASG': [0.2, 0.2, 0.2],
    })
    random.seed(0)
    np.random.seed(0)
    assert disorder.optimize_disorder('AGS' + CHARGED_END, max_iterations=25) == 'GAS' + CHARGED_END
    # Disorder is predicted for the input and for one sequence in each of the 25 iterations. The disorder
    # of 'GAS' is not predicted again after it was kept.
    assert predicted[0] == 'AGS' + CHARGED_END
    assert len(predicted) == 26


def test_optimize_disorder_only_moves_residues_that_are_not_charged(monkeypatch):
    sequence = 'MKAEGSDVRQLKTEINDPRFKEYW'

    def predict(sequences, version, device):
        # scores that depend on the sequence, so that some swaps are kept and later iterations change those sequences
        scores = np.random.RandomState(sum(ord(residue) * (position + 1) for position, residue in enumerate(sequences))).rand(len(sequences))
        return np.minimum(scores, 0.49)

    monkeypatch.setattr(disorder.meta, 'predict_disorder', predict)
    kept_swaps = 0
    for seed in range(20):
        random.seed(seed)
        np.random.seed(seed)
        result = disorder.optimize_disorder(sequence, max_iterations=30)
        kept_swaps += result != sequence
        assert sorted(result) == sorted(sequence)
        assert all(new == old for new, old in zip(result, sequence) if old in 'DEKR' or new in 'DEKR')
    # most runs keep at least one swap, so the iterations after it start from a changed sequence
    assert kept_swaps >= 10
