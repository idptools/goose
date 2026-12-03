"""Regression coverage for generator and optimizer output contracts."""

import random
from types import SimpleNamespace

import numpy as np
import pytest
from sparrow.protein import Protein

from goose import analyze, create, property_library
from goose.backend import fast_mutations, parameters, predict_features
from goose.backend.optimizer_properties import FCR
from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices
from goose.backend_property_optimization import optimize_dimensions
from goose.backend_property_optimization.optimize_kappa import optimize_kappa
from goose.backend_sequence_generation import sequence_generation
from goose.backend_variant_generation import variant_sequence_generation as vsg
from goose.goose_exceptions import GooseFail, GooseInputError
from goose.optimize import SequenceOptimizer


def accept_disorder(monkeypatch):
    def predict(sequences, **kwargs):
        return [(seq, np.ones(len(seq))) for seq in sequences]

    monkeypatch.setattr(sequence_generation.meta, 'predict_disorder', predict)


def test_overlapping_group_minima_are_hard_constraints():
    optimizer = SequenceOptimizer(target_length=10, aa_fraction_ranges={'AS': 1.0, 'SG': 1.0},
                                  seed=7, max_iterations=1, verbose=False)
    optimizer.add_property(FCR, target_value=0.0)
    assert optimizer.run() == 'S' * 10


def test_joint_group_feasibility_includes_fixed_residues():
    with pytest.raises(ValueError, match='jointly feasible'):
        SequenceOptimizer(target_length=10, aa_fraction_ranges={'AS': 0.5, 'GT': 0.5},
                          fixed_positions={0: 'E'}, verbose=False)


@pytest.mark.parametrize('excluded', [['D', 'E'], ['K', 'R'], ['D', 'E', 'K', 'R']])
def test_property_generation_honors_complete_charge_exclusions(monkeypatch, excluded):
    accept_disorder(monkeypatch)
    sequence = create.sequence(25, exclude=excluded, attempts=1)
    assert not set(excluded).intersection(sequence)


@pytest.mark.parametrize(('dimension', 'target'), [('rg', 12.0), ('re', 25.0)])
def test_dimension_generation_filters_initial_sequence(monkeypatch, dimension, target):
    accept_disorder(monkeypatch)
    monkeypatch.setattr(optimize_dimensions, f'batch_predict_{dimension}',
                        lambda seqs, **kwargs: {seq: target for seq in seqs})
    seed = np.random.RandomState(7)
    monkeypatch.setattr(np.random, 'choice', seed.choice)
    generate = getattr(create, f'seq_by_{dimension}')
    result = generate(25, target, exclude_aas=['D', 'E'], attempts=1)
    assert result and not set(result).intersection('DE')


def test_all_positive_charge_allows_low_hydropathy(monkeypatch):
    accept_disorder(monkeypatch)
    result = create.sequence(20, FCR=1.0, NCPR=1.0, hydropathy=0.30,
                             attempts=2, batch_size=10, max_hydropathy_iterations=30)
    observed = Protein(result)
    assert (observed.FCR, observed.NCPR) == (1.0, 1.0)
    assert observed.hydrophobicity == pytest.approx(0.30, abs=parameters.MAXIMUM_HYDRO_ERROR)
    assert parameters.calculate_max_charge_theoretical(20, 0.3, net_charge=20) == 1.0


@pytest.mark.parametrize('position', [-2, 4])
def test_native_point_mutation_rejects_bad_indices(position):
    with pytest.raises(IndexError):
        fast_mutations.cython_make_point_mutation('KEDG', position)


@pytest.mark.parametrize('mutate', [
    fast_mutations.cython_make_point_mutation,
    lambda seq: fast_mutations.cython_make_multi_mutations(seq, 1),
    fast_mutations.cython_shuffle_sequence,
])
def test_native_mutators_validate_the_amino_acid_alphabet(mutate):
    with pytest.raises(ValueError, match='canonical'):
        mutate('KDZQ')


def test_seed_controls_full_optimizer_runs_without_resetting_global_rngs():
    options = dict(target_length=20, seed=7, num_candidates=24, max_iterations=2, verbose=False)
    python_state = random.getstate()
    numpy_state = np.random.get_state()
    sequences = []
    for _ in range(3):
        optimizer = SequenceOptimizer(**options)
        optimizer.set_initial_sequence('G' * 20)
        optimizer.add_property(FCR, target_value=0.05)
        sequences.append(optimizer.run())
    assert len(set(sequences)) == 1
    assert Protein(sequences[0]).FCR == 0.05
    assert random.getstate() == python_state
    current = np.random.get_state()
    assert current[0] == numpy_state[0] and current[2:] == numpy_state[2:]
    np.testing.assert_array_equal(current[1], numpy_state[1])


def test_custom_probabilities_include_charged_residues(monkeypatch):
    accept_disorder(monkeypatch)
    assert create.sequence(20, custom_probabilities={'K': 1.0}, attempts=1) == 'K' * 20
    result = create.sequence(20, FCR=0.5, NCPR=0.5,
                             custom_probabilities={'G': 0.5, 'R': 0.5}, attempts=1)
    assert result.count('R') == result.count('G') == 10


def test_class_background_probabilities_fill_only_unspecified_classes(monkeypatch):
    accept_disorder(monkeypatch)
    result = create.seq_by_classes(20, polar=0.2, remaining_probabilities={'G': 1.0}, num_attempts=1)
    assert result.count('G') == 16
    assert sum(result.count(aa) for aa in 'STNQ') == 4


@pytest.mark.parametrize('aa', ['K', 'E', 'G'])
@pytest.mark.parametrize('variant_type', ['change_kappa', 'change_any_properties',
                                          'change_properties_minimize_differences'])
def test_explicit_kappa_rejects_undefined_compositions(aa, variant_type):
    with pytest.raises(GooseInputError, match='both charge signs'):
        create.variant(aa * 20, variant_type, target_kappa=0.5, num_attempts=1)


def test_property_generation_retries_a_batch_without_defined_kappa(monkeypatch):
    accept_disorder(monkeypatch)
    mixed = 'KEDG' * 5
    batches = iter([['K' * 20], [mixed]])
    monkeypatch.setattr(sequence_generation.SequenceGenerator, 'generate_sequences_vectorized',
                        lambda *args, **kw: sequences_to_matrices(next(batches)))
    result = create.sequence(20, kappa=0.4, kappa_tolerance=1, attempts=2, batch_size=1)
    assert result == mixed


def test_kappa_batch_keeps_rows_aligned_after_filtering():
    mixed = 'KEDG' * 5
    matrix = sequences_to_matrices(['G' * 20, mixed])
    assert optimize_kappa(matrix, 0.4, kappa_tolerance=1, num_iterations=1) == [mixed]


@pytest.mark.parametrize('rg_or_re', ['rg', 're'])
def test_exhausted_dimension_search_uses_all_outer_attempts(monkeypatch, rg_or_re):
    calls = []

    def search(seq, dimension, target, **kwargs):
        calls.append((dimension, target))
        assert np.isscalar(target)
        return None

    monkeypatch.setattr(vsg, f'predict_{rg_or_re}', lambda seq: 1000.0)
    monkeypatch.setattr(vsg, 'optimize_seq_dims', search)
    with pytest.raises(GooseFail, match='Failed to generate variant'):
        create.variant('GSGSQSPNQE' * 4, 'change_dimensions', increase_or_decrease='increase',
                       rg_or_re=rg_or_re, num_attempts=3, num_dim_attempts=2)
    assert calls == [(rg_or_re, 1001.5)] * 6


def test_dimension_search_retains_first_success(monkeypatch):
    candidate, calls = 'SG' * 20, []

    def search(*args, **kwargs):
        calls.append(True)
        return [candidate] if len(calls) == 1 else []

    monkeypatch.setattr(vsg, 'predict_rg', lambda seq: 12.0)
    monkeypatch.setattr(vsg, 'batch_predict_rg', lambda sequences, **kw: {seq: 14.0 for seq in sequences})
    monkeypatch.setattr(vsg, 'optimize_seq_dims', search)
    assert vsg.change_dimensions_sequence('GS' * 20, 'increase', 'rg', num_attempts=3) == [candidate]
    assert len(calls) == 1


def test_region_extraction_includes_terminal_runs_and_uses_predicted_offsets(monkeypatch):
    scores = SimpleNamespace(dssp_helicity=lambda: [0] * 5 + [1] * 6,
                             nuclear_export_signal=lambda: [0] * 6 + [1] * 5,
                             transactivation_domains=lambda: [0] * 5 + [1] * 6)
    sequence = 'ASLNQGASLNQ'
    monkeypatch.setattr(predict_features, 'pr', lambda seq: SimpleNamespace(predictor=scores))
    assert predict_features.get_helical_regions(sequence) == [[6, 11]]
    assert predict_features.predict_NES(sequence) == {'ASLNQ': [7, 12]}
    assert predict_features.predict_TAD(sequence) == {'GASLNQ': [6, 12]}


def test_phosphosites_raw_flag_selects_score_mode(monkeypatch):
    monkeypatch.setattr(analyze, 'predict_phosphosites', lambda sequence, return_sites: return_sites)
    assert analyze.phosphosites('SGP', raw_vals=False) is True
    assert analyze.phosphosites('SGP', raw_vals=True) is False


def test_property_library_rejects_invalid_attempt_count_before_planning():
    with pytest.raises(GooseInputError, match='attempts'):
        property_library.generate_property_library(25, FCR_range=0.2, attempts=0, verbose=False)
