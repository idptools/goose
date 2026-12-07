'''
Integrating the sparrow predictors into GOOSE. 
This is for running predictions and then formatting them. 
This will allow easier updating of networks as they become better over time.
'''


import torch
from sparrow import Protein as pr

# The functions below that run one of the networks from sparrow are decorated with
# torch.no_grad(). The networks are only used to make predictions here, so torch does not
# need to keep track of gradients. The predictions are exactly the same without it and
# take a little over half the time.


def _positive_runs(scores, threshold):
    """Yield zero-based half-open intervals above the given threshold."""
    start = None
    for index, score in enumerate(scores):
        if score > threshold:
            if start is None:
                start = index
        elif start is not None:
            yield start, index
            start = None
    if start is not None:
        yield start, len(scores)


def _signal_locations(sequence, scores, minimum_length):
    """Return the earliest predicted occurrence of each signal sequence."""
    locations = {}
    for start, end in _positive_runs(scores, 0.5):
        if end - start >= minimum_length:
            # Signal APIs have historically reported one-based half-open bounds.
            locations.setdefault(sequence[start:end], [start + 1, end + 1])
    return locations


@torch.no_grad()
def get_helical_regions(sequence):
    '''
    function that returns amino acid coordinates 
    of helical regions

    Parameters
    ----------
    sequence : string
        the amino acid sequence as a string
    Returns
    -------
    helical_regions : list
        list of lists of helical regions
    '''
    scores = pr(sequence).predictor.dssp_helicity()
    return [[start + 1, end] for start, end in _positive_runs(scores, 0.5)]


@torch.no_grad()
def predict_mitochondrial_localization(sequence, return_raw=False):
    '''
    function for predicting mitochondrial localization sequences.

    Parameters
    ----------
    sequence : string
        the amino acid sequence as a string

    return_raw : bool
        whether to return raws scores
        default is false.

    Returns
    -------
    mito_loc : dict
        dictionary of mitochondrial localization sequences and their locations
    '''
    scores = pr(sequence).predictor.mitochondrial_targeting_sequence()
    if return_raw:
        return scores
    if sum(score == 1 for score in scores) <= 10:
        return {}
    start, end = max(_positive_runs(scores, 0.5), key=lambda run: run[1] - run[0])
    return {sequence[start:end]: [start + 1, end + 1]}


@torch.no_grad()
def predict_NES(sequence, return_raw=False):
    '''
    function for predicting NES

    Parameters
    ----------
    sequence : string
        the amino acid sequence as a string

    return_raw : bool
        whether to return raws scores
        default is false.

    Returns
    -------
    nes_loc : dict
        dictionary of NES and their locations in the sequence
    '''
    scores = pr(sequence).predictor.nuclear_export_signal()
    if return_raw:
        return scores
    return _signal_locations(sequence, scores, minimum_length=5)


@torch.no_grad()
def predict_NLS(sequence, return_raw=False):
    '''
    function for predicting NLS

    Parameters
    ----------
    sequence : string
        the amino acid sequence as a string

    return_raw : bool
        whether to return raws scores
        default is false.

    Returns
    -------
    nes_loc : dict
        dictionary of NLS and their locations in the sequence
    '''
    scores = pr(sequence).predictor.nuclear_import_signal()
    if return_raw:
        return scores
    return _signal_locations(sequence, scores, minimum_length=5)


@torch.no_grad()
def predict_phosphosites(sequence, return_sites=True):
    '''
    function for predicting phosphosites

    Parameters
    ----------
    sequence : string
        the amino acid sequence as a string

    return_sites : bool
        whether to return the sites or return raw scores
        default is to return sites

    Returns
    -------
    dict
        dictionary of S, T, and Y phosphosites and their locations in the sequence
    '''
    seq=pr(sequence)
    S=seq.predictor.serine_phosphorylation(return_sites_only=return_sites)
    T=seq.predictor.threonine_phosphorylation(return_sites_only=return_sites)
    Y=seq.predictor.tyrosine_phosphorylation(return_sites_only=return_sites)
    return {'S':S,'T':T,'Y':Y}

@torch.no_grad()
def predict_TAD(sequence, return_raw=False):
    '''
    function for predicting TADs

    Parameters
    ----------
    sequence : string
        the amino acid sequence as a string

    return_raw : bool
        whether to return raws scores
        default is false.
    Returns
    -------
    tad_locs : dict
        dictionary of TADs and their locations in the sequence
        
    '''
    scores = pr(sequence).predictor.transactivation_domains()
    if return_raw:
        return scores
    return _signal_locations(sequence, scores, minimum_length=6)


@torch.no_grad()
def predict_polymer_props(sequence):
    '''
    function for predicting polymer properties

    Parameters
    ----------
    sequence : string
        the amino acid sequence as a string

    Returns
    -------
    dict
        dictionary of polymer properties, specifically the Rg and Re
    '''
    seq=pr(sequence)
    Rg=round(seq.predictor.radius_of_gyration(),4)
    Re=round(seq.predictor.end_to_end_distance(),4)
    return {'Rg':Rg,'Re':Re}

