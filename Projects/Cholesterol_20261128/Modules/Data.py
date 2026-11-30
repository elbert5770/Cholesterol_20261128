from .Nestel1969 import load_fig1_digitized


def load_no_data(replicate, data_path):
    """The Table I and Fig. 8 simulations are predictions: there is no time series to compare with."""
    return {}


def load_fig1_data(replicate, data_path):
    """Plasma specific activity of the 'typical' curve of paper Fig. 1, digitized (about +-3 %)."""
    return {replicate["Label"]: load_fig1_digitized(data_path)}
