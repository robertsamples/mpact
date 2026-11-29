"""
MPACT
Copyright 2026, Robert M. Samples

Qt-free extraction of the data-quality metrics shown on the CV (coefficient of
variation) rarefaction plot tab. These numbers -- Reproducibility, Skewness,
and an Overall quality score -- already existed, but the math was buried inside
``plotting.prev_cv.plot()`` (entangled with the matplotlib drawing and the
``lbl_spllist_3`` label update) and had no test coverage.

Moving the computation here (the same pattern as ``ordination.py`` /
``biogroups.py`` / ``dbsearch.py`` / ``clusterpurity.py``) makes it unit-
testable and keeps ``prev_cv`` as a thin draw-the-result wrapper. The logic is
a faithful port of the original inline code -- ``tests/test_qualityscore.py``
pins it against a verbatim copy of that original to guarantee the extraction
didn't change any displayed number.

Definitions (as originally implemented):
- The CV rarefaction curve plots, for the mean-CV and median-CV orderings, the
  cumulative percentage of features (0-100) against their CV. ``aucav``/
  ``aucmed`` are the areas under those two curves (percentage x CV).
- ``modelstdev`` is the maximum theoretical CV expected from pure
  count-statistics noise given the average number of injections per sample
  (``[1] + [0]*(n-1)`` treated as a sample -> its CV); it sets the CV axis
  scale and normalises the AUC.
- ``rep`` (Reproducibility) = mean AUC / (modelstdev x 100): how far left
  (low-CV) the curve sits relative to the noise-model scale.
- ``sumskew`` (Skewness) = normalised integrated gap between the mean-CV and
  median-CV curves: how asymmetric the CV distribution is.
- ``qualscore`` (Overall) = (1 - skew) x rep x 100.

Added 2026-11-29:
- ``missing`` (Multimodality) = the share of features whose median CV
  comes from samples with some, but not all, of their injections missing.
  A missing injection pulls a sample's CV to a fixed value: with n
  injections of which k are missing, about sqrt(k n / ((n - k)(n - 1))), so
  0.87 and 1.73 for triplicates. Those features make the extra peaks in the
  median-CV distribution. An injection counts as missing at or under
  ``MISSING_FRACTION`` (5%) of the sample's largest injection, which also
  catches most gap-filled values. The cutoff sets where flagged features
  start: [1, 1, f] has CV sqrt(3)(1 - f)/(2 + f), 0.80 at 5%, so the flagged
  peak at 0.87 does not reach down into the tail of real but irreproducible
  features (at 10% it began at 0.74). Measured by the CV filter
  (``missing_injections``) and stored in iondict.csv as ``CV missing
  injections``; when present, Overall = (1 - skew) x (1 - missing) x rep x
  100. Without it (older runs) Overall is as originally defined.
"""

import math

import numpy as np
import pandas as pd


class CVQualityResult:
    """Bundle of everything ``prev_cv`` needs to label and draw the CV plot.

    Attributes:
        iondictmean: features sorted by 'average CV', with column 0 replaced by
            the cumulative percentage (0-100) -- the mean-CV rarefaction curve.
        iondictmed: same, sorted/ranked by 'median CV'.
        modelstdev: the count-statistics noise-model CV (axis scale).
        rep: reproducibility fraction (0-1); ``100*rep`` is the displayed %.
        sumskew: skewness fraction (0-1); ``100*sumskew`` is the displayed %.
        qualscore: overall quality score (already on a 0-100 scale).
        missing: share (0-1) of features whose median CV comes from samples
            with missing injections, or None when the iondict has no
            ``CV missing injections`` column.
    """
    __slots__ = ('iondictmean', 'iondictmed', 'modelstdev', 'rep', 'sumskew', 'qualscore',
                 'missing')

    def __init__(self, iondictmean, iondictmed, modelstdev, rep, sumskew, qualscore,
                 missing=None):
        self.iondictmean = iondictmean
        self.iondictmed = iondictmed
        self.modelstdev = modelstdev
        self.rep = rep
        self.sumskew = sumskew
        self.qualscore = qualscore
        self.missing = missing


def noise_model_cv(average_n):
    """Maximum theoretical CV from pure presence/absence count noise given
    ``average_n`` injections per sample: the CV of ``[1] + [0]*(n-1)``.

    Falls back to 1.7 when undefined (e.g. a single injection per sample makes
    the model series a single value with no spread) -- matching the original.
    """
    modelstdevlist = [1] + [0] * (int(average_n) - 1)
    series = pd.Series(modelstdevlist)
    modelstdev = series.std() / series.mean()
    if math.isnan(modelstdev):
        modelstdev = 1.7
    return modelstdev


def compute_cv_quality(iondict, average_n):
    """Compute the CV-plot quality metrics from an ion dictionary.

    Args:
        iondict: DataFrame with 'average CV' and 'median CV' columns (the
            ``iondict.csv`` produced by the CV filter). Rows with NaN
            'average CV' are dropped, matching the plot.
        average_n: average number of injections per sample (used for the
            count-statistics noise model that scales the CV axis).

    Returns:
        CVQualityResult.
    """
    iondict = iondict[~np.isnan(iondict['average CV'])]

    # Cumulative-percentage rarefaction curves for the mean- and median-CV
    # orderings. The double reset_index reproduces the original exactly:
    # the first moves the Compound index to a column, the second materialises
    # the 0..n-1 rank as column 0, which is then rescaled to a 0-100 percentage.
    iondictmean = iondict.sort_values(['average CV']).reset_index()
    iondictmed = iondict.sort_values(['median CV']).reset_index()
    iondictmean = iondictmean.reset_index()
    iondictmed = iondictmed.reset_index()
    # Replace column 0 (the integer rank) with the 0-100 cumulative percentage.
    # Assign by column LABEL (not in-place via .iloc) so the column's dtype is
    # replaced wholesale rather than an incompatible float cast into an int64
    # column -- the latter raises a FutureWarning on pandas 2.x and is slated
    # to become a hard error (same class as the LossySetitemError fixed
    # elsewhere). Numerically identical to the original.
    mean_col0, med_col0 = iondictmean.columns[0], iondictmed.columns[0]
    iondictmean[mean_col0] = 100 * iondictmean.iloc[:, 0] / len(iondictmean['average CV'])
    iondictmed[med_col0] = 100 * iondictmed.iloc[:, 0] / len(iondictmed['median CV'])

    modelstdev = noise_model_cv(average_n)

    # Area under each rarefaction curve (percentage integrated over CV).
    # Vectorised equivalent of the original per-row loop
    #   aucav += (cv[pos] - cv[pos-1]) * pct[pos]   (cv[-1] := 0)
    # using np.diff(prepend=0) so the first step's "previous" value is 0,
    # matching the loop's prevav/prevmed starting at 0. (np.sum's pairwise
    # summation can differ from the loop's sequential add by <1 ULP, far below
    # the 0.1%-rounded display precision -- the faithfulness test pins this.)
    cv_av = iondictmean['average CV'].to_numpy()
    pct_av = iondictmean.iloc[:, 0].to_numpy()
    aucav = float(np.sum(np.diff(cv_av, prepend=0.0) * pct_av))

    cv_med = iondictmed['median CV'].to_numpy()
    pct_med = iondictmed.iloc[:, 0].to_numpy()
    aucmed = float(np.sum(np.diff(cv_med, prepend=0.0) * pct_med))

    # Integrated gap between the mean and median curves (distribution skew).
    sumskew = 0
    for val in range(1, int((modelstdev * 100))):
        pos = val / 100
        meanav = iondictmean[abs(iondictmean['average CV'] - pos - modelstdev / 200) < modelstdev / 200].iloc[:, 0].mean()
        meanmed = iondictmed[abs(iondictmed['average CV'] - pos - modelstdev / 200) < modelstdev / 200].iloc[:, 0].mean()
        skew = abs(meanmed - meanav)
        if not np.isnan(skew):
            sumskew += skew * modelstdev / 100

    sumskew = sumskew / ((aucmed + aucav) / 2)
    rep = ((aucmed + aucav) / 2) / (modelstdev * 100)
    qualscore = (1 - sumskew) * rep * 100

    missing = None
    if MISSING_COLUMN in iondict.columns:
        # A feature's median CV is a missing-injection CV when more than half
        # of the samples it is taken over have a missing injection. Taken
        # over the features measured (a run measured afterwards from a later
        # table may lack some).
        share = iondict[MISSING_COLUMN].dropna()
        missing = float((share > 0.5).mean()) if len(share) else 0.0
        qualscore *= 1 - missing

    return CVQualityResult(iondictmean, iondictmed, modelstdev, rep, sumskew, qualscore,
                           missing)


MISSING_FRACTION = 0.05
MISSING_COLUMN = 'CV missing injections'


def missing_cv(n, k):
    """The CV of a sample of ``n`` injections, ``k`` of them missing and the
    rest equal: where the missing-injection peaks of the CV distribution
    sit."""
    return math.sqrt(k * n / ((n - k) * (n - 1)))


def missing_injections(msdata, gate_frac=None, fraction=MISSING_FRACTION):
    """Per feature, the share of the samples its CV is taken over in which
    some, but not all, injections are missing.

    Args:
        msdata: features x injections (the ``_formatted.csv`` table), columns
            (group, sample, injection).
        gate_frac: the CV filter's sample cutoff (``cvgate_frac``) when it is
            on: samples whose mean is under this fraction of the feature's
            highest sample mean are not counted, as in ``cvfilter``.
        fraction: an injection at or under this fraction of its sample's
            largest injection counts as missing.

    Returns:
        Series indexed by feature id (the first index level); NaN for a
        feature with no sample to take a CV over.
    """
    values = msdata.to_numpy(dtype=float)
    keys = list(zip(msdata.columns.get_level_values(0), msdata.columns.get_level_values(1)))
    codes, uniques = pd.factorize(pd.Series(keys))
    means, partial = [], []
    for sample in range(len(uniques)):
        block = values[:, codes == sample]
        count = block.shape[1]
        largest = block.max(axis=1)
        low = (block <= (fraction * largest)[:, None]).sum(axis=1)
        means.append(np.where(count > 1, block.mean(axis=1), 0.0))
        partial.append((low > 0) & (low < count) & (largest > 0))
    means = np.stack(means, axis=1) if means else np.zeros((len(values), 0))
    partial = np.stack(partial, axis=1) if partial else np.zeros((len(values), 0), dtype=bool)
    # The samples cvfilter takes a CV over: a mean above zero (and two or
    # more injections), and, with the cutoff, a mean near the feature's top.
    used = means > 0
    if gate_frac:
        used &= means >= means.max(axis=1, keepdims=True) * float(gate_frac)
    counted = used.sum(axis=1)
    with np.errstate(invalid='ignore', divide='ignore'):
        share = np.where(counted > 0, (partial & used).sum(axis=1) / counted, np.nan)
    return pd.Series(share, index=msdata.index.get_level_values(0))
