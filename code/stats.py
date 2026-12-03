"""
MPACT
Copyright 2022, Robert M. Samples, Sara P. Puckett, and Marcy J. Balunas
Modifications Copyright 2026, Robert M. Samples

Group statistics: averages and RSDs, sample normalization, error
propagation, fold change and t-tests. Like filter.py, each step works on
tables in memory (``table`` is the peak table, ``iondict`` the feature
dictionary; see filter.py) and returns its results. The functions at the end
that take ``analysis_params`` are the file-based versions earlier releases
ran, kept for code written against them.
"""

import shutil
from pathlib import Path

import pandas as pd
import numpy as np
from scipy import stats
from filter import listfilter

def tstat(m1, sd1, n1, m2, sd2, n2):
    """
    Calculates the t-statistic for two independent samples with unequal variances.

    Args:
        m1 (float): Sample mean of the first sample.
        sd1 (float): Sample standard deviation of the first sample.
        n1 (int): Sample size of the first sample.
        m2 (float): Sample mean of the second sample.
        sd2 (float): Sample standard deviation of the second sample.
        n2 (int): Sample size of the second sample.

    Returns:
        float: The calculated t-statistic.
    """
    numerator = m1 - m2
    den1 = (sd1**2/n1).replace([np.inf, -np.inf, np.nan], 0)
    den2 = (sd2**2/n2).replace([np.inf, -np.inf, np.nan], 0)
    denominator = (den1 + den2)**0.5
    return(np.absolute(numerator/denominator))

def ws(s1, n1, s2, n2):
    """
    Calculates the effective sample size using the Welch-Satterthwaite equation.

    Args:
        s1 (float): Standard error of the first sample.
        n1 (int): Sample size of the first sample.
        s2 (float): Standard error of the second sample.
        n2 (int): Sample size of the second sample.

    Returns:
        float: The calculated effective sample size.
    """
    numerator = (s1**2/n1 + s2**2/n2)**2
    den1 = s1**4/((n1**2)*(n1-1))
    den2 = s2**4/((n2**2)*(n2-1))
    denominator = den1.replace([np.inf, -np.inf, np.nan], 0) + den2.replace([np.inf, -np.inf, np.nan], 0)
    return(numerator/denominator)

def group_summary(table):
    """
    Averages groups and calculates technical and biological RSDs.

    Args:
        table (DataFrame): the peak table.

    Returns:
        DataFrame: indexed by (Compound, m/z, Retention time, Group), with the
        group's average, biolRSD, bioln (samples), techRSD and techn (mean
        injections per sample). Its ``average`` column is what
        <name>_groupaverages.csv holds.
    """
    print('Averaging groups')

    # Works on the wide table (features x injections) and averages across
    # columns. Stacking it into one row per value, as before, used several GB
    # for a large table (40,000 features x 400 injections is 17 million rows
    # with a six-level index) and got the process killed on small servers.
    msdata = table.rename_axis(index=['Compound', 'm/z', 'Retention time'],
                               columns=['Group', 'Sample', 'Injection'])
    values = msdata.T   # one row per injection column

    # Mean per injection (repeated columns for the same injection are averaged)
    injection_mean = values.groupby(level=[0, 1, 2], sort=True).mean()
    del values, msdata

    # Technical RSDs and counts: over the injections of each sample
    by_sample = injection_mean.groupby(level=[0, 1], sort=True)
    tech_mean = by_sample.mean()
    tech_stddev = by_sample.std().fillna(0)
    tech_rsd = (tech_stddev / tech_mean).fillna(0)
    techn = by_sample.size()   # number of injections per sample
    del injection_mean, tech_stddev

    # Biological RSDs and counts: over the samples in each group
    by_group = tech_mean.groupby(level=0, sort=True)
    biol_mean = by_group.mean()
    biol_stddev = by_group.std().fillna(0)
    biol_rsd = (biol_stddev / biol_mean).fillna(0)
    bioln = by_group.size()   # number of samples per group
    group_tech_rsd = tech_rsd.groupby(level=0, sort=True).mean()
    group_techn = techn.groupby(level=0, sort=True).mean()

    def long(frame):
        """Group x feature frame -> Series indexed (Compound, m/z, RT, Group)."""
        try:
            return frame.T.stack(future_stack=True)
        except TypeError:
            return frame.T.stack(dropna=False)

    average = long(biol_mean)
    groups = average.index.get_level_values('Group')
    return pd.DataFrame({
        'average': average,
        'biolRSD': long(biol_rsd),
        'bioln': bioln.reindex(groups).values,
        'techRSD': long(group_tech_rsd),
        'techn': group_techn.reindex(groups).values,
    }, index=average.index).sort_index()

# samplenormalize warns about a sample whose signal is more than this many
# times above or below the median sample.
EXTREME_FACTOR = 5.0


def normalization_factors(msdata, method, skip_groups=()):
    """
    Per-sample normalization factors for a wide peak table.

    Args:
        msdata (DataFrame): features x injections, columns (group, sample, injection).
        method (str): 'sum' (total signal) or 'pqn' (probabilistic quotient,
            Dieterle et al. 2006, Anal. Chem. 78, 4281).
        skip_groups: groups left as they are (factor 1), such as blanks.

    Returns:
        DataFrame indexed (group, sample) with the number of injections, the
        sample's signal relative to the median sample, and the factor that
        divides it out (1 / relative signal).
    """
    # One profile per sample: the mean of its technical replicate injections,
    # so every injection of a sample gets the same factor and technical CVs
    # are unchanged.
    profiles = msdata.T.groupby(level=[0, 1], sort=True).mean().T
    injections = msdata.T.groupby(level=[0, 1], sort=True).size()
    used = ~profiles.columns.get_level_values(0).isin(list(skip_groups))
    relative = pd.Series(np.nan, index=profiles.columns)
    if used.any():
        sample_profiles = profiles.loc[:, used]
        if method == 'sum':
            totals = sample_profiles.sum(axis=0)
            relative[used] = totals / totals[totals > 0].median()
        elif method == 'pqn':
            reference = sample_profiles.median(axis=1)
            ratios = sample_profiles.div(reference, axis=0)
            ratios = ratios.where((sample_profiles > 0) & (reference > 0).values[:, None])
            quotients = ratios.median(axis=0)
            relative[used] = quotients / quotients[quotients > 0].median()
        else:
            raise ValueError('unknown normalization method: ' + str(method))
    # A sample with no usable signal is left as it is.
    relative = relative.where(relative > 0)
    factors = pd.DataFrame({'injections': injections,
                            'relative signal': relative,
                            'factor': (1 / relative).fillna(1.0)})
    factors.index.names = ['Group', 'Sample']
    return factors


def sample_factors(filtered, method, blank='', skip=None):
    """
    Beta: the factors that normalize each biological sample to the same
    overall signal, worked out from the features that passed every filter
    (``filtered``), so noise, solvent and blank peaks do not set them. The
    blank group, and any group in ``skip`` (a media blank, say), keeps factor
    1 and takes no part in working out the others. Prints what it leaves
    unscaled and any sample far from the median.

    Returns:
        DataFrame: see normalization_factors; <name>_normfactors.csv.
    """
    print(f'Normalizing samples (beta: {method})')
    skip = [str(g) for g in skip or []]
    if blank and blank not in skip:
        skip.insert(0, blank)
    if skip:
        print('  left unscaled: ' + ', '.join(skip))
    factors = normalization_factors(filtered, method, skip_groups=skip)
    names = factors.index.get_level_values(1)
    unused = factors['relative signal'].isna() & ~factors.index.get_level_values(0).isin(skip)
    if unused.any():
        print('  warning: no usable signal in ' + ', '.join(names[unused]) + '; left unscaled')
    # A factor this far from 1 is more likely a group with different contents
    # (a media blank, a strain that makes more) than a dilution.
    relative = factors['relative signal']
    extreme = (relative < 1 / EXTREME_FACTOR) | (relative > EXTREME_FACTOR)
    if extreme.any():
        listed = ', '.join(f'{n} ({r:.3g}x)' for n, r in zip(names[extreme], relative[extreme]))
        print(f'  warning: signal more than {EXTREME_FACTOR:g}x from the median sample in '
              f'{listed}; check these are dilutions, or leave their groups out')
    return factors


def scale_samples(table, factors):
    """``table`` with every injection multiplied by its sample's factor, so
    every injection of a sample is scaled alike and technical CVs are
    unchanged. Samples without a factor are left as they are."""
    lookup = factors['factor'].to_dict()
    column_factors = [lookup.get((str(group), str(sample)), 1.0)
                      for group, sample in zip(table.columns.get_level_values(0),
                                               table.columns.get_level_values(1))]
    return table.astype(float) * np.array(column_factors)


def propagate_error(summary):
    """
    Propagates error and calculates the combined relative standard deviation,
    absolute combined standard deviation, and effective sample size.

    Args:
        summary (DataFrame): ``group_summary`` output.

    Returns:
        DataFrame: one row per feature, columns (statistic, Group) with
        combRSD, combASD and neff added: <name>_summarydata.csv.
    """
    print('Propagating error')
    msdata_errprop = summary.copy()

    # Calculate combined RSD and absolute combined SD
    msdata_errprop['combRSD'] = np.sqrt(msdata_errprop['techRSD'] ** 2 + msdata_errprop['biolRSD'] ** 2)
    msdata_errprop['combASD'] = msdata_errprop['combRSD'] * msdata_errprop['average']

    # Set NaN values to 0
    msdata_errprop[['combASD', 'biolRSD', 'techRSD']] = msdata_errprop[['combASD', 'biolRSD', 'techRSD']].fillna(0)

    # Calculate effective sample size and replace infinite and NaN values with 0
    msdata_errprop['neff'] = (ws(
        msdata_errprop['techRSD'], msdata_errprop['techn'],
        msdata_errprop['biolRSD'], msdata_errprop['bioln']
    ) + 1).replace([np.inf, -np.inf, np.nan], 0)

    return msdata_errprop.unstack()


def fold_change(summary, iondict, statstgrps):
    """
    Fold change between the two groups of ``statstgrps`` (the first over the
    second, held between 0.01 and 100), and each feature's highest group
    average.

    Returns:
        DataFrame: ``iondict`` with fc, max and logmax added.
    """
    maxval=100
    minval=.01
    msdata_errprop = summary[['average']].unstack()
    msdata_errprop.columns = msdata_errprop.columns.droplevel()
    maxvals = msdata_errprop.max(axis=1) #the max stuff is used to base point opacity based on abundance, have to put in a better location than this
    msdata_errprop = msdata_errprop.loc[:, msdata_errprop.columns.intersection(statstgrps)]
    msdata_errprop['FC']=msdata_errprop[statstgrps[0]]/msdata_errprop[statstgrps[1]]
    # Use .loc (single-step assignment) instead of chained assignment, which is
    # deprecated and will stop updating the frame in pandas 3.0.
    msdata_errprop.loc[msdata_errprop['FC'] >= maxval, 'FC'] = maxval
    msdata_errprop.loc[msdata_errprop['FC'] <= minval, 'FC'] = minval
    msdata_errprop['max'] = maxvals # this has to be done before resetting the index or else tuple/string expectation error thrown
    msdata_errprop = msdata_errprop.reset_index([1,2])
    iondict = iondict.copy()
    iondict['fc'] = msdata_errprop['FC']
    iondict['max'] = msdata_errprop['max']
    iondict['logmax'] = np.log10(iondict['max'])
    #iondict['logfc'] = np.log2(iondict['fc']) maybe include this later, can replace relevant line in fc3d
    return iondict


def t_test(errprop, iondict, feature_ids, ionlists, statstgrps):
    """
    Runs a two-sample t-test for each ion and calculates the q-value.

    Args:
        errprop (DataFrame): ``propagate_error`` output.
        iondict (DataFrame): the feature dictionary.
        feature_ids (list): the features that passed every filter, in the
            filtered table's order.
        ionlists: the ion list of each Plot Feature Set; q-values are taken
            over the filtered features in any of them.
        statstgrps (list): the two groups to compare.

    Returns:
        (DataFrame, DataFrame, DataFrame): the test statistics
        (<name>_teststats.csv), the q-values (<name>_qvalues.csv) and
        ``iondict`` with -logp and -logq added.
    """
    # Set minimum p-value
    minval = 0.00001

    # Calculate t-test statistics
    msdata_teststats = errprop.copy()
    msdata_teststats['T'] = tstat(msdata_teststats[('average', statstgrps[0])], msdata_teststats[('combASD', statstgrps[0])], msdata_teststats[('neff', statstgrps[0])], msdata_teststats[('average', statstgrps[1])], msdata_teststats[('combASD', statstgrps[1])], msdata_teststats[('neff', statstgrps[1])])
    msdata_teststats['deg'] = msdata_teststats[('neff', statstgrps[0])] + msdata_teststats[('neff', statstgrps[1])] - 2
    msdata_teststats['p'] = (1 - stats.t.cdf(msdata_teststats['T'], msdata_teststats['deg'])) * 2
    msdata_teststats.loc[msdata_teststats['p'] <= minval, 'p'] = minval
    msdata_teststats['logp'] = np.log10(msdata_teststats['p'])
    msdata_teststats = msdata_teststats.reset_index([1, 2])

    # Update iondict with -logp
    iondict = iondict.copy()
    iondict['-logp'] = -msdata_teststats['logp']

    # The filtered features in any Plot Feature Set
    qdata = iondict.loc[feature_ids].reset_index()
    plottedions = []
    for ionlist in ionlists:
        plottedions = list(set(plottedions + list(ionlist)))
    qdata = listfilter(qdata, plottedions, True)

    # Compute p-values for each ion
    qdata['p'] = 10 ** (-qdata['-logp'])

    # Sort ions by p-value
    qdata = qdata.sort_values(by=['p'])

    # Compute q-values for each ion
    num_ions = len(qdata[qdata['p'] <= 1])
    qdata['qval'] = qdata.reset_index().index + 1
    qdata['qval'] = qdata['p'] * num_ions / qdata['qval']
    qdata = qdata.sort_values(by=['p'], ascending=False)

    # Compute minimum q-value. A feature with no p-value (no t-test result,
    # e.g. not measured in one of the groups) has no q-value either: it is
    # skipped, rather than taking the smallest q-value of the others.
    min_qval = 1
    qvals = qdata['qval'].tolist()
    for pos in range(len(qvals)):
        if np.isnan(qvals[pos]):
            continue
        if qvals[pos] < min_qval:
            min_qval = qvals[pos]
        else:
            qvals[pos] = min_qval

    # Compute -logq for each ion
    qdata['qval'] = qvals
    qdata['-logq'] = -np.log10(qdata['qval'])
    qdata = qdata.set_index('Compound')

    # The canonical -logq goes into the feature dictionary
    iondict['-logq'] = np.nan
    iondict.loc[qdata.index.tolist(), '-logq'] = qdata['-logq']
    return msdata_teststats, qdata, iondict


# --------------------------------------------------------------------------- #
# The file-based stage functions of earlier releases: each reads its input
# from the run's output directory, runs the function above and writes its
# results back the way it always has. MSFaST no longer calls them.
# --------------------------------------------------------------------------- #

def _stem(analysis_params):
    return analysis_params.outputdir / analysis_params.filename.stem


def _read_iondict(analysis_params):
    return pd.read_csv(analysis_params.outputdir / 'iondict.csv', sep=',', header=[0], index_col=[0])


def groupave(analysis_params):
    """File-based ``group_summary``: writes <name>_summarydata.csv and
    <name>_groupaverages.csv from <name>_formatted.csv."""
    stem = str(_stem(analysis_params))
    msdata = pd.read_csv(stem + '_formatted.csv', sep=',', header=[0, 1, 2], index_col=[0, 1, 2])
    summary = group_summary(msdata)
    summary.to_csv(stem + '_summarydata.csv', header=True, index=True)
    summary[['average']].to_csv(stem + '_groupaverages.csv', header=True, index=True)


def _scale_table(path, factors):
    """Multiply a peak table on disk (three header rows, then Compound, m/z,
    RT and one column per injection) by its sample's factor, in place."""
    table = pd.read_csv(path, sep=',', header=None, index_col=None, low_memory=False)
    header, body = table.iloc[:3], table.iloc[3:]
    lookup = factors['factor'].to_dict()
    column_factors = [lookup.get((str(header.iat[0, i]), str(header.iat[1, i])), 1.0)
                      for i in range(3, table.shape[1])]
    values = body.iloc[:, 3:].astype(float) * np.array(column_factors)
    body = pd.concat([body.iloc[:, :3], values], axis=1)
    pd.concat([header, body], ignore_index=True).to_csv(path, index=False, header=False)


def samplenormalize(analysis_params):
    """
    File-based sample normalization (``sample_factors`` and
    ``scale_samples``): the formatted and filtered tables are rescaled in
    place, the unscaled filtered table is kept as <name>_filtered_raw.csv and
    the factors are written to <name>_normfactors.csv.

    Args:
        analysis_params (object): needs samplenorm ('sum' or 'pqn'), outputdir,
            filename and blnkgrp; samplenorm_skip is optional.

    Returns:
        DataFrame: the factors (see normalization_factors).
    """
    method = getattr(analysis_params, 'samplenorm', 'none')
    stem = _stem(analysis_params)
    filtered_path = Path(str(stem) + '_filtered.csv')
    formatted_path = Path(str(stem) + '_formatted.csv')

    filtered = pd.read_csv(filtered_path, sep=',', header=[0, 1, 2], index_col=[0, 1, 2])
    factors = sample_factors(filtered, method, getattr(analysis_params, 'blnkgrp', '') or '',
                             getattr(analysis_params, 'samplenorm_skip', None))
    factors.to_csv(Path(str(stem) + '_normfactors.csv'), header=True, index=True)
    shutil.copyfile(filtered_path, Path(str(stem) + '_filtered_raw.csv'))
    for path in (formatted_path, filtered_path):
        _scale_table(path, factors)
    return factors


def properr(analysis_params):
    """File-based ``propagate_error``: rewrites <name>_summarydata.csv."""
    path = str(_stem(analysis_params)) + '_summarydata.csv'
    summary = pd.read_csv(path, sep=',', header=0, index_col=[0, 1, 2, 3])
    propagate_error(summary).to_csv(path, sep=',', index=True, header=True)


def runfc(analysis_params, statstgrps):
    """File-based ``fold_change``: adds fc, max and logmax to iondict.csv."""
    averages = pd.read_csv(str(_stem(analysis_params)) + '_groupaverages.csv',
                           sep=',', header=[0], index_col=[0, 1, 2, 3])
    iondict = fold_change(averages, _read_iondict(analysis_params), statstgrps)
    iondict.to_csv(analysis_params.outputdir / 'iondict.csv', header=True, index=True)


def runttest(analysis_params, statstgrps, groupsets):
    """
    File-based ``t_test``: writes <name>_teststats.csv and <name>_qvalues.csv
    and adds -logp and -logq to iondict.csv.

    Args:
        analysis_params (object): needs outputdir, filename and querylist.
        statstgrps (list): the two groups to compare.
        groupsets (dict): the Plot Feature Sets (``ionlist`` of each), by name.
    """
    stem = str(_stem(analysis_params))
    errprop = pd.read_csv(stem + '_summarydata.csv', sep=',', header=[0, 1], index_col=[0, 1, 2])
    feature_ids = pd.read_csv(stem + '_filtered.csv', sep=',', header=[2], index_col=0).index.tolist()
    teststats, qvalues, iondict = t_test(
        errprop, _read_iondict(analysis_params), feature_ids,
        [groupsets[elem].ionlist for elem in analysis_params.querylist], statstgrps)
    teststats.to_csv(stem + '_teststats.csv', header=True, index=True)
    qvalues.to_csv(stem + '_qvalues.csv', index=True, header=True)
    iondict.to_csv(analysis_params.outputdir / 'iondict.csv', header=True, index=True)
