"""
MPACT
Copyright 2022, Robert M. Samples, Sara P. Puckett, and Marcy J. Balunas
Modifications Copyright 2026, Robert M. Samples and Yilu Chen

The MSFaST pipeline: filtering and statistics for an untargeted LC-MS peak
table.

    peaks = msfastio.read_peak_table(peaktable, samplelist, metadata)
    analysis = analyze(peaks.table, AnalysisSettings(...))
    msfastio.write_outputs(analysis, outputdir, peaktable, peaks.header)

``analyze`` runs every stage in memory and returns an ``Analysis`` holding
every table it produced; nothing is read or written on the way.
``run_MSFaST(params)`` is the entry point of earlier releases, which the
desktop app and MPACT Web call: it reads the settings off an
``analysis_parameters`` object, runs the three steps above, writes
analysisinfo.txt and returns an ``AnalysisResult``.
"""

import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

import filter
import msfastio
import mspwriter
import stats
from analysissettings import AnalysisSettings

#---Classes---


class groupset:  # parses the ions to be plotted as a specific color based on thier presence in user input sample groups
    """
    Parses the ions to be plotted as a specific color based on their presence in user input sample groups.

    Args:
    - name (str): The name of the group set.
    - query (query_parameters): A query_parameters object.
    - iondict (DataFrame): The ion dictionary, indexed by ``Compound``, with
      a ``groups`` column. Callers already have this loaded in memory (it's
      built immediately before every groupset is constructed) -- pass that
      directly rather than a path, so each groupset doesn't re-read the same
      file from disk (previously: once per Plot Feature Set configured).

    Attributes:
    - legendname (str): The legend name of the group set.
    - excl (list of str): The exclusion groups in the group set.
    - incl (list of str): The inclusion groups in the group set.
    - plotcol (str): The plot color of the group set.
    - ionlist (list of str): The ions to be plotted in the group set.
    """
    def __init__(self, name, query, iondict):
        self.legendname = query.name
        self.excl = query.excl
        self.incl = query.incl
        self.plotcol = query.colour

        iondict = iondict.loc[iondict['groups'].notna(), 'groups'].to_frame()
        exclgrps = ' ' + '| '.join(self.excl)
        if len(exclgrps)>3: #only runs below line if there is an exclusion group
            iondict = iondict.loc[~iondict['groups'].str.contains(exclgrps), 'groups'].to_frame()#this does not work right if there are no exclusion groups so an artificial one was added
        for group in self.incl:
            iondict = iondict.loc[iondict['groups'].str.contains(' ' + str(group)), 'groups'].to_frame()
        self.ionlist = iondict.index.to_list()

class analysis_parameters:
    """
    An empty class that is used as a placeholder to hold analysis parameters.

    Attributes:
    - init (str): An initial string.
    """
    def __init__(self):
        self.init = ''


class AnalysisResult:
    """The output of ``run_MSFaST()``: everything it computes, bundled into
    one plain object instead of written onto whichever object was passed in.

    Attributes:
    - ionfilters (dict): Per-filter-type ``ionfilter`` results (cv/relfil/insource).
    - groupionlists (dict): Per-biological-group lists of failing ion IDs.
    - groupsets (dict): Per-Plot-Feature-Set ``groupset`` objects.
    - filtereddfs (dict): Per-Plot-Feature-Set filtered peak tables.
    """
    def __init__(self, ionfilters, groupionlists, groupsets, filtereddfs):
        self.ionfilters = ionfilters
        self.groupionlists = groupionlists
        self.groupsets = groupsets
        self.filtereddfs = filtereddfs


@dataclass
class Analysis:
    """Everything ``analyze`` produced. The tables are named after the files
    ``msfastio.write_outputs`` writes them to; peak tables are filter.py's
    ``table`` layout and ``iondict`` is indexed by Compound.

    Attributes:
    - settings: the ``AnalysisSettings`` it ran with.
    - raw_count: features in the input table.
    - imported: the input table without features that have no signal
      (<name>.csv in the output directory).
    - table: ``imported`` after every stage that removes features or changes
      abundances: the mass defect filter, merging, the blank filter (which
      also drops the blank group's columns), deconvolution and sample
      normalization (<name>_formatted.csv).
    - filtered: the features of ``table`` that passed every filter
      (<name>_filtered.csv).
    - iondict: one row per imported feature with every filter's result and
      statistic (iondict.csv).
    - ionfilters, groupionlists, groupsets, filtereddfs: as AnalysisResult.
    - The rest are None when their stage did not run: merged (peak correction
      with merging), summary (group averaging; its ``average`` column is
      <name>_groupaverages.csv), errprop (error propagation,
      <name>_summarydata.csv), msp (deconvolution: the <name>.msp text),
      adduct_attribution, normfactors and filtered_raw (sample
      normalization: the factors, and ``filtered`` before scaling), teststats
      and qvalues (t-test).
    """
    settings: AnalysisSettings
    raw_count: int
    imported: pd.DataFrame
    table: pd.DataFrame
    filtered: pd.DataFrame
    iondict: pd.DataFrame
    ionfilters: dict = field(default_factory=dict)
    groupionlists: dict = field(default_factory=dict)
    groupsets: dict = field(default_factory=dict)
    filtereddfs: dict = field(default_factory=dict)
    merged: Optional[pd.DataFrame] = None
    summary: Optional[pd.DataFrame] = None
    errprop: Optional[pd.DataFrame] = None
    msp: Optional[str] = None
    adduct_attribution: Optional[pd.DataFrame] = None
    normfactors: Optional[pd.DataFrame] = None
    filtered_raw: Optional[pd.DataFrame] = None
    teststats: Optional[pd.DataFrame] = None
    qvalues: Optional[pd.DataFrame] = None

    def result(self):
        """The ``AnalysisResult`` run_MSFaST returns."""
        return AnalysisResult(ionfilters=self.ionfilters, groupionlists=self.groupionlists,
                              groupsets=self.groupsets, filtereddfs=self.filtereddfs)


#---Methods---

def _check(settings):
    """Stages that need another's results: the file-based pipeline stopped
    with a missing-file error part way through the run instead."""
    needs = (('prperr', 'grpave', 'error propagation needs group averaging (grpave)'),
             ('FC', 'grpave', 'fold change needs group averaging (grpave)'),
             ('Ttest', 'prperr', 't-tests need error propagation (prperr)'))
    for stage, needed, message in needs:
        if getattr(settings, stage) and not getattr(settings, needed):
            raise ValueError(message)


def feature_dictionary(table):
    """The feature dictionary of a peak table: its m/z and retention time,
    and the fractional part of the m/z ('kmd'), indexed by Compound."""
    iondict = pd.DataFrame({'m/z': table.index.get_level_values(1),
                            'Retention time (min)': table.index.get_level_values(2)},
                           index=pd.Index(table.index.get_level_values(0), name='Compound'))
    iondict['kmd'] = iondict['m/z'] - np.floor(iondict['m/z'])
    return iondict


def analyze(table, settings):
    """
    Run the MSFaST analysis on a peak table, in memory.

    Args:
        table (DataFrame): the peak table (``msfastio.read_peak_table``):
            rows indexed by (Compound, m/z, retention time), columns by
            (biological group, sample, injection).
        settings (AnalysisSettings): the stages to run and their settings.

    Returns:
        Analysis: every table the run produced.
    """
    _check(settings)

    # Drop features with no signal (a mean of 0 over every injection)
    means = table.astype(float).mean(axis=1, skipna=True)
    imported = filter.tidy(table[(means != 0).to_numpy()])
    iondict = feature_dictionary(imported)

    # Filtering and error propagation
    print('Filtering data')
    ionfilters = {}
    # Every biological group's ion list (built by group averaging) plus one
    # list per filter, added below whatever ran.
    groupionlists = {}
    work = imported
    merged = summary = errprop = msp = attribution = None
    normfactors = filtered_raw = teststats = qvalues = None

    # 质量亏损过滤(在relfil/decon之前,先清掉化学上不可能的噪声离子)
    # Its own switch: it used to sit inside `if relfil`, so it never ran with
    # peak correction off.
    if settings.mdfil:
        ionfilters['massdefect'], iondict, work = filter.mass_defect_filter(
            work, iondict, *settings.mass_defect_band(), drop_early=settings.md_drop_early)
    if settings.relfil:
        if settings.relfil_mode == 'beta':
            ionfilters['relfil'], iondict = filter.relational_filter_beta(
                work, iondict, settings.RTwin, settings.iso_ppm, settings.iso_max_n,
                settings.iso_ratio_max, settings.ring_ratio_max, settings.ring_ppm,
                settings.dimer_tol, settings.corr_cut, settings.corr_p)
        else:
            ionfilters['relfil'], iondict = filter.relational_filter(
                work, iondict, settings.ringingwin, settings.maxisowin, settings.RTwin,
                settings.dimerpeakwin)
        if settings.merge:
            work = merged = filter.merge_ions(work, ionfilters['relfil'].merge)
    if settings.grpave:
        summary = stats.group_summary(work)
        print('Parsing ion lists')
        groupionlists = filter.group_ion_lists(summary, settings.blankfilthresh)
    if settings.blnkfltr:
        work, iondict = filter.blank_filter(work, iondict, groupionlists[settings.blnkgrp],
                                            settings.blnkgrp)
    if settings.CVfil:
        ionfilters['cv'], iondict = filter.cv_filter(work, iondict, settings.cvthresh, settings.cvparam,
                                                     settings.cvgate, settings.cvgate_frac)
    if settings.decon:
        ionfilters['insource'], iondict, work = filter.deconvolve(work, iondict, settings.deconthresh)
        msp = mspwriter.msp_text(ionfilters['insource'], table)
    if settings.adductgrp:   # 新增:加合物/在源裂解/二聚体归组
        adduct_removed, attribution, iondict = filter.adduct_group(
            work, iondict, settings.adduct_list, settings.adduct_ppm, settings.adduct_window(),
            settings.corr_cut, settings.corr_p, settings.adduct_mode)
        ionfilters['adduct'] = filter.ionfilter('', list(adduct_removed))
    filtered = filter.apply_filters(work, iondict)
    # Beta sample normalization: after filtering, which it would not change
    # (the filters compare features within a sample, or replicates of one
    # sample), and before the group statistics, which it does change.
    if settings.normalizing:
        normfactors = stats.sample_factors(filtered, settings.samplenorm, settings.blnkgrp or '',
                                           settings.samplenorm_skip)
        filtered_raw = filtered
        work = stats.scale_samples(work, normfactors)
        filtered = stats.scale_samples(filtered, normfactors)
        if settings.grpave:
            summary = stats.group_summary(work)
    if settings.prperr:
        errprop = stats.propagate_error(summary)

    # Parse ion lists and add filter lists
    groupionlists['cv'] = ionfilters['cv'].ions if settings.CVfil else []
    groupionlists['relfil'] = ionfilters['relfil'].ions if settings.relfil else []
    groupionlists['insource'] = ionfilters['insource'].ions if settings.decon else []
    groupionlists['adduct'] = ionfilters['adduct'].ions if settings.adductgrp else []
    groupionlists['massdefect'] = ionfilters['massdefect'].ions if settings.mdfil else []

    # Each feature's groups and filters, as one ' name name ...' string
    flat = iondict.reset_index()
    flat['groups'] = ''
    for group in groupionlists:
        flat.loc[flat['Compound'].isin(groupionlists[group]), 'groups'] += (' ' + str(group))
    iondict = flat.set_index('Compound')

    # Features the mass defect filter or adduct grouping removed belong to no
    # Plot Feature Set. The older filters are kept out through the
    # cv/rel/insource tokens the caller puts in each set's exclusions; these
    # two have no token, and a mass-defect failure is dropped before group
    # averaging, so it has an empty `groups` string that no exclusion matches.
    beta_removed = {str(ion) for name in ('massdefect', 'adduct') for ion in groupionlists[name]}
    plottable = iondict
    if beta_removed:
        plottable = iondict[~iondict.index.astype(str).isin(beta_removed)]
    groupsets, filtereddfs = {}, {}
    for elem in settings.querylist:
        groupsets[elem] = groupset(elem, settings.querydict[elem], plottable)
        filtereddfs[elem] = filter.listfilter(flat, groupsets[elem].ionlist, True)

    if settings.FC:
        iondict = stats.fold_change(summary, iondict, settings.statstgrps)
    if settings.Ttest:
        teststats, qvalues, iondict = stats.t_test(
            errprop, iondict, filtered.index.get_level_values(0).tolist(),
            [groupsets[elem].ionlist for elem in settings.querylist], settings.statstgrps)

    return Analysis(settings=settings, raw_count=len(table.index), imported=imported, table=work,
                    filtered=filtered, iondict=iondict, ionfilters=ionfilters,
                    groupionlists=groupionlists, groupsets=groupsets, filtereddfs=filtereddfs,
                    merged=merged, summary=summary, errprop=errprop, msp=msp,
                    adduct_attribution=attribution, normfactors=normfactors,
                    filtered_raw=filtered_raw, teststats=teststats, qvalues=qvalues)


def run_MSFaST(params):
    """
    Runs the MSFaST analysis pipeline for the given analysis parameters.

    Reads the settings off ``params`` (see AnalysisSettings.from_params), the
    input files it names (``filename``, ``samplelistfilename``,
    ``extractmetadatafilename``), runs ``analyze`` and writes every output
    file and analysisinfo.txt to ``params.outputdir``.

    Args:
    params (analysis_parameters): The analysis parameters/inputs to run.

    Returns:
    AnalysisResult: everything the pipeline computed (ionfilters,
    groupionlists, groupsets, filtereddfs) -- nothing is written onto
    ``params`` or any other caller-supplied object.
    """
    started = time.time()
    settings = AnalysisSettings.from_params(params)
    peaks = msfastio.read_peak_table(params.filename, params.samplelistfilename,
                                     params.extractmetadatafilename)
    print('Writing formatted peak table')
    analysis = analyze(peaks.table, settings)

    outputdir = Path(params.outputdir)
    msfastio.write_outputs(analysis, outputdir, params.filename, peaks.header)
    msfastio.write_analysisinfo(outputdir / 'analysisinfo.txt', analysis, params.filename,
                                params.samplelistfilename, params.extractmetadatafilename,
                                time.time() - started)
    return analysis.result()
