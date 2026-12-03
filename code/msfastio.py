"""
MPACT
Copyright 2026, Robert M. Samples

The files of an MSFaST run: reading the input sheets, and writing the run's
output directory.

``MSFaST.analyze`` works on tables in memory. The CSV files its stages used to
hand each other (<name>_formatted.csv, iondict.csv, ...) are still the run's
outputs: they are what users download, what MPACT Web's result views and the
desktop plots read, and they keep their names and layout. ``write_outputs``
writes them all once, at the end of the run, from the finished analysis.

One detail of that layout is accidental and kept on purpose. The first three
columns of a peak table file (Compound, m/z, retention time) have three
header rows whose text depended on which stages had rewritten the file and
how pandas read it back each time: a blank cell came back as
'Unnamed: <column>_level_<row>', and the next stage wrote that text out
again. ``table_headers`` works out the text each file ended up with, so a run
writes the same files as before.
"""

import io
from datetime import datetime
from pathlib import Path
from typing import NamedTuple

import pandas as pd

from groupsets import normalize_graphfilters

# Bottom header row of the first three columns of a peak table file.
LABELS = ('Compound', 'm/z', 'Retention time (min)')


class PeakTable(NamedTuple):
    """A peak table as read by ``read_peak_table``.

    Attributes:
        table: one row per feature, indexed by (Compound, m/z, retention
            time); one column per injection, indexed by (biological group,
            sample, injection). filter.py's ``table``.
        header: the header text of the file's first three columns, three rows
            of three, for writing tables back out in the same layout.
    """
    table: pd.DataFrame
    header: tuple


def read_peak_table(peaktable, samplelist, metadata):
    """
    Read a peak table in MPACT's format, with each injection's biological
    group and sample looked up in the sample list and extract metadata.

    Args:
        peaktable: the peak table: three header rows (two this replaces, then
            Compound, m/z, Retention time (min) and the injection names) and
            one row per feature.
        samplelist: CSV with Injection and Sample_Code.
        metadata: CSV with Sample_Code and Biological_Group.

    Returns:
        PeakTable: every feature of the file, including any with no signal.
    """
    print('Loading files')

    # Import sample/extract metadata
    extractmetadata = pd.read_csv(metadata, sep=',', header=0, index_col=None)

    # Import instrument sample list
    samples = pd.read_csv(samplelist, sep=',', header=0, index_col=None)

    # Join extract metadata and sample list by the sample code
    combinedmetadata = (extractmetadata.set_index('Sample_Code')
                        .join(samples.set_index('Sample_Code'))
                        .reset_index().set_index('Injection'))

    # Import feature list
    msdata = pd.read_csv(peaktable, sep=',', header=None, index_col=[0, 1, 2], low_memory=False)

    # Iterate over header to format
    for position, elem in enumerate(msdata.iloc[1]):
        msdata.iloc[1, position] = combinedmetadata.loc[
            msdata.iloc[2, position], 'Sample_Code']
        msdata.iloc[0, position] = combinedmetadata.loc[
            msdata.iloc[2, position], 'Biological_Group']

    # Turn the edited first three rows into the column header and type the
    # values, exactly as reading the file back with a three-row header does
    # (dtype inference, blank and repeated header cells): written to memory
    # and read back, which is what the formatted peak table on disk used to
    # be for.
    buffer = io.StringIO()
    msdata.to_csv(buffer, header=False, index=True)
    buffer.seek(0)
    formatted = pd.read_csv(buffer, sep=',', header=[0, 1, 2], index_col=[0])
    del msdata, buffer

    index = pd.MultiIndex.from_arrays(
        [formatted.index, formatted.iloc[:, 0], formatted.iloc[:, 1]], names=list(LABELS))
    table = formatted.iloc[:, 2:].set_axis(index, axis=0)
    table.columns = table.columns.remove_unused_levels().set_names(['Group', 'Sample', 'Injection'])
    names = formatted.columns.names
    header = tuple((names[row] or '', formatted.columns[0][row], formatted.columns[1][row])
                   for row in range(3))
    return PeakTable(table, header)


# --------------------------------------------------------------------------- #
# outputs
# --------------------------------------------------------------------------- #

def _unnamed(header, columns):
    """``header`` with its blank cells in ``columns`` named as pandas names a
    blank header cell it reads ('Unnamed: <column>_level_<row>')."""
    return tuple(tuple(cell if cell or col not in columns else f'Unnamed: {col}_level_{row}'
                       for col, cell in enumerate(cells))
                 for row, cells in enumerate(header))


def table_headers(header, settings):
    """
    The header text of the first three columns of <name>_formatted.csv (and
    _filtered.csv) at the end of a run, and of <name>_merged.csv.

    The stages that rewrote the formatted table changed it: merging wrote it
    from a three-level row index (which drops the m/z and RT header text, as
    _merged.csv shows) and reset the bottom row; the blank filter read it
    with no index column, so pandas named every blank cell; deconvolution
    read it with Compound as the index, naming blank m/z and RT cells.

    Args:
        header: ``PeakTable.header`` of the imported table.
        settings: the run's ``AnalysisSettings``.

    Returns:
        (header, merged header or None)
    """
    merged = None
    if settings.relfil and settings.merge:
        merged = tuple((cells[0], '', '') for cells in header)
        header = merged[:2] + (LABELS,)
    if settings.blnkfltr:
        header = _unnamed(header, (0, 1, 2))
    if settings.decon:
        header = _unnamed(header, (1, 2))
    return header, merged


def formatted_frame(table, header):
    """``table`` in the layout of <name>_formatted.csv: Compound as the
    index, m/z and RT as the first two columns, ``header`` as the text above
    the first three."""
    frame = table.reset_index(level=[1, 2])
    frame.columns = pd.MultiIndex.from_tuples(
        [tuple(cells[1] for cells in header), tuple(cells[2] for cells in header)] + list(table.columns),
        names=[cells[0] or None for cells in header])
    frame.index.name = None
    return frame


def merged_frame(table, header):
    """``table`` in the layout of <name>_merged.csv: (Compound, m/z, RT) as
    the index, header text in the first column only."""
    frame = table.copy(deep=False)
    frame.index = frame.index.set_names([None] * frame.index.nlevels)
    frame.columns = frame.columns.set_names([cells[0] or None for cells in header])
    return frame


def write_outputs(analysis, outputdir, peaktable, header):
    """
    Write a run's output files.

    Args:
        analysis: the ``MSFaST.Analysis`` of the run.
        outputdir: the directory to write to (it must exist).
        peaktable: the input peak table's path; the outputs are named after it.
        header: ``PeakTable.header`` of the imported table.
    """
    outputdir, peaktable = Path(outputdir), Path(peaktable)
    settings = analysis.settings

    def path(suffix):
        return outputdir / (peaktable.stem + suffix)

    final, merged = table_headers(header, settings)
    formatted_frame(analysis.imported, header).to_csv(outputdir / peaktable.name, header=True, index=True)
    formatted_frame(analysis.table, final).to_csv(path('_formatted.csv'), header=True, index=True)
    formatted_frame(analysis.filtered, final).to_csv(path('_filtered.csv'), header=True, index=True)
    analysis.iondict.to_csv(outputdir / 'iondict.csv', header=True, index=True)

    if analysis.merged is not None:
        merged_frame(analysis.merged, merged).to_csv(path('_merged.csv'), header=True, index=True)
    if analysis.summary is not None:
        analysis.summary[['average']].to_csv(path('_groupaverages.csv'), header=True, index=True)
        summary = analysis.summary if analysis.errprop is None else analysis.errprop
        summary.to_csv(path('_summarydata.csv'), header=True, index=True)
    if analysis.msp is not None:
        with open(str(path('.msp')), 'w') as f:
            f.write(analysis.msp)
    if analysis.adduct_attribution is not None:
        analysis.adduct_attribution.to_csv(outputdir / 'adduct_attribution.csv', index=False)
    if analysis.normfactors is not None:
        analysis.normfactors.to_csv(path('_normfactors.csv'), header=True, index=True)
        formatted_frame(analysis.filtered_raw, final).to_csv(path('_filtered_raw.csv'), header=True, index=True)
    if analysis.teststats is not None:
        analysis.teststats.to_csv(path('_teststats.csv'), header=True, index=True)
        analysis.qvalues.to_csv(path('_qvalues.csv'), index=True, header=True)


def write_analysisinfo(path, analysis, peaktable, samplelist, metadata, runtime):
    """
    Write analysisinfo.txt, the run's record of its inputs, settings and how
    many features each filter removed.

    Args:
        path: where to write it.
        analysis: the ``MSFaST.Analysis`` of the run.
        peaktable, samplelist, metadata: the input files, as given.
        runtime (float): seconds the run took.
    """
    s = analysis.settings
    ionfilters, groupionlists = analysis.ionfilters, analysis.groupionlists
    columns = analysis.filtered.columns
    total = analysis.raw_count
    passed = len(analysis.filtered.index)

    def failing(label, ions):
        return (label + ': ' + str(len(ions)) + '/' + str(total) + ' '
                + str(round(100 * len(ions) / total, 2)) + '%\n')

    with open(path, 'w') as analysisrec:
        analysisrec.writelines(['Analysis Date: ' + str(datetime.now()) + '\n',
                                'Runtime: ' + str(round(runtime, 2)) + ' seconds\n',
                                'Input file: ' + str(peaktable) + '\n',
                                'Sample list: ' + str(samplelist) + '\n',
                                'Extract metadata file: ' + str(metadata) + '\n',
                                'Number of injections: ' + str(columns.get_level_values(2).nunique()) + '\n',
                                'Number of samples: ' + str(columns.get_level_values(1).nunique())  + '\n',
                                'Number of biological groups: ' + str(columns.get_level_values(0).nunique())  + '\n',
                                '\n',
                                '\n',
                                '---Filtering---\n',
                                '-CV filtering-\n',
                                'CV threshold: ' + str(s.cvthresh) + '\n',
                                ('CV sample cutoff (beta): ' + str(s.cvgate_frac)
                                 + ' x feature maximum\n') if s.cvgate else '',
                                ('Sample normalization (beta): '
                                 + {'sum': 'total signal', 'pqn': 'probabilistic quotient'}[s.samplenorm]
                                 + '\n'
                                 + ('Left out of normalization: '
                                    + ', '.join(map(str, s.samplenorm_skip or []))
                                    + '\n' if s.samplenorm_skip else '')
                                 ) if s.normalizing else '',
                                '\n',
                                '-Relative filtering-\n',
                                'Ringing window: ' + str(s.ringingwin) + '\n',
                                'Isotopic peak window: ' + str(s.isopeakwin) + '\n',
                                'Dimer filter window: ' + str(s.dimerpeakwin) + '\n',
                                'RT window: ' + str(s.RTwin) + '\n',
                                'max isotopic peak shift: ' + str(s.maxisowin) + '\n',
                                '\n',
                                'Total features: ' + str(len(analysis.imported.index)) + '\n'])

        text = ''
        if s.mdfil:
            text += failing('Features failing mass defect filtering', ionfilters['massdefect'].ions)
        if s.relfil:
            text += failing('Features failing peak correction filtering', ionfilters['relfil'].ions)
        if s.blnkfltr:
            text += failing('Features failing blank filtering', groupionlists[s.blnkgrp])
        if s.decon:
            text += failing('Features failing in-source/deconvolution filtering', ionfilters['insource'].ions)
        if s.adductgrp:
            text += failing('Features removed by adduct grouping', ionfilters['adduct'].ions)
        if s.CVfil:
            text += failing('Features failing CV filtering', ionfilters['cv'].ions)
        text += 'Features failing any filters: ' + str(total - passed) + '/' + str(total) + ' ' + str(round(100 * (total - passed) / total, 2)) + '%\n'
        text += 'Features passing all filters: ' + str(passed) + '/' + str(total) + ' ' + str(round(100 * passed / total, 2)) + '%\n'

        analysisrec.writelines([text,
                                '\n',
                                '\n',
                                '---Graphing Parameters---\n',
                                'Filters: \n'])

        for elem in normalize_graphfilters(s.graphfilters):
            analysisrec.write(elem + '\n')

        analysisrec.writelines(['\n',
                                '-Groups-\n'])

        for elem in s.querylist:
            analysisrec.write(elem + '\n')

        analysisrec.writelines(['\n',
                                '-Plots generated-\n',
                                'RT/mz: ' + str(s.MZRTplt) + '\n',
                                'RT/mz/FC: ' + str(s.FC3Dplt) + ' ' + str(s.statstgrps) + '\n',
                                'KMD/mz ' + str(s.KMD) + '\n',
                                #'KMD/mz/RT ' + str(analysis_params.___) + '\n',
                                'PCA unfiltered: ' + str(s.PCA) + '\n',
                                'PCA filtered: ' + str(s.PCA) + '\n',
                                'Dendrogram (ward) unfiltered: ' + str(s.Dendrogram) + '\n',
                                'Dendrogram (ward) Filtered: ' + str(s.Dendrogram) + '\n',
                                'Volcano plot: ' + str(s.Volcanoplt) + ' ' + str(s.statstgrps) + '\n',])
