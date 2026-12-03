# -*- coding: utf-8 -*-
"""
Created on Mon Feb 20 22:19:37 2023

@author: rsamples

MPACT
Copyright 2023, 2026, Robert M. Samples
"""
import pandas as pd


def mean_abundance(table):
    """Each feature's mean abundance over every injection, to four decimal
    places, indexed by Compound: the fragment intensities written to the .msp.

    Args:
    - table: the peak table as imported (filter.py's ``table``).
    """
    means = round(table.transpose().mean(), 4)
    means.index = table.index.get_level_values(0)
    return means


def msp_lines(ionfilter_obj, abundance):
    """
    The .msp text for an ionfilter object, line by line: one entry per
    precursor (the keys of its ``merge``) with its fragments as the peaks.

    Parameters:
    - ionfilter_obj: ionfilter object
        Object containing information about the ions to be extracted
    - abundance: Series
        Mean abundance by Compound (``mean_abundance``)
    """
    ionmerge = ionfilter_obj.merge
    keys = list(ionfilter_obj.merge.keys())
    for precursor in keys:
        if 'Da' in ionmerge[precursor].target:
            mass = ionmerge[precursor].target.split(' ')[0]
        else:
            mass = ionmerge[precursor].target.split('_')[1].strip('m/z').strip('n')
        yield 'Name: Unknown (' + ionmerge[precursor].target + ')\n'  # MSP file requires a name field, but it can be left empty
        yield 'Charge:\n'  # MSP file requires a formula field, but it can be left empty
        yield 'Precursor: ' + mass + '\n'  # MSP file requires a formula field, but it can be left empty
        yield 'Comment: ' + ionmerge[precursor].target + '\n'  # MSP file requires a formula field, but it can be left empty
        sources = ionmerge[precursor].sources
        # Num peaks must equal the total number of fragment lines actually
        # written below (the nested loop emits one line per fragment across
        # every sublist). The previous ``numpeaks = len(frags)`` overwrote
        # rather than accumulated, so it only reported the last sublist's
        # length; identical for the sole live caller (decon, where
        # ``sources == [[frag, ...]]`` is a single sublist) but wrong for any
        # multi-sublist merge. ``sum`` makes the count correct by construction.
        numpeaks = sum(len(frags) for frags in sources)
        yield 'Num peaks: ' + str(numpeaks) + '\n'  # Number of peaks
        for frags in sources:
            for fragment in frags:
                if 'Da' in ionmerge[precursor].target:
                    yield fragment.split(' ')[0] + ' ' + str(abundance.loc[fragment]) + '\n'  # Write each source fragment
                else:
                    yield fragment.split('_')[1].strip('m/z').strip('n') + ' ' + str(abundance.loc[fragment]) + '\n'  # Write each source fragment
        yield '\n'  # MSP file requires a name field, but it can be left empty


def msp_text(ionfilter_obj, table):
    """The .msp for ``ionfilter_obj`` as one string, from the imported peak
    table, or None if its abundances cannot be worked out (then no file was
    written).

    The entries are generated one line at a time, as convert_to_msp writes
    them: an entry that fails part way (a Compound id it cannot read a mass
    from, say) prints 'Error in MSP writer' and the text stops there, as the
    file did.
    """
    try:
        abundance = mean_abundance(table)
    except Exception:
        print('Error in MSP writer')
        return None
    lines = []
    try:
        for line in msp_lines(ionfilter_obj, abundance):
            lines.append(line)
    except Exception:
        print('Error in MSP writer')
    return ''.join(lines)


def convert_to_msp(ionfilter_obj, analysis_params):
    """
    Convert ionfilter object to .msp file format.

    Parameters:
    - ionfilter_obj: ionfilter object
        Object containing information about the ions to be extracted
    - analysis_params: analysis_params object
        Object containing information about the location and properties of the input file and output directory

    Returns:
    None

    Behavior:
    - Reads the input csv file and extracts the relevant data
    - Writes a .msp file containing the relevant data from the ionfilter object
    """
    msdata = round(pd.read_csv(analysis_params.filename, sep = ',', header = [0,1,2], index_col = [0]).iloc[:,2:].transpose().mean(), 4)
    with open(str(analysis_params.outputdir / (analysis_params.filename.stem + '.msp')), 'w') as f:
        for line in msp_lines(ionfilter_obj, msdata):
            f.write(line)
