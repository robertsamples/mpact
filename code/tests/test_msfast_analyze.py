"""The in-memory pipeline (``MSFaST.analyze``) and its settings.

``run_MSFaST`` used to hand every intermediate table from one stage to the
next through CSV files in the output directory, and every stage read its
settings off the same ``analysis_parameters`` object. Now ``analyze`` takes a
peak table and an ``AnalysisSettings`` and returns every table in memory,
``msfastio`` owns the files, and ``run_MSFaST(params)`` is the interpreter
that connects the two for callers that still pass ``analysis_parameters``.
These tests hold that split in place against the bundled example dataset.
"""

import dataclasses
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import msfastio
from analysissettings import AnalysisSettings
from groupsets import GroupSetModel, build_query_dict
from MSFaST import Analysis, AnalysisResult, analysis_parameters, analyze, run_MSFaST

REPO_ROOT = Path(__file__).resolve().parents[2]
EXAMPLE_DIR = REPO_ROOT / 'rawdata' / 'PTY087I2'
PEAKTABLE = EXAMPLE_DIR / '200826_PTY087I2codingdataset.csv'
SAMPLELIST = EXAMPLE_DIR / 'samplelist.csv'
METADATA = EXAMPLE_DIR / 'extractmetadata.csv'
ALL_GROUPS = ['Blanks', 'Media', '0um_Ce', '250um_Ce']


def full_settings():
    """Every legacy stage on, as test_msfast_pipeline.py runs it."""
    model = GroupSetModel()
    model.add('Features not in blanks', all_groups=ALL_GROUPS)
    model.update(0, src=[g for g in ALL_GROUPS if g != 'Blanks'], excl=['Blanks'])
    graphfilters = ['cv', 'rel', 'insource']
    querydict = build_query_dict(model, graphfilters)
    return AnalysisSettings(relfil=True, merge=True, maxisowin=3, grpave=True, prperr=True,
                            blnkfltr=True, blnkgrp='Blanks', blankfilthresh=0.01,
                            CVfil=True, cvthresh=0.2, decon=True, deconthresh=0.95,
                            FC=True, Ttest=True, statstgrps=['250um_Ce', '0um_Ce'],
                            graphfilters=graphfilters, querydict=querydict,
                            querylist=list(querydict))


def params_for(settings, outputdir):
    """An ``analysis_parameters`` carrying ``settings``, the way the desktop
    app and MPACT Web build one."""
    params = analysis_parameters()
    for setting in dataclasses.fields(settings):
        setattr(params, setting.name, getattr(settings, setting.name))
    params.filename = PEAKTABLE
    params.samplelistfilename = SAMPLELIST
    params.extractmetadatafilename = METADATA
    params.outputdir = outputdir
    return params


@pytest.fixture(scope='module')
def peaks():
    return msfastio.read_peak_table(PEAKTABLE, SAMPLELIST, METADATA)


def _ions(filters):
    return {name: sorted(map(str, found.ions)) for name, found in filters.items()}


def test_analyze_reads_and_writes_no_files(peaks, tmp_path, monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError('analyze read or wrote a CSV file')

    monkeypatch.setattr(pd, 'read_csv', refuse)
    monkeypatch.setattr(pd.DataFrame, 'to_csv', refuse)
    monkeypatch.setattr(pd.Series, 'to_csv', refuse)
    monkeypatch.chdir(tmp_path)

    analysis = analyze(peaks.table, full_settings())

    assert isinstance(analysis, Analysis)
    assert 0 < len(analysis.filtered) < len(analysis.imported)
    assert set(analysis.ionfilters) == {'relfil', 'cv', 'insource'}
    assert analysis.msp.startswith('Name: ')
    assert list(tmp_path.iterdir()) == []


def test_analyze_leaves_the_peak_table_it_is_given_alone(peaks):
    before = peaks.table.copy()
    analyze(peaks.table, full_settings())
    pd.testing.assert_frame_equal(peaks.table, before)


def test_run_msfast_writes_exactly_what_analyze_returns(peaks, tmp_path):
    settings = full_settings()
    result = run_MSFaST(params_for(settings, tmp_path))
    analysis = analyze(peaks.table, settings)

    assert isinstance(result, AnalysisResult)
    assert _ions(result.ionfilters) == _ions(analysis.ionfilters)
    assert ({name: sorted(map(str, ions)) for name, ions in result.groupionlists.items()}
            == {name: sorted(map(str, ions)) for name, ions in analysis.groupionlists.items()})
    assert ({name: found.ionlist for name, found in result.groupsets.items()}
            == {name: found.ionlist for name, found in analysis.groupsets.items()})

    # Floats are written in full, so reading them back exactly gives the
    # tables analyze returned.
    filtered = pd.read_csv(tmp_path / (PEAKTABLE.stem + '_filtered.csv'), header=[0, 1, 2],
                           index_col=[0], float_precision='round_trip')
    assert list(filtered.index) == list(analysis.filtered.index.get_level_values(0))
    np.testing.assert_array_equal(filtered.iloc[:, 2:].to_numpy(float),
                                  analysis.filtered.to_numpy(float))

    iondict = pd.read_csv(tmp_path / 'iondict.csv', index_col=0, float_precision='round_trip')
    assert list(iondict.columns) == list(analysis.iondict.columns)
    assert list(iondict.index) == list(analysis.iondict.index)
    for column in analysis.iondict.columns:
        if pd.api.types.is_float_dtype(analysis.iondict[column]):
            np.testing.assert_array_equal(iondict[column].to_numpy(float),
                                          analysis.iondict[column].to_numpy(float), err_msg=column)

    assert (tmp_path / 'analysisinfo.txt').exists()


def test_from_params_reads_every_setting_back(tmp_path):
    settings = full_settings()
    assert AnalysisSettings.from_params(params_for(settings, tmp_path)) == settings


def test_from_params_names_a_setting_the_run_needs(tmp_path):
    params = params_for(full_settings(), tmp_path)
    del params.cvthresh
    with pytest.raises(AttributeError, match='cvthresh'):
        AnalysisSettings.from_params(params)


def test_a_stage_that_is_off_needs_none_of_its_settings(tmp_path):
    params = params_for(AnalysisSettings(blnkfltr=False), tmp_path)
    del params.blnkgrp
    assert AnalysisSettings.from_params(params).blnkgrp == ''

    params.blnkfltr = True
    with pytest.raises(AttributeError, match='blnkgrp'):
        AnalysisSettings.from_params(params)


def test_settings_older_sessions_lack_take_their_defaults(tmp_path):
    params = params_for(full_settings(), tmp_path)
    for name in ('mdfil', 'relfil_mode', 'adductgrp', 'samplenorm', 'cvgate', 'adduct_rt_win'):
        delattr(params, name)
    settings = AnalysisSettings.from_params(params)
    assert not (settings.mdfil or settings.adductgrp or settings.normalizing or settings.cvgate)
    assert settings.relfil_mode == 'legacy'
    assert settings.adduct_window() == settings.RTwin


def test_the_mass_defect_band_follows_the_halogen_switch():
    settings = AnalysisSettings()
    assert settings.mass_defect_band() == (settings.md_hi_slope, settings.md_hi_int,
                                           settings.md_lo_slope, settings.md_lo_int)
    settings.md_halogen = True
    assert settings.mass_defect_band() == (settings.md_hi_slope, settings.md_hi_int,
                                           settings.md_lo_slope_halogen, settings.md_lo_int_halogen)


@pytest.mark.parametrize('changes, message', [
    ({'grpave': False}, 'error propagation needs group averaging'),
    ({'grpave': False, 'prperr': False, 'FC': True}, 'fold change needs group averaging'),
    ({'prperr': False, 'Ttest': True}, 't-tests need error propagation'),
])
def test_analyze_refuses_a_stage_without_the_stage_it_needs(changes, message):
    # Checked before any work: the file-based pipeline got part way and then
    # stopped on a missing file.
    with pytest.raises(ValueError, match=message):
        analyze(pd.DataFrame(), AnalysisSettings(**changes))


def test_table_headers_name_the_cells_each_rewrite_named():
    blank = ('', '', '')
    header = (blank, blank, msfastio.LABELS)
    off = {'relfil': False, 'blnkfltr': False, 'decon': False}

    assert msfastio.table_headers(header, AnalysisSettings(**off)) == (header, None)

    # Deconvolution read the table with Compound as the index: pandas named
    # the blank m/z and retention time cells.
    final, _ = msfastio.table_headers(header, AnalysisSettings(**{**off, 'decon': True}))
    assert final[:2] == (('', 'Unnamed: 1_level_0', 'Unnamed: 2_level_0'),
                         ('', 'Unnamed: 1_level_1', 'Unnamed: 2_level_1'))

    # The blank filter read it with no index column: every blank cell.
    final, _ = msfastio.table_headers(header, AnalysisSettings(**{**off, 'blnkfltr': True}))
    assert final[0] == ('Unnamed: 0_level_0', 'Unnamed: 1_level_0', 'Unnamed: 2_level_0')

    # Merging wrote it from a three-level index, which loses the m/z and
    # retention time header text; _merged.csv keeps that layout.
    final, merged = msfastio.table_headers(header, AnalysisSettings(**{**off, 'relfil': True}))
    assert merged == (blank, blank, ('Compound', '', ''))
    assert final == (blank, blank, msfastio.LABELS)
