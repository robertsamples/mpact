"""
MPACT
Copyright 2022, Robert M. Samples, Sara P. Puckett, and Marcy J. Balunas
Modifications Copyright 2026, Robert M. Samples and Yilu Chen

The filters. Each one works on tables in memory and returns what it found;
none of them reads or writes a file. ``MSFaST.analyze`` runs them in order and
``msfastio`` writes the results. The tables:

- ``table``: the peak table, one row per feature and one column per
  injection. Rows are indexed by (Compound, m/z, retention time) and columns
  by (biological group, sample, injection): the layout of ``_formatted.csv``
  read with ``header=[0, 1, 2], index_col=[0, 1, 2]``.
- ``iondict``: one row per feature of the imported table, indexed by
  Compound, with its m/z and retention time, the fractional part of its m/z
  (``kmd``) and a column for each filter's result. A filter returns a copy
  with its columns added.

The functions at the end that take ``analysis_params`` are the file-based
versions earlier releases ran, kept for code written against them: each reads
the run's files, calls the function above it and writes the files back as
before.
"""

import math

import numpy as np
import pandas as pd
import scipy.cluster.hierarchy as spc
from scipy import stats

import mspwriter
import qualityscore
from analysissettings import AnalysisSettings


class ionmerge:
    """
    A class representing a target ion and sources to merge for mispicked filter.

    Parameters:
        target (str): The target ion to merge.
        sources (list): A list of sources to merge with the target ion.

    Attributes:
        target (str): The target ion to merge.
        sources (list): A list of sources to merge with the target ion.
    """
    def __init__(self, target, sources):
            self.target = target
            self.sources = []
            self.sources.append(sources)

class ionfilter:
        """
        A class representing a general ionfilter with parameters and a list of ions to remove.

        Parameters:
            parameters (dict): A dictionary of parameters for the ionfilter.
            ionlist (list): A list of ions to remove.

        Attributes:
            params (dict): A dictionary of parameters for the ionfilter.
            ions (list): A list of ions to remove.
            merge (list): A list of ionmerge objects.
        """
        def __init__(self, parameters, ionlist):
            self.params = parameters
            self.ions = ionlist
            self.merge = []



def reformatcorr(corr): #reformat to for pos in range(1:corr.shape[0]) or something like that
    """
    Reformats a correlation matrix to generate a list from sequential columns.

    Parameters:
        corr (pd.DataFrame): The correlation matrix to be reformatted.

    Returns:
        np.ndarray: A reformatted array derived from the input correlation matrix.
    """
    corr = corr.to_numpy()
    reformatted = corr[1:,0]
    pos = 1
    while pos < corr.shape[0]:
        reformatted = np.append(reformatted, corr[pos+1:,pos], axis=0)
        pos = pos + 1
    reformatted = 1-np.where(reformatted<0, 0, reformatted)
    return(reformatted)


# -----The peak table in memory-----
def feature_frame(table):
    """Compound, m/z and retention time of every feature of ``table``, as
    three columns in table order (``_formatted.csv`` read with
    ``header=[2]``, cut to those columns)."""
    return pd.DataFrame({'Compound': table.index.get_level_values(0),
                         'm/z': table.index.get_level_values(1),
                         'Retention time (min)': table.index.get_level_values(2)})


def by_compound(table):
    """``table`` indexed by Compound alone."""
    return table.set_axis(table.index.get_level_values(0), axis=0)


def tidy(table):
    """Drop index and column labels no row or column uses any more, as a
    table read back from a file would have."""
    table = table.copy(deep=False)
    table.index = table.index.remove_unused_levels()
    table.columns = table.columns.remove_unused_levels()
    return table


def rows_of(table, compounds):
    """The rows of ``table`` for ``compounds``, in that order: what
    ``.loc[compounds]`` gives on the table indexed by Compound."""
    positions = table.index.get_level_values(0).get_indexer_for(compounds)
    if (positions < 0).any():
        raise KeyError('not in the peak table: ' + str(list(np.asarray(compounds, dtype=object)[positions < 0])))
    return tidy(table.iloc[positions])


def with_pass(iondict, column, failed):
    """A copy of ``iondict`` with ``column`` False for the ``failed`` ions."""
    iondict = iondict.copy()
    iondict[column] = ~iondict.index.isin(failed)
    return iondict


# -----In-source fragment deconvolution-----
def deconvolve(table, iondict, deconthresh):
    """
    In-source fragment deconvolution.

    Features at one retention time are clustered by the correlation of their
    abundances across injections; in each cluster the feature of highest m/z
    is kept as the precursor and the others are its in-source fragments.

    Parameters:
        table (DataFrame): the peak table.
        iondict (DataFrame): the feature dictionary.
        deconthresh (float): the correlation a cluster's members must share.

    Returns:
        (ionfilter, DataFrame, DataFrame): the fragments (``merge`` maps each
        precursor to an ``ionmerge`` of its fragments), the feature dictionary
        with ``pass_insource`` added, and the peak table without the
        fragments.
    """
    msdata_ind = feature_frame(table).set_index('Compound')
    rtlist = msdata_ind['Retention time (min)'].unique()
    msdata = by_compound(table)

    # Initialize variables
    singleslist = []
    insourcelist = []
    clusterlist = []
    clusterdfs = []
    filtereddf = msdata_ind
    mergegroups = {}

    # Loop through retention times
    for elem in rtlist:
        filtereddf = msdata_ind.loc[msdata_ind.iloc[:, 1] == elem, :]

        if len(filtereddf.index) == 1:
            singleslist.append(filtereddf.index.to_list()[0])
        else:
            # Perform deconvolution
            unseplist = filtereddf.index.tolist()
            filtereddf2 = msdata.loc[unseplist, :].transpose()
            corr = filtereddf2.corr()
            corr2 = reformatcorr(corr)
            linkage = spc.linkage(corr2, method='complete')
            np.clip(linkage, 0, None, linkage)
            idx = spc.fcluster(linkage, 1 - deconthresh, 'distance')

            # Group peaks by cluster
            decongroups = {}
            for group in range(1, max(idx) + 1):
                decongroups[group] = []
            for peak in range(0, idx.shape[0]):
                if peak < len(unseplist):
                    decongroups[idx[peak]].append(unseplist[peak])

            # Append groups to appropriate lists
            for group in decongroups:
                if len(decongroups[group]) == 1:
                    singleslist.append(decongroups[group][0])
                else:
                    clusterlist.append(decongroups[group])
                    tempdf = msdata_ind.loc[decongroups[group]].sort_values(by=['m/z'], ascending=False)
                    if len(tempdf.index.to_list()) > 0:
                        precursor = tempdf.index.to_list()[0]
                        fragments = tempdf.index.to_list()[1:]
                        singleslist.append(precursor)
                        insourcelist += fragments
                        clusterdfs.append(tempdf)
                        mergegroups[precursor] = ionmerge(precursor, fragments)

    found = ionfilter('', insourcelist)
    found.merge = mergegroups
    return found, with_pass(iondict, 'pass_insource', insourcelist), rows_of(table, singleslist)


# -----CV Filtering-----
def listfilter(msdata, ionlist, include):
    """
    Filters msdata based on the ions in ionlist.

    Parameters:
        msdata (pandas.DataFrame): Dataframe to filter.
        ionlist (list): List of ions to filter by.
        include (bool): If True, keep ions in ionlist. If False, remove ions in ionlist.

    Returns:
        pandas.DataFrame: Filtered dataframe.
    """
    if include:
        msdata = msdata[msdata.iloc[:, 0].isin(ionlist)]
    else:
        msdata = msdata[~msdata.iloc[:, 0].isin(ionlist)]
    return msdata


def _ions_above(group, normalized, threshold):
    """The ions (first index level) whose ``group`` value is above ``threshold``."""
    # Filters ions based on group presence > 100 ions/abundance
    normalized = normalized[normalized[group] > threshold]
    normalized = normalized.reset_index()
    # Returns filtered dataframe index as list
    return normalized.iloc[0:,0].tolist()


def groupfilter(group, msdata_blankfilterg, analysis_params):
    """
    Filters ions in msdata_blankfilterg based on presence in group.

    Parameters:
        group (str): Group to filter by.
        msdata_blankfilterg (pandas.DataFrame): Dataframe to filter.
        analysis_params (object): Analysis parameters (``blankfilthresh``).

    Returns:
        list: List of filtered ions.
    """
    return _ions_above(group, msdata_blankfilterg, analysis_params.blankfilthresh)


def group_ion_lists(summary, threshold):
    """
    The ions present in each biological group: those whose group average is
    above ``threshold`` times their highest group average.

    Parameters:
        summary (DataFrame): an ``average`` column indexed by Compound, m/z,
            RT and Group (``stats.group_summary``).
        threshold (float): ``blankfilthresh``.

    Returns:
        dict: Dictionary of group ion lists.
    """
    msdata_blankfilterg = summary[['average']].unstack()
    msdata_blankfilterg.columns = msdata_blankfilterg.columns.droplevel()
    msdata_blankfilterg['max'] = msdata_blankfilterg.max(numeric_only=True, axis=1)
    for column in msdata_blankfilterg:
        msdata_blankfilterg[column] = msdata_blankfilterg[column] / msdata_blankfilterg['max']
    msdata_blankfilterg = msdata_blankfilterg.drop(columns=['max'])
    biolgroups = msdata_blankfilterg.columns.tolist()
    groupionlists = {}
    for group in biolgroups:
        groupionlists[group] = _ions_above(group, msdata_blankfilterg, threshold)
    return groupionlists


def blank_filter(table, iondict, blanks, blank_group):
    """
    Remove the ions found in the blank group, and the blank group's columns.

    Returns:
        (DataFrame, DataFrame): the peak table, and the feature dictionary
        with ``pass_blnkfil`` added.
    """
    table = table[~table.index.get_level_values(0).isin(blanks)]
    table = tidy(table.drop(blank_group, axis=1, level=0))
    return table, with_pass(iondict, 'pass_blnkfil', blanks)


def cv_filter(table, iondict, threshold, cvparam='median CV', gate=False, gate_frac=0.01):
    """
    Filters ions based on the coefficient of variation (CV).

    Each sample's CV is taken over its technical replicate injections, then
    summarised per feature as the average or median over samples.

    Beta (``gate``): only samples whose mean is at least ``gate_frac`` of the
    feature's highest sample mean count towards the summary. In a varied set
    of samples a compound may be real in a few and sit near the noise in many
    others, and those noisy CVs would otherwise decide the median.

    Returns:
        (ionfilter, DataFrame): the ions whose ``cvparam`` is not below
        ``threshold``, and the feature dictionary with 'average CV',
        'median CV' (with ``gate``, 'CV samples used'), the missing-injection
        share and ``pass_cvfil`` added.
    """
    print('Running CV filter')

    # Works on the wide table (features x injections) and summarises across
    # columns, rather than stacking it into one row per value.
    by_sample = table.T.groupby(level=[0, 1], sort=True)
    mean_values = by_sample.mean().T     # features x (group, sample)
    std_values = by_sample.std().T
    del by_sample

    # Per feature, the share of its CV samples with an injection missing:
    # the data quality score's Multimodality (qualityscore.py).
    missing = qualityscore.missing_injections(table, float(gate_frac) if gate else None)

    # Calculate CV (NaN for a sample with one injection or no signal)
    msdata_cv = std_values / mean_values
    msdata_cv.index = msdata_cv.index.get_level_values(0)
    mean_values.index = msdata_cv.index

    if gate:
        frac = float(gate_frac)
        print(f'  beta: samples below {frac:g} x the feature maximum left out of its CV')
        msdata_cv = msdata_cv.where(mean_values.ge(mean_values.max(axis=1) * frac, axis=0))

    # Calculate average and median CV across samples
    iondict = iondict.copy()
    iondict['average CV'] = msdata_cv.mean(axis=1)
    iondict['median CV'] = msdata_cv.median(axis=1)
    if gate:
        iondict['CV samples used'] = msdata_cv.notna().sum(axis=1)
    iondict[qualityscore.MISSING_COLUMN] = missing

    # Determine ions to keep and reject based on CV threshold
    ionlist = table.index.get_level_values(0).tolist()
    cvkeeplist = iondict[iondict[cvparam] < threshold].index.tolist()
    cvfilterlist = list(set(ionlist) - set(cvkeeplist))
    iondict['pass_cvfil'] = ~iondict.index.isin(cvfilterlist)
    return ionfilter(threshold, cvfilterlist), iondict


# -----Deringing and relational filter algorithm-----
def relational_filter(table, iondict, ringingwin, maxisowin, RTwin, dimerpeakwin):
    """
    Implements a de-ringing and relational filtering algorithm for MS data.

    Returns:
        (ionfilter, DataFrame): the ions removed (``merge`` maps each kept ion
        to an ``ionmerge`` of the ions removed in its favour), and the
        feature dictionary with ``pass_relfil`` added.

    The algorithm works by first sorting the MS data by m/z, and then iterating over the data one ion at a time,
    comparing each ion to all subsequent ions that fall within a certain mass and retention time window.
    Ions that meet certain criteria are then merged into a single ion using the ionmerge class.

    The filtering criteria includes:
    - A mass difference of less than a specified value
    - A retention time difference of less than a specified value
    - A difference between the mass difference and its floor when multiplied by a factor, indicating the presence of ring artifacts
    - A difference between the mass difference and 0.5004 when accounting for the doubly-charged dimer, indicating the presence of dimer peaks
    """
    print('Running relational filter')
    pdindex = feature_frame(table)
    pdindex = pdindex.sort_values(['m/z'], ascending=[1])
    npindex = pdindex.to_numpy()

    # cut_set holds what cut_ions lists, for the "already removed" tests: the
    # same answers as searching the list, without a scan per pair of ions.
    ion_position, ion_comp_pos, current_rt, current_mass, mass_diff, kmd_diff, cut_ions, mergegroups = 0, 0, 0, 0, 0, 0, [], {}
    cut_set = set()
    for ions in npindex[0:,0]: #scrolls through ions in order and checks if any subsequent ions fall within time and mass filter range, any ions that are are copied to a list
        current_rt = npindex[ion_position, 2]
        current_mass = npindex[ion_position, 1]
        current_ion = npindex[ion_position, 0]
        ion_comp_pos = ion_position + 1
        if (current_ion not in cut_set):
            for ions in npindex[ion_comp_pos:, 0]: # the following statement checks if any peaks are within 0.05 min and in the mass filtering window.
                    #The mass filtering window works by checking if the difference of the two ions, when multiplied by two and floored, is even this
                    #corresponds to filtering out ions within 0.5 daltons of a peak or any of its first five isotopic peaks.
                mass_diff = abs((npindex[ion_comp_pos, 1] - current_mass))
                kmd_diff = mass_diff - math.floor(mass_diff)
                if ((npindex[ion_comp_pos, 1] - current_mass) > maxisowin - .4):
                    break    # breaks loop if we are already past the maximum consideration window for isotope shift, saves considerable processsing time.
                if ((abs(npindex[ion_comp_pos, 2]-current_rt) <= RTwin) # RT band
                    and ((npindex[ion_comp_pos, 1] - current_mass) <= maxisowin - .4)
                    and ((math.floor(mass_diff * (1/ringingwin)) % (1/ringingwin) == 0) #band for ringing
                    or ((kmd_diff - .5004 - (math.floor(mass_diff) * .007))  < dimerpeakwin)) #band for doubly charged dimer removal, CHECK TO SEE IF CAN USE MOD FOR THIS
                    and (npindex[ion_comp_pos, 0] not in cut_set)): # check if ion already removed

                    cut_ions.append(npindex[ion_comp_pos, 0]) #creates or appends merge group to indicate which ions to be merged. Merge not yet implimented
                    cut_set.add(npindex[ion_comp_pos, 0])
                    if current_ion in mergegroups:
                        mergegroups[current_ion].sources.append(npindex[ion_comp_pos, 0])
                    else:
                        mergegroups[current_ion] = ionmerge(current_ion, npindex[ion_comp_pos, 0])
                ion_comp_pos += 1
        ion_position += 1
    found = ionfilter('', cut_ions)
    found.merge = mergegroups
    return found, with_pass(iondict, 'pass_relfil', cut_ions)


# -----Beta peak correction (opt in: relfil_mode = 'beta')-----
def relational_filter_beta(table, iondict, rt_win, iso_ppm=3.0, iso_max_n=3, iso_ratio_max=0.70,
                           ring_ratio_max=0.01, ring_ppm=800.0, dimer_tol=0.02, corr_cut=0.75,
                           corr_p=0.05):
    """
    改进版关系过滤:去除同位素、振铃、二聚体三类冗余峰。

    相比原版的改进(每处都有注释):
    - 同位素:质量差=n×1.0033548(n=1~3),按ppm容差,且要求【弱于母峰】+ 跨样品相关高
    - 振铃:强度<母峰的一定比例(默认1%)+ 质量差<一定ppm(默认800ppm)——文献标准,不再用过宽的 floor(md*2)%2 判据
    - 二聚体:质量差小数部分≈0.5004(修正原版缺abs的bug)+ 弱于母峰 + 相关高
    - 全局扫描:每个峰独立在其RT窗内寻找母峰

    可调参数(默认值见函数签名):
        iso_ppm、iso_max_n、iso_ratio_max、ring_ratio_max、ring_ppm、dimer_tol、corr_cut、corr_p
        (rt_win 即原参数 RTwin)

    English summary: beta peak correction, opt in with relfil_mode = 'beta'
    (the legacy filter above stays the default). A feature is removed when a lighter
    co-eluting feature (within rt_win) qualifies as its parent, where
    ratio = feature max intensity / parent max intensity:
      isotope   mass difference = n x 1.0033548 (n = 1..3) within iso_ppm, ratio <= 0.7,
                and (ratio < 0.5 or correlated across samples)
      2+ ion    fractional mass difference within dimer_tol of 0.5004, ratio < 0.7, correlated
      ringing   mass difference < ring_ppm of m/z and ratio < ring_ratio_max
    "Correlated" = Pearson r > corr_cut and p < corr_p over the samples where either is
    detected (skipped, and passed, with fewer than four such samples).
    The legacy ringingwin / isopeakwin / dimerpeakwin / maxisowin settings are not used.

    Returns:
        (ionfilter, DataFrame): as ``relational_filter``.
    """
    print('Running relational filter (beta: isotope/ringing/dimer with intensity+correlation)')

    ring_ratio = ring_ratio_max
    C13 = 1.0033548

    # ---- m/z, RT ----
    pdindex = feature_frame(table)

    # ---- 各样品强度矩阵(用于强度比较 + 跨样品相关)----
    # 内存优化:用numpy数组+id->行号映射,不给每个峰单独存字典(省内存)
    _lvl0 = [str(c[0]) for c in table.columns]
    _keep = [i for i, g in enumerate(_lvl0) if ('BLANK' not in g.upper()) and (g.upper() != 'QC')]
    _IDS = table.index.get_level_values(0).to_numpy()
    _INT = table.iloc[:, _keep].apply(pd.to_numeric, errors='coerce').fillna(0.0).to_numpy(dtype=np.float32)  # float32省一半内存
    # IDs used as they come: not always integers (e.g. '0.80_418.1451n' from Progenesis)
    _row_of = {_IDS[k]: k for k in range(len(_IDS))}
    _MAX = _INT.max(axis=1)

    def _get_int(cid):
        k = _row_of.get(cid)
        return _INT[k] if k is not None else None
    def _get_max(cid):
        k = _row_of.get(cid)
        return float(_MAX[k]) if k is not None else 0.0

    def _corr_ok(id_a, id_b):
        """跨样品Pearson相关(CAMERA标准:r>corr_cut 且 p<corr_p)"""
        a, b = _get_int(id_a), _get_int(id_b)
        if a is None or b is None:
            return False
        mask = (a > 0) | (b > 0)
        if mask.sum() < 4:
            return True  # 样品太少无法检验,放行(靠质量差+RT)
        try:
            r, pv = stats.pearsonr(a[mask], b[mask])
        except Exception:
            return True
        if not np.isfinite(r):
            return True
        return (r > corr_cut) and (pv < corr_p)

    # ---- 全局扫描:按m/z排序,每个峰在RT窗内找母峰 ----
    arr = pdindex.sort_values(['m/z']).to_numpy()   # 列: Compound, m/z, RT
    comp = arr[:, 0]
    mz   = arr[:, 1].astype(float)
    rt   = arr[:, 2].astype(float)
    n = len(comp)
    order = np.argsort(mz)
    mzs = mz[order]

    cut_ions = []
    cut_set = set()
    mergegroups = {}

    # 迭代到收敛(删除会改变可用母峰),最多几轮
    changed = True
    rounds = 0
    while changed and rounds < 6:
        changed = False
        rounds += 1
        for i in range(n):
            cid = comp[i]
            if cid in cut_set:
                continue
            m0, r0 = mz[i], rt[i]
            i0 = _get_max(cid)
            lo = np.searchsorted(mzs, m0 - (iso_max_n + 0.1))
            hi = np.searchsorted(mzs, m0 - 1e-9)
            for oi in range(lo, hi):
                j = order[oi]
                pid = comp[j]
                if pid in cut_set or pid == cid:
                    continue
                dm = m0 - mz[j]
                if dm <= 0:
                    continue
                if abs(rt[j] - r0) > rt_win:
                    continue
                pmax = _get_max(pid)
                if pmax <= 0:
                    continue
                ratio = i0 / pmax
                kmd = dm - math.floor(dm)
                nn = round(dm / C13)
                iso_dev = abs(dm - nn * C13) / m0 * 1e6 if nn >= 1 else 1e9

                hit = False
                # 同位素:整数13C间隔 + 弱于母峰(<比例上限) + (相关高 或 强度比很低)
                if (1 <= nn <= iso_max_n) and (iso_dev < iso_ppm) and (0 < ratio <= iso_ratio_max):
                    if _corr_ok(pid, cid) or ratio < 0.5:
                        hit = True
                # 二聚体:质量差小数部分≈0.5004(修正abs) + 弱于母峰 + 相关
                if (not hit) and (abs(kmd - 0.5004) < dimer_tol) and (ratio < 0.7):
                    if _corr_ok(pid, cid):
                        hit = True
                # 振铃:强度<母峰比例 + 质量差<ring_ppm(紧邻)
                if (not hit) and (dm < m0 * ring_ppm / 1e6) and (ratio < ring_ratio):
                    hit = True

                if hit:
                    cut_ions.append(cid)
                    cut_set.add(cid)
                    if pid in mergegroups:
                        mergegroups[pid].sources.append(cid)
                    else:
                        mergegroups[pid] = ionmerge(pid, cid)
                    changed = True
                    break

    found = ionfilter('', cut_ions)
    found.merge = mergegroups
    return found, with_pass(iondict, 'pass_relfil', cut_ions)


# Ion masses (the atom less one electron), like H and NH4: Na and K were the
# neutral atoms' masses, which put both deltas 0.00055 Da (about 1 ppm at
# m/z 500) too high.
H = 1.007276
Na = 22.989218
K = 38.963158
NH4 = 18.033823
H2O = 18.010565
# 默认正离子(用户可传自己勾选的). 相对 M+H 的质量差:
DEFAULT_ADDUCTS = [
    ('M+Na',     Na - H),     # +21.9819
    ('M+K',      K - H),      # +37.9559
    ('M+NH4',    NH4 - H),    # +17.027
    ('M-H2O+H',  -H2O),       # -18.011 (在源丢1水)
    ('M-H4O2+H', -2*H2O),     # -36.021 (在源丢2水)
]


def adduct_group(table, iondict, adduct_list=None, ppm=3.0, rt_win=0.033, corr_cut=0.75,
                 corr_p=0.05, mode=''):
    """
    加合物 / 在源裂解(丢水) / 二聚体 归组模块(第二步新增)。

    围绕同一中性分子,把它的不同离子形式(M+Na/K/NH4、丢水、二聚体等)归为一组。
    判据:RT相同 + 质量差匹配加合物表(ppm) + 跨样品Pearson相关(CAMERA标准 r>corr_cut 且 p<corr_p)。
    每组选"检出均值最高"的峰为主峰,整行原样保留;其他离子形式移到归属表。

    输出:
      - 归属表(写为 adduct_attribution.csv)。一行一个峰,主峰在前(标'main'),归属峰跟随,
        组间空行分隔;含各样品峰面积、加合形式、m/z、RT。
      - iondict 增加两列:pass_adduct(主峰/未归组=True,归属峰=False)、adduct_form(离子形式)

    adduct_list:[(名称, 相对M+H质量差), ...];None则用默认正离子表 DEFAULT_ADDUCTS。
    用户可传自己勾选的加合物子集(名称+相对M+H的delta)。mode 'pos'/'neg' 定基准离子形式。

    English summary: beta adduct / in-source loss grouping, opt in with
    adductgrp = True. adduct_list is [(name, delta), ...], where delta
    is the m/z difference from the base ion ([M+H]+ in pos mode, [M-H]- in neg mode):
    M+Na = +21.9825, water loss = -18.0106. Each ungrouped feature is tried as the base
    ion; for every delta, the first ungrouped feature at base m/z + delta (within
    ppm), within rt_win and correlated across samples (Pearson r > corr_cut,
    p < corr_p) joins its group. The most abundant member of a group is kept; the
    others are removed and listed in the attribution table (abundances are not
    summed). The search is greedy and order dependent: "base" means "the ion the
    others were measured from", not a verified [M+H]+.

    Returns:
        (set, DataFrame, DataFrame): the ions removed, the attribution table,
        and the feature dictionary with ``pass_adduct`` and ``adduct_form``
        added (``adduct_form`` is NaN for a feature in no group).
    """
    print('Running adduct / in-source / dimer grouping')

    if adduct_list is None:
        adduct_list = DEFAULT_ADDUCTS
    form_deltas = [(name, d) for name, d in adduct_list if abs(d) > 1e-6]

    # ---- 基准离子形式:由 adduct_config.txt 的 mode 决定(pos -> M+H,neg -> M-H)----
    _mode = str(mode or '').strip().lower()
    if _mode.startswith('neg'):
        base_form = 'M-H'
    elif _mode.startswith('pos'):
        base_form = 'M+H'
    else:
        base_form = 'M+H'
        print('  Warning: no adduct_mode set; assuming positive mode (M+H)')
    # 一致性检查:mode 与离子形式表对不上就提醒(防止用错配置文件)
    _npos = sum(1 for _nm, _ in form_deltas if str(_nm).strip().endswith('+H'))
    _nneg = sum(1 for _nm, _ in form_deltas if str(_nm).strip().endswith('-H'))
    if base_form == 'M-H' and _npos > _nneg:
        print('  Warning: mode=neg, but the ion-form list looks positive (%d names end in +H); check the adduct list' % _npos)
    if base_form == 'M+H' and _nneg > _npos:
        print('  Warning: mode=pos, but the ion-form list looks negative (%d names end in -H); check the adduct list' % _nneg)
    print('  base ion form: %s   (mode=%s, %d ion forms)' % (base_form, _mode or 'unset', len(form_deltas)))

    mz_all = pd.to_numeric(pd.Series(table.index.get_level_values(1)), errors='coerce').to_numpy()
    rt_all = pd.to_numeric(pd.Series(table.index.get_level_values(2)), errors='coerce').to_numpy()
    ids = table.index.get_level_values(0).to_numpy()
    data_cols = list(table.columns)
    samp_cols_for_corr = [c for c in data_cols if ('BLANK' not in str(c[0]).upper()) and (str(c[0]).upper()!='QC')]
    INT_all  = table[data_cols].apply(pd.to_numeric, errors='coerce').fillna(0.0).to_numpy(dtype=np.float32)
    CORR_mat = table[samp_cols_for_corr].apply(pd.to_numeric, errors='coerce').fillna(0.0).to_numpy(dtype=np.float32)
    row_of = {ids[k]: k for k in range(len(ids))}

    def detmean(k):
        v = CORR_mat[k]; nz = v[v>0]
        return float(nz.mean()) if nz.size else 0.0
    detmean_all = np.array([detmean(k) for k in range(len(ids))])

    def corr_ok(ka, kb):
        a, b = CORR_mat[ka], CORR_mat[kb]
        mask = (a>0)|(b>0)
        if mask.sum() < 4: return True
        try: r, pv = stats.pearsonr(a[mask], b[mask])
        except Exception: return True
        if not np.isfinite(r): return True
        return (r > corr_cut) and (pv < corr_p)

    order = np.argsort(mz_all)
    mzs_sorted = mz_all[order]
    assigned = {}
    groups = {}
    for i in range(len(ids)):
        cid = ids[i]
        if cid in assigned: continue
        m0, r0 = mz_all[i], rt_all[i]
        if not np.isfinite(m0): continue
        members = [(cid, base_form)]
        for name, delta in form_deltas:
            target_mz = m0 + delta
            lo = np.searchsorted(mzs_sorted, target_mz*(1-ppm/1e6)-0.001)
            hi = np.searchsorted(mzs_sorted, target_mz*(1+ppm/1e6)+0.001)
            for oi in range(lo, hi):
                j = order[oi]; jid = ids[j]
                if jid == cid or jid in assigned: continue
                if abs(mz_all[j]-target_mz)/target_mz*1e6 > ppm: continue
                if abs(rt_all[j]-r0) > rt_win: continue
                if corr_ok(i, j):
                    members.append((jid, name)); assigned[jid] = (cid, name); break
        if len(members) > 1:
            groups[cid] = members; assigned[cid] = (cid, base_form)

    removed_ids = set()
    attribution_rows = []
    header_cols = ['Compound','m/z','Retention time (min)','adduct_form','is_main'] + [str(c[2]) for c in data_cols]
    form_map = {}
    for base, members in groups.items():
        best = max(members, key=lambda x: detmean_all[row_of[x[0]]])
        main_id = best[0]
        mem_forms = dict(members)
        for mid, form in members:
            form_map[mid] = form
            if mid != main_id: removed_ids.add(mid)
        def make_row(pid, form, is_main):
            k = row_of[pid]
            return [pid, round(mz_all[k],4), round(rt_all[k],4), form, ('main' if is_main else ''), *list(INT_all[k])]
        attribution_rows.append(make_row(main_id, mem_forms[main_id], True))
        for mid, form in members:
            if mid != main_id:
                attribution_rows.append(make_row(mid, form, False))
        attribution_rows.append([None]*len(header_cols))

    attribution = pd.DataFrame(attribution_rows, columns=header_cols)

    iondict = with_pass(iondict, 'pass_adduct', removed_ids)
    iondict['adduct_form'] = iondict.index.map(lambda x: form_map.get(x, np.nan))

    print('  adduct grouping: %d groups, %d redundant ions moved to attribution table' % (len(groups), len(removed_ids)))
    return removed_ids, attribution, iondict


# -----Mass defect filter-----
def md_plausible(mz, hi_slope, hi_int, lo_slope, lo_int):
    """
    判断 m/z 是否可能是单电荷 CHNOPS 小分子离子。

    允许区间(按质量线性变化的质量亏损上下界):
        上界 hi(m) = hi_slope*m + hi_int   (饱和烃 / 脂类, H 最多)
        下界 lo(m) = lo_slope*m + lo_int   (高度磷酸化/硫酸化, 杂原子最多)
    质量亏损 = m/z - 名义质量, 名义质量未知。只要存在某个整数 N 使
    lo <= m/z - N <= hi 即视为可能。这样不会出现 floor/round 带来的"翻转"
    问题(脂类亏损 >0.5、高分子量 >1 时依然正确)。
    注意: 区间宽度在 m/z ~650 以上超过 1 Da, 此时所有 m/z 都会通过 ——
    这是物理事实, 不是 bug: 质量亏损只能剔除低质量端的不可能离子。

    English summary: True if the m/z could be a singly charged CHNOPS ion, i.e. some
    integer nominal mass puts its mass defect inside a band whose edges are linear in
    mass. Above m/z ~690 the band is wider than 1 Da, so everything passes.
    """
    mz = np.asarray(mz, dtype=float)
    hi = hi_slope * mz + hi_int
    lo = lo_slope * mz + lo_int
    return np.ceil(mz - hi) <= np.floor(mz - lo)


def mass_defect_filter(table, iondict, hi_slope, hi_int, lo_slope, lo_int, drop_early=True):
    """
    质量亏损过滤:剔除 m/z 在化学上不可能对应单电荷 CHNOPS 分子的离子
    (噪声、盐簇、背景离子、未识别的多电荷离子等)。

    结果:
      - 返回的 ionfilter (massdefect)
      - iondict 新增 'mass_defect'(m/z - round(m/z))与 'pass_mdfil'
        (apply_filters 会自动应用所有 pass_* 列)
    若 drop_early=True, 还会把不通过的离子直接从峰表删除,
    避免它们参与后续 decon(在源碎片聚类会把最高 m/z 当母离子, 一个不可能的
    高 m/z 噪声可能把真实离子误判为它的碎片)和 relational_filter。
    因此请在 relational_filter / deconvolve 之前调用。

    上界 hi_slope*m + hi_int, 下界 lo_slope*m + lo_int; 默认值与卤素下界见
    AnalysisSettings (md_*)。默认值按 [M+H]+ 估计, ±0.03 的截距余量覆盖
    [M+Na]+、[M+NH4]+、[M-H]- 等常见加合物的偏移。若有 HMDB/RefMet 拟合的
    包络线, 直接替换这四个数即可。

    English summary: beta mass defect filter, opt in with mdfil = True.
    Flags ions that fail md_plausible (pass_mdfil in iondict) and, with drop_early,
    deletes them from the peak table so they take no part in decon or the
    relational filter. Run it before those.

    Returns:
        (ionfilter, DataFrame, DataFrame): the failing ions, the feature
        dictionary with 'mass_defect' and 'pass_mdfil' added, and the peak
        table.
    """
    print('Running mass defect filter')

    idx = feature_frame(table)[['Compound', 'm/z']].copy()
    idx['m/z'] = pd.to_numeric(idx['m/z'], errors='coerce')

    ok = md_plausible(idx['m/z'].to_numpy(), hi_slope, hi_int, lo_slope, lo_int)
    ok = ok & idx['m/z'].notna().to_numpy()
    fail_ids = idx.loc[~ok, 'Compound'].tolist()
    fail_str = set(str(x) for x in fail_ids)

    found = ionfilter({'hi_slope': hi_slope, 'hi_int': hi_int, 'lo_slope': lo_slope, 'lo_int': lo_int},
                      fail_ids)

    # iondict: 写质量亏损和 pass 列(用字符串匹配 ID, 避免 int/str 类型不一致)
    md_map = dict(zip(idx['Compound'].astype(str), idx['m/z'] - np.round(idx['m/z'])))
    iondict = iondict.copy()
    key = iondict.index.astype(str)
    iondict['mass_defect'] = [md_map.get(k, np.nan) for k in key]
    iondict['pass_mdfil'] = ~key.isin(fail_str)

    if drop_early and fail_ids:
        table = tidy(table[~table.index.get_level_values(0).astype(str).isin(fail_str)])

    print('  mass defect filter: %d / %d ions failed' % (len(fail_ids), len(idx)))
    return found, iondict, table


def merge_ions(table, merges):
    """
    Merges source to target ion abundances for mispicked peak filtering.

    Parameters:
        table (DataFrame): the peak table.
        merges (dict): ``ionmerge`` objects by target ion (the relational
            filter's ``merge``).

    Returns:
        DataFrame: the peak table with each target's abundances increased by
        its sources' and the sources removed.
    """
    features = feature_frame(table).set_index('Compound')

    # Initialize variables
    merge_dict = {}
    source_list = []
    drop_list = []

    # Loop through each target ion and its associated sources
    for target in merges:
        target_index = (target, features.loc[target, 'm/z'], features.loc[target, 'Retention time (min)'])
        source_list = []
        for source in merges[target].sources:
            source_list.append((source, features.loc[source, 'm/z'], features.loc[source, 'Retention time (min)']))
        drop_list += source_list
        merge_dict[target_index] = source_list

    # Merge the ions in the data frame
    msdata_merged = table.copy()
    for target in merge_dict:
        for source in merge_dict[target]:
            msdata_merged.loc[target] += msdata_merged.loc[source]

    # Drop the source ions
    return tidy(msdata_merged.drop(drop_list, axis=0))


def apply_filters(table, iondict):
    """
    The rows of ``table`` that passed every filter.

    改进版:以 iondict 的 pass_* 列为唯一依据删除,确保 filtered 表与 iondict 完全同步。
    (原版用 ion_filters 字典,在多过滤器/多轮运行时易与 iondict 的 pass 列不同步,
     导致 filtered 里残留应删除的峰。)
    只有所有 pass_* 列都为 True 的特征才保留。

    English summary: a feature is kept only if every pass_* column in iondict is True,
    so the filtered table and iondict cannot disagree.
    """
    passcols = [c for c in iondict.columns if str(c).startswith('pass')]
    # 全部 pass 为 True 的 Compound 才保留
    keep_mask = pd.Series(True, index=iondict.index)
    for _c in passcols:
        keep_mask = keep_mask & (iondict[_c].astype(str).str.strip().str.upper() == 'TRUE')
    keep_ids = set(iondict.index[keep_mask].astype(str))
    return tidy(table[table.index.get_level_values(0).astype(str).isin(keep_ids)])


# --------------------------------------------------------------------------- #
# The file-based stage functions of earlier releases
#
# Each takes the analysis parameters, reads its input from the run's output
# directory (<name>_formatted.csv, iondict.csv, ...), runs the function above
# and writes its results back the way it always has. MSFaST no longer calls
# them; they are kept for code written against them.
# --------------------------------------------------------------------------- #

def _formatted_path(analysis_params):
    return analysis_params.outputdir / (analysis_params.filename.stem + '_formatted.csv')


def read_table(path):
    """A peak table file (three header rows) as a ``table``."""
    return pd.read_csv(path, sep=',', header=[0, 1, 2], index_col=[0, 1, 2])


def _read_iondict(analysis_params):
    return pd.read_csv(analysis_params.outputdir / 'iondict.csv', sep=',', header=[0], index_col=0)


def _write_iondict(iondict, analysis_params):
    iondict.to_csv(analysis_params.outputdir / 'iondict.csv', header=True, index=True)


def decon(analysis_params, ionfilters):
    """File-based ``deconvolve``; also writes the fragments to <name>.msp."""
    path = _formatted_path(analysis_params)
    found, iondict, table = deconvolve(read_table(path), _read_iondict(analysis_params),
                                       analysis_params.deconthresh)
    msdata = pd.read_csv(path, sep=',', header=[0, 1, 2], index_col=[0])
    msdata.loc[table.index.get_level_values(0).tolist()].to_csv(path, header=True, index=True)
    ionfilters['insource'] = found
    _write_iondict(iondict, analysis_params)

    # Convert ion filters to MSP format passes and prints errors
    try:
        mspwriter.convert_to_msp(ionfilters['insource'], analysis_params)
    except Exception:
        print('Error in MSP writer')
        pass

    return ionfilters


def parsionlists(analysis_params):
    """File-based ``group_ion_lists``, from <name>_groupaverages.csv."""
    averages = pd.read_csv(analysis_params.outputdir / (analysis_params.filename.stem + '_groupaverages.csv'),
                           sep=',', header=[0], index_col=[0, 1, 2, 3])
    return group_ion_lists(averages, analysis_params.blankfilthresh)


def cvfilter(analysis_params, ionfilterlist, threshold):
    """File-based ``cv_filter``."""
    s = AnalysisSettings.from_params(analysis_params, check=False)
    found, iondict = cv_filter(read_table(_formatted_path(analysis_params)), _read_iondict(analysis_params),
                               threshold, analysis_params.cvparam, s.cvgate, s.cvgate_frac)
    found.params = analysis_params.cvthresh
    ionfilterlist['cv'] = found
    _write_iondict(iondict, analysis_params)
    return ionfilterlist


def relationalfilter(analysis_params, ionfilterlist):
    """File-based ``relational_filter``, or with relfil_mode = 'beta'
    ``relational_filter_beta``."""
    if getattr(analysis_params, 'relfil_mode', 'legacy') == 'beta':
        return relationalfilter_beta(analysis_params, ionfilterlist)
    found, iondict = relational_filter(
        read_table(_formatted_path(analysis_params)), _read_iondict(analysis_params),
        analysis_params.ringingwin, analysis_params.maxisowin, analysis_params.RTwin,
        analysis_params.dimerpeakwin)
    ionfilterlist['relfil'] = found
    _write_iondict(iondict, analysis_params)
    return ionfilterlist


def relationalfilter_beta(analysis_params, ionfilterlist):
    """File-based ``relational_filter_beta``."""
    s = AnalysisSettings.from_params(analysis_params, check=False)
    found, iondict = relational_filter_beta(
        read_table(_formatted_path(analysis_params)), _read_iondict(analysis_params),
        analysis_params.RTwin, s.iso_ppm, s.iso_max_n, s.iso_ratio_max, s.ring_ratio_max,
        s.ring_ppm, s.dimer_tol, s.corr_cut, s.corr_p)
    ionfilterlist['relfil'] = found
    _write_iondict(iondict, analysis_params)
    return ionfilterlist


def adductgroup(analysis_params, adduct_list=None):
    """File-based ``adduct_group``: writes adduct_attribution.csv and returns
    the set of ions removed."""
    s = AnalysisSettings.from_params(analysis_params, check=False)
    rt_win = getattr(analysis_params, 'adduct_rt_win', getattr(analysis_params, 'RTwin', 0.033))
    removed, attribution, iondict = adduct_group(
        read_table(_formatted_path(analysis_params)), _read_iondict(analysis_params), adduct_list,
        s.adduct_ppm, rt_win, s.corr_cut, s.corr_p, s.adduct_mode)
    attribution.to_csv(analysis_params.outputdir / 'adduct_attribution.csv', index=False)
    _write_iondict(iondict, analysis_params)
    return removed


def mdfilter(analysis_params, ionfilterlist):
    """File-based ``mass_defect_filter``."""
    s = AnalysisSettings.from_params(analysis_params, check=False)
    path = _formatted_path(analysis_params)
    found, iondict, _ = mass_defect_filter(read_table(path), _read_iondict(analysis_params),
                                           *s.mass_defect_band(), drop_early=s.md_drop_early)
    ionfilterlist['massdefect'] = found
    _write_iondict(iondict, analysis_params)
    if s.md_drop_early and found.ions:
        failed = {str(x) for x in found.ions}
        msdata = pd.read_csv(path, sep=',', header=[0, 1, 2], index_col=[0])
        msdata[~msdata.index.astype(str).isin(failed)].to_csv(path, header=True, index=True)
    return ionfilterlist


def mergeions(analysis_params, ion_filters):
    """File-based ``merge_ions``: writes <name>_merged.csv and rewrites
    <name>_formatted.csv from it."""
    path = _formatted_path(analysis_params)
    merged_path = analysis_params.outputdir / (analysis_params.filename.stem + '_merged.csv')
    merge_ions(read_table(path), ion_filters['relfil'].merge).to_csv(merged_path, header=True, index=True)

    # Format the merged data frame and save it
    msdata_merged = pd.read_csv(merged_path, sep=',', header=None, index_col=None, low_memory=False)
    # Columns 0-2 (row 2 currently blank/NaN here) get inferred as float64
    # since every other row in them is numeric -- widen to object first so
    # assigning the text header labels below doesn't try to losslessly cast
    # a string into a float64 column. Newer pandas raises on that (it used
    # to silently upcast with just a FutureWarning).
    msdata_merged[msdata_merged.columns[0:3]] = msdata_merged[msdata_merged.columns[0:3]].astype(object)
    msdata_merged.iloc[2, 0:3] = ['Compound', 'm/z', 'Retention time (min)']
    msdata_merged.to_csv(path, header=False, index=False)


def applyfilters(analysis_params, ion_filters):
    """File-based ``apply_filters``: writes <name>_filtered.csv, the rows of
    <name>_formatted.csv that passed every filter, as they are in that file."""
    path = _formatted_path(analysis_params)
    ms_data_out_filtered = pd.read_csv(path, sep=',', header=None, index_col=None, low_memory=False)
    kept = apply_filters(read_table(path), _read_iondict(analysis_params))
    keep_ids = set(kept.index.get_level_values(0).astype(str))

    # formatted 前3行是表头(组/样品/列名),数据从第4行;第一列是 Compound
    header = ms_data_out_filtered.iloc[:3]
    body = ms_data_out_filtered.iloc[3:]
    body_keep = body[body.iloc[:, 0].astype(str).isin(keep_ids)]
    out = pd.concat([header, body_keep], ignore_index=True)
    out.to_csv(analysis_params.outputdir / (analysis_params.filename.stem + '_filtered.csv'),
               index=False, header=False)
