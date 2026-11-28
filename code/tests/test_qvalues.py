"""runttest's Benjamini-Hochberg q-values, on a small table: right for the
features with a p-value, and missing for a feature without one."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import stats

GROUPS = ('A', 'B')
# Compound -> (mean, sd, n) per group; f_none is not measured in group B.
FEATURES = {
    'f1': ((100.0, 5.0, 3), (50.0, 5.0, 3)),
    'f2': ((100.0, 10.0, 3), (90.0, 10.0, 3)),
    'f3': ((100.0, 20.0, 3), (99.0, 20.0, 3)),
    'f4': ((100.0, 3.0, 3), (80.0, 3.0, 3)),
    'f_none': ((100.0, 5.0, 3), (np.nan, np.nan, np.nan)),
}


def write_inputs(out):
    index = pd.MultiIndex.from_tuples(
        [(c, 100.0 + i, 1.0) for i, c in enumerate(FEATURES)],
        names=['Compound', 'm/z', 'Retention time (min)'])
    columns, values = [], []
    for kind, slot in (('average', 0), ('combASD', 1), ('neff', 2)):
        for g, group in enumerate(GROUPS):
            columns.append((kind, group))
            values.append([FEATURES[c][g][slot] for c in FEATURES])
    summary = pd.DataFrame(np.array(values).T, index=index,
                           columns=pd.MultiIndex.from_tuples(columns))
    summary.to_csv(out / 'x_summarydata.csv')
    pd.DataFrame({'m/z': [100.0 + i for i in range(len(FEATURES))]},
                 index=pd.Index(list(FEATURES), name='Compound')).to_csv(out / 'iondict.csv')
    rows = [['', '', ''], ['', '', ''], ['Compound', 'm/z', 'Retention time (min)']]
    rows += [[c, 100.0 + i, 1.0] for i, c in enumerate(FEATURES)]
    pd.DataFrame(rows).to_csv(out / 'x_filtered.csv', header=False, index=False)


def test_a_feature_without_a_p_value_gets_no_q_value(tmp_path):
    write_inputs(tmp_path)
    params = SimpleNamespace(outputdir=tmp_path, filename=Path('x.csv'), querylist=['all'])
    stats.runttest(params, list(GROUPS), {'all': SimpleNamespace(ionlist=list(FEATURES))})

    iondict = pd.read_csv(tmp_path / 'iondict.csv', index_col=0)
    assert np.isnan(iondict.loc['f_none', '-logp'])
    # It used to be given the smallest q-value of the others.
    assert np.isnan(iondict.loc['f_none', '-logq'])

    tested = iondict.drop('f_none')
    p = 10 ** -tested['-logp'].to_numpy()
    order = np.argsort(p)
    m = len(p)
    expected = np.minimum.accumulate((p[order] * m / np.arange(1, m + 1))[::-1])[::-1]
    q = np.empty(m)
    q[order] = expected
    np.testing.assert_allclose(10 ** -tested['-logq'].to_numpy(), q, rtol=1e-9)
