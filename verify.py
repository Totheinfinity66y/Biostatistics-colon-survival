"""Regression checks for the archived analysis, with no network dependency."""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent

def read(name):
    return pd.read_csv(root / 'results' / (name + '.csv'))

def near(actual, expected, atol=1e-5):
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=0)

raw = (root / 'data/colon.csv').read_bytes()
if hashlib.sha256(raw).hexdigest() != '6f3472a64f696e3195daa198f054180c3e4c66408f7fb8c548c6f4c7b8f898ee':
    raise ValueError('Unexpected input bytes. Check data/README.md.')
d = pd.read_csv(root / 'data/os.csv')
near([len(d), d.id.nunique(), d.status.sum(), d.nodes.isna().sum(),
      d.discrepancy.eq('conflict').sum(), d.nodes.eq(4).sum()], [929,929,452,18,12,84])
five = read('year5').set_index(['group','rx'])
near([five.loc[('All', r),'S'] for r in ['Obs','Lev','Lev+5FU']],
     [.52566853,.53537068,.63401469])
near(read('logrank').set_index('group').loc['All','p'], .002904348)
near(read('interaction').set_index('scenario').loc[['primary','stratified_baseline'],'p'],
     [.890972,.850085])
hr = read('cox').query("scenario=='primary'").set_index(['model','term'])
near([hr.loc[('main','node4'),'HR'],hr.loc[('interaction','Lev+5FU:node4'),'HR']],
     [2.647509,1.097224])
near(read('ph').query("scenario=='primary' and model=='main' and term=='node4'").p,[.016435])
s = read('sensitivity').set_index('scenario')
near(s.delta_pp,[2.101428,4.026197,6.068177,13.505691,6.338513,13.845717])
b = read('bootstrap').iloc[0]
near(b.estimate_pp,s.loc['Count >=4','delta_pp']-s.loc['Count >4','delta_pp'])
near([b.B,b.seed],[10000,20261224])
near([b.lower,b.upper],[-3.820561,18.538065],atol=.05)
near(read('absolute').query("arm=='Lev+5FU' and group=='high_minus_low'").diff_pp,
     [s.loc['Original','delta_pp']])
print('Verified input, endpoint counts, KM, log-rank, Cox, PH, threshold and bootstrap results.')
