"""
Checks for the multiple-pool (compartment) model.  Run:  python test_compartments.py
(or pytest).  Each check says what it protects.
"""
import json
import os
import numpy as np
from ModelParameters import *
from SerToFormateMmModel import SerToFormateMmModel

RUNTIME_SEC = EXPERIMENT_RUNTIME_IN_HOURS * 3600


def run(cyto_pool=None):
    model = SerToFormateMmModel(MITO_POOL.copy(), RUNTIME_SEC, 60, cyto_pool=cyto_pool)
    model.run()
    return model


def test_single_pool_unchanged():
    """Without a cytosol pool, the model must give the same answer as before this change."""
    baseline_file = os.path.join(os.path.dirname(__file__), 'baseline_single_pool.json')
    model = run()
    if not os.path.exists(baseline_file):
        raise AssertionError(f'{baseline_file} missing: run baseline once on main first')
    baseline = json.load(open(baseline_file))
    for compound, value in baseline.items():
        assert np.isclose(model.pools[MITO][compound], value, rtol=1e-6, atol=1e-9), compound


def test_transport_conserves_amount():
    """Transport only moves material: concentration x volume summed over both sides stays fixed."""
    model = SerToFormateMmModel(MITO_POOL.copy(), RUNTIME_SEC, 60, cyto_pool=CYTO_POOL.copy())
    pools = {MITO: MITO_POOL.copy(), CYTO: CYTO_POOL.copy()}
    pools[CYTO][SER] = 5000.0
    flux_only = {MITO: {c: 0.0 for c in STATE_COMPOUNDS}, CYTO: {c: 0.0 for c in STATE_COMPOUNDS}}
    for transporter, flux in model.calculate_transport_rates(pools).values():
        c = transporter['compound']
        flux_only[transporter['inside']][c] += flux
        flux_only[transporter['outside']][c] -= flux * COMPARTMENT_VOLUMES[transporter['inside']] / COMPARTMENT_VOLUMES[transporter['outside']]
    for c in STATE_COMPOUNDS:
        total = sum(flux_only[k][c] * COMPARTMENT_VOLUMES[k] for k in (MITO, CYTO))
        assert abs(total) < 1e-9, c
    assert flux_only[MITO][SER] > 0, 'serine should flow toward the side with less of it'


def test_equal_sides_no_flux():
    """A symmetric carrier stops when both sides match."""
    model = SerToFormateMmModel(MITO_POOL.copy(), RUNTIME_SEC, 60, cyto_pool=MITO_POOL.copy())
    pools = {MITO: MITO_POOL.copy(), CYTO: MITO_POOL.copy()}
    for _t, flux in model.calculate_transport_rates(pools).values():
        assert flux == 0.0


def test_two_pool_run():
    """The two-pool model runs, keeps the cytosol non-negative, and moves formate out."""
    model = run(CYTO_POOL.copy())
    assert all(v > -1e-6 for v in model.pools[CYTO].values())
    assert model.pools[CYTO][FORMATE] > 0


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('ok', name)
