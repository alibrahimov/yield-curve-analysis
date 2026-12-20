import numpy as np

from yield_curve_analysis import (bond_price, yield_to_maturity, modified_duration, dv01,
                                  bootstrap_spot_rates)


def test_bond_at_par_when_coupon_equals_yield():
    assert abs(bond_price(100, 0.05, 0.05, 5) - 100) < 1e-9


def test_yield_to_maturity_recovers_input_yield():
    price = bond_price(100, 0.05, 0.06, 5)
    assert abs(yield_to_maturity(price, 100, 0.05, 5) - 0.06) < 1e-8


def test_dv01_matches_modified_duration():
    price = bond_price(100, 0.05, 0.06, 5)
    approx = modified_duration(100, 0.05, 0.06, 5) * price * 0.0001
    assert abs(dv01(100, 0.05, 0.06, 5) - approx) < 1e-4


def test_bootstrap_reprices_input_bonds():
    maturities = np.array([1, 2, 3, 4, 5])
    coupons = np.array([0.03, 0.035, 0.04, 0.045, 0.05])
    prices = np.array([99.0, 98.5, 98.2, 98.0, 97.8])
    spots = bootstrap_spot_rates(maturities, prices, coupons)
    for i, m in enumerate(maturities):
        coupon = 100 * coupons[i]
        cash_flows = [coupon] * (m - 1) + [100 + coupon]
        repriced = sum(cf / (1 + spots[t]) ** (t + 1) for t, cf in enumerate(cash_flows))
        assert abs(repriced - prices[i]) < 1e-9