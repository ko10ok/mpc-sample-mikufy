"""Offline check of the rounded dry/wet balance. The host gain and limiter are not under test here."""
import numpy as np

# Input amplitudes after the existing unity-headroom trim. These are illustrative, not a calibration curve.
dry, wet = .300000, .270000
for position in range(101):
    amount = position / 100.0
    gain_dry = min(1.0, max(0.0, 1.0 - 2.0 * amount))
    gain_wet = min(1.0, max(0.0, 2.0 * amount - 1.0))
    if position == 0:
        assert gain_dry == 1 and gain_wet == 0
    if position == 50:
        assert gain_dry == 0 and gain_wet == 0
    if position == 100:
        assert gain_dry == 0 and gain_wet == 1
print('Mix 0-100: dry falls 1 -> 0 from 0% to 50%; wet rises 0 -> 1 from 50% to 100%.')
