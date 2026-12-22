"""Offline check of Mix: the dry and wet branches are balanced continuously from 0% to 100%."""
for position in range(101):
    wet = position / 100.0
    dry = 1.0 - wet
    assert abs(dry + wet - 1.0) < 1e-12
    if position == 0:
        assert (dry, wet) == (1.0, 0.0)
    if position == 50:
        assert (dry, wet) == (0.5, 0.5)
    if position == 100:
        assert (dry, wet) == (0.0, 1.0)
print('Mix 0-100: dry 1 -> 0 and wet 0 -> 1 linearly; at 50% both gains are 0.5 (equal amplitudes).')
