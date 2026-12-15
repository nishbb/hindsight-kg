import pytest

from kggc.agent.spend import SpendCapReached, SpendLedger


def test_cap_blocks_before_sending_and_survives_restart(tmp_path):
    p = tmp_path / "l.json"
    led = SpendLedger(p, cap=1.0, price_in=1.0, price_out=1.0)
    a = led.reserve(prompt_chars=1_000_000, max_tokens=100_000)  # 0.6 reserved
    with pytest.raises(SpendCapReached):
        led.reserve(1_000_000, 100_000)
    led.settle(a, 100_000, 0)
    assert led.spent == pytest.approx(0.1)
    b = led.reserve(1_000_000, 0)
    led.release(b, billed_unknown=True)  # timeout: charged in full
    assert led.spent == pytest.approx(0.6)
    led.reserve(400_000, 0)  # crash while 0.2 is reserved
    led._proc.close()
    again = SpendLedger(p, cap=1.0, price_in=1.0, price_out=1.0)
    assert again.spent == pytest.approx(0.8)
    with pytest.raises(SpendCapReached):
        again.reserve(1_000_000, 0)
