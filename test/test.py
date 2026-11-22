# SPDX-License-Identifier: Apache-2.0
# Streams 12 training proteins (on-chip Tsetlin updates enabled) then 4 held-out proteins, and checks every
# prediction and every update flag against the bit-exact software model (vectors.hex).
# MAX_STEPS=<n> limits the run (useful for the slower gate-level simulation).
import os
import cocotb
from cocotb.clock import Clock
from cocotb.triggers import ClockCycles, FallingEdge


@cocotb.test()
async def test_project(dut):
    cocotb.start_soon(Clock(dut.clk, 20, unit="ns").start())
    dut.ena.value = 1
    dut.ui_in.value = 0
    dut.uio_in.value = 0
    dut.rst_n.value = 0
    await ClockCycles(dut.clk, 5)
    dut.rst_n.value = 1
    await ClockCycles(dut.clk, 2)
    while int(dut.uo_out.value) & 0b1000:  # busy while the window is cleared after reset
        await ClockCycles(dut.clk, 1)

    words = [int(x, 16) for x in open(os.path.join(os.path.dirname(__file__), "vectors.hex")).read().split()]
    n = words[0]
    n = min(n, int(os.environ.get("MAX_STEPS", n)))
    errs = ups = 0
    for i in range(1, n + 1):
        w = words[i]
        feat, lab, lv = w & 0xFFFFFF, (w >> 24) & 3, (w >> 26) & 1
        exp_cls, exp_upd = (w >> 27) & 3, (w >> 29) & 1
        for b in range(3):
            ctl = (lv << 3) | (lab << 1) if b == 2 else 0
            await FallingEdge(dut.clk)
            dut.ui_in.value = (feat >> (8 * b)) & 0xFF
            dut.uio_in.value = ctl | 1          # strobe high
            await FallingEdge(dut.clk)
            dut.uio_in.value = ctl              # strobe low
        while True:
            await FallingEdge(dut.clk)
            uo = int(dut.uo_out.value)
            if uo & 0b100:
                break
        got_cls, got_upd = uo & 3, (uo >> 4) & 1
        if got_cls != exp_cls or got_upd != exp_upd:
            errs += 1
            if errs <= 10:
                dut._log.error(f"step {i}: got cls {got_cls} upd {got_upd}, expected cls {exp_cls} upd {exp_upd}")
        ups += got_upd
        while int(dut.uo_out.value) & 0b1000:  # busy
            await FallingEdge(dut.clk)
    dut._log.info(f"{n} residues, {ups} on-chip training updates, {errs} mismatches")
    assert errs == 0
