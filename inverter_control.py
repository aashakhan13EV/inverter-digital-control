"""Digital dual-loop voltage control of a 10 kVA three-phase inverter with an LC filter.

Software-in-the-loop test: a continuous plant (averaged inverter, LC filter, resistive load)
is integrated with small steps while the controller runs at a fixed sample rate, as it would
on a microcontroller. The controller sees quantised, range-limited ADC readings and its output
is applied a whole number of samples late. A load step from no load to rated load is checked
against acceptance limits. Three-phase quantities are complex space vectors (amplitude = phase peak).
"""
from dataclasses import dataclass
import numpy as np


@dataclass
class Plant:
    l: float = 2e-3            # H
    rl: float = 0.1            # ohm
    c: float = 20e-6           # F
    vdc: float = 750.0
    f0: float = 50.0
    v_peak: float = 230 * np.sqrt(2)
    s_rated: float = 10_000.0

    @property
    def r_load(self):
        return 3 * 230.0 ** 2 / self.s_rated


@dataclass
class Controller:
    fs: float = 10_000.0
    bw_current: float = 800.0  # Hz
    bw_voltage: float = 300.0  # Hz
    bits: int = 10             # ADC resolution, 0 = ideal
    v_range: float = 500.0     # ADC full scale, +/-
    i_range: float = 50.0
    delay: int = 1             # computation delay in samples


def adc(z, full_scale, bits):
    """Quantise and clip both axes of a space vector."""
    if bits == 0:
        return z
    lsb = 2 * full_scale / 2 ** bits
    q = lambda a: np.clip(np.round(a / lsb) * lsb, -full_scale, full_scale)
    return complex(q(z.real), q(z.imag))


def simulate(pl, ct, t_end=0.16, t_step=0.08, substeps=20):
    """Return time, output-voltage amplitude and load current amplitude at each sample."""
    ts = 1 / ct.fs
    w0 = 2 * np.pi * pl.f0
    kp_i = 2 * np.pi * ct.bw_current * pl.l
    kp_v = 2 * np.pi * ct.bw_voltage * pl.c
    ki_v = kp_v * 2 * np.pi * ct.bw_voltage / 5
    i_max = 1.5 * 2 * pl.s_rated / (3 * pl.v_peak)
    u_max = pl.vdc / np.sqrt(3)
    h = ts / substeps
    i = v = integ = 0j
    queue = [0j] * ct.delay
    n = int(round(t_end * ct.fs))
    out = np.zeros((n, 3))
    for k in range(n):
        t = k * ts
        g = 1 / pl.r_load if t >= t_step else 0.0
        rot = np.exp(1j * w0 * t)
        # --- controller, in the rotating dq frame ---
        im = adc(i, ct.i_range, ct.bits) / rot
        vm = adc(v, ct.v_range, ct.bits) / rot
        io = adc(g * v, ct.i_range, ct.bits) / rot
        ref = pl.v_peak * min(1.0, t / 0.02)                     # soft start
        err = ref - vm
        i_ref = kp_v * err + integ + io + 1j * w0 * pl.c * vm
        if abs(i_ref) > i_max:
            i_ref *= i_max / abs(i_ref)                          # limit, integrator held
        else:
            integ += ki_v * ts * err
        u = kp_i * (i_ref - im) + vm + 1j * w0 * pl.l * im
        u *= np.exp(1j * w0 * ts * (ct.delay + 0.5))             # compensate rotation during delay
        if abs(u) > u_max:
            u *= u_max / abs(u)
        queue.append(u * rot)
        u_applied = queue.pop(0)
        # --- plant, semi-implicit Euler ---
        for _ in range(substeps):
            i += h * (u_applied - v - pl.rl * i) / pl.l
            v = (v + h * i / pl.c) / (1 + h * g / pl.c)
        out[k] = t + ts, abs(v), abs(g * v)
        if abs(v) > 5 * pl.v_peak:
            return out[:k + 1]
    return out


def assess(out, pl, t_step=0.08, dip_limit=20.0, settle_limit_ms=10.0, ripple_limit=1.0):
    """Dip and settling after the load step, worst steady ripple, and pass/fail."""
    t, v = out[:, 0], 100 * out[:, 1] / pl.v_peak
    after = t > t_step
    dip = 100 - v[after].min()
    outside = np.nonzero(after & (np.abs(v - 100) > 2))[0]
    settle = (t[outside[-1]] - t_step) * 1000 if outside.size else 0.0
    # Worst ripple over the last 20 ms before the step (no load) and the last 20 ms with load;
    # no load is the least damped condition, so checking only the loaded case can hide oscillation.
    ripple = max(np.ptp(v[(t > t_step - 0.02) & (t <= t_step)]), np.ptp(v[t > t[-1] - 0.02])) / 2
    ok = dip < dip_limit and settle < settle_limit_ms and ripple < ripple_limit
    return dip, settle, ripple, ok


if __name__ == "__main__":
    import os
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs("figures", exist_ok=True)
    small, mid, large = Plant(c=20e-6), Plant(c=60e-6), Plant(c=80e-6)
    slow = dict(delay=2, bw_current=400)
    cases = {"20 uF, 10-bit, 1-sample delay": (small, Controller()),
             "60 uF, 10-bit, 1-sample delay": (mid, Controller()),
             "60 uF, 8-bit, 1-sample delay": (mid, Controller(bits=8)),
             "60 uF, 10-bit, 2-sample delay": (mid, Controller(delay=2)),
             "60 uF, 2-sample delay, retuned": (mid, Controller(**slow)),
             "80 uF, 2-sample delay, retuned": (large, Controller(**slow))}
    fig, ax = plt.subplots(figsize=(8, 4.2))
    print("limits: dip < 20 %, settling to 2 % < 10 ms, ripple < 1 %")
    for name, (pl, ct) in cases.items():
        out = simulate(pl, ct)
        dip, settle, ripple, ok = assess(out, pl)
        print(f"{name:31s}: dip {dip:5.1f} %, settling {settle:5.1f} ms, "
              f"ripple {ripple:5.2f} %  {'PASS' if ok else 'FAIL'}")
        ax.plot(out[:, 0] * 1000, 100 * out[:, 1] / pl.v_peak, lw=1.2, label=name)
    ax.set(xlim=(76, 100), ylim=(60, 140), xlabel="time (ms)", ylabel="output voltage amplitude (%)",
           title="Load step from no load to 10 kW at 80 ms")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/load_step.png", dpi=130)
