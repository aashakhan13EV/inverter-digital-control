# Digital control of a 10 kVA inverter: software-in-the-loop test

Tests a digital voltage controller for a three-phase inverter with an LC filter before it goes onto hardware. The plant is simulated with small time steps while the controller runs at 10 kHz with the limits of a real microcontroller: quantised ADC readings and computation delay.

## Controller
- Inner current loop (proportional) and outer voltage loop (PI) in the rotating dq frame.
- Load-current feedforward, cross-coupling compensation and compensation of the rotation during the delay.
- Current and voltage limits; the integrator is held while the current is limited.

## Result of the demo (step from no load to 10 kW)
Example acceptance limits: dip below 20 %, settling to 2 % within 10 ms, ripple below 1 %.

| Filter capacitor | ADC | Delay | Tuning | Dip | Settling | Ripple | Result |
|---|---|---|---|---|---|---|---|
| 20 uF | 10-bit | 1 sample | base | 35.4 % | 6.7 ms | 0.17 % | fail |
| 60 uF | 10-bit | 1 sample | base | 18.5 % | 3.8 ms | 0.09 % | **pass** |
| 60 uF | 8-bit | 1 sample | base | 18.4 % | 4.0 ms | 0.40 % | **pass** |
| 60 uF | 10-bit | 2 samples | base | 32.1 % | 8.9 ms | 11.88 % | fail |
| 60 uF | 10-bit | 2 samples | slower | 22.7 % | 5.5 ms | 0.09 % | fail |
| 80 uF | 10-bit | 2 samples | slower | 19.1 % | 4.5 ms | 0.05 % | **pass** |

- The filter capacitor largely sets the voltage dip, because it carries the load until the controller reacts.
- One more sample of delay makes the same tuning oscillate. A slower current loop restores damping, but then needs a larger capacitor.
- The oscillation is worst at no load, the least damped condition. A test that only checks ripple under load would miss it.

![Load step](figures/load_step.png)

## Run
```
pip install -r requirements.txt
python inverter_control.py
```
Change the hardware in `Plant` and the controller in `Controller`. The inverter is an averaged model, so switching ripple and dead time are not included. All values are illustrative.
