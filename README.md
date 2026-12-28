# Electric Analog Model of Mitral Regurgitation

A closed-loop circuit model of the circulatory system, used to simulate how mitral regurgitation (MR) affects pressures, volumes, and flows. In MR, the mitral valve does not close completely, so blood flows backward from the left ventricle into the left atrium.

**[Read the full write-up (PDF)](Mitral%20Regurgitation%20Circuit%20Model.pdf)**

![Circuit model](mr_circuit.png)

## How it works

Fluid systems can be modeled using electrical circuits because the two are described by the same mathematical equations. Pressure corresponds to voltage, flow to current, and blood volume to charge. Friction, wall stretch, and fluid inertia correspond to resistance, capacitance, and inductance.

Here, the circulation is divided into 8 compartments. The ventricles are time-varying capacitors, the valves are diodes in series with resistors, and regurgitation is a nonlinear orifice in parallel with the mitral valve. Inertia is neglected. Conservation of blood volume gives one differential equation per compartment, and the system is solved numerically with Euler's method until it reaches a periodic steady state. Only the size of the regurgitant opening changes between cases.

The full write-up covers the derivation, equations, and assumptions.

## Results

| | Normal | Mild | Moderate | Severe |
|---|---|---|---|---|
| Ejection fraction (%) | 54 | 61 | 69 | 76 |
| Forward volume (mL/beat) | 69 | 67 | 64 | 61 |
| Regurgitant volume (mL/beat) | 0 | 16 | 39 | 58 |
| Cardiac output (L/min) | 5.2 | 5.0 | 4.8 | 4.6 |
| Mean left atrial pressure (mmHg) | 8.0 | 9.1 | 10.6 | 11.9 |

In severe MR, less blood reaches the body and pressure rises in the left atrium, yet ejection fraction increases, which makes the heart look healthier than it is.

![Results](Effect%20of%20leak%20size.png)

## Run it

**Python**

```
python mr_model.py
```

**MATLAB:** open `mr_model.m` and click Run.

Both versions give the same results: a table and two figures. The write-up also reports work per beat, regurgitant fraction, lung vein pressure, and a compliance test, which were calculated separately from the same model.

## Limitations

The model shows only the immediate mechanical effect of MR. It has no reflexes or long-term adaptation and was not validated against patient data, so the trends are more reliable than the exact values. It is not intended for clinical use.

## Author

Oren Shadian, Faculty of Engineering, Tel Aviv University

Claude was used to accelerate this project, from modeling and coding to writing.
