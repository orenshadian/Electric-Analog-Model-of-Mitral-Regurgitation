"""Electric analog model of the circulation with mitral regurgitation (MR).

Volume V [mL] = charge | Flow Q [mL/s] = current | Pressure P [mmHg] = voltage
The ONLY thing that differs between the four cases is EROA (leak size).
Python version of mr_model.m. Needs: pip install numpy matplotlib
"""
from math import sqrt

import matplotlib.pyplot as plt
import numpy as np

# %% 1. Cases
case_names = ["Normal", "Mild MR", "Moderate MR", "Severe MR"]
EROA = [0, 0.10, 0.25, 0.40]            # effective leak area [cm^2]

# %% 2. Time
HR = 75                                 # heart rate [beats/min]
T = 60 / HR                             # duration of one beat [s]
dt = 5e-4                               # time step [s]
N = round(T / dt)                       # time steps per beat
n_beats = 60                            # enough beats to reach steady state
t = np.arange(N) * dt                   # time within one beat [s]

# %% 3. Parameters   (R in mmHg*s/mL, C in mL/mmHg, E in mmHg/mL)
# Ventricles: P = E(t)*(V - V0)
V0 = 15                                 # volume at zero pressure [mL]
Emax_LV, Ed_LV = 2.5, 0.055             # left : peak / relaxed stiffness
Emax_RV, Ed_RV = 0.70, 0.035            # right: peak / relaxed stiffness

# Atria: ordinary capacitors, P = V/C  (V = volume above the unstretched size)
C_LA, C_RA = 4, 8

# Valves: ideal diode in series with a small resistor
R_mitral = R_aortic = R_tricuspid = R_pulmonic = 0.01

# Body
Ra, Ca = 0.05, 1.5                      # arteries
Rp = 1.0                                # peripheral (small vessel) resistance
Cv, Rv = 100, 0.02                      # veins

# Lungs
C_PA, R_lung = 4, 0.08                  # lung arteries, lung resistance
C_PV, R_PV = 10, 0.02                   # lung veins

# Leak: v = sqrt(2*dP/rho).  k gives v in cm/s when dP is in mmHg
rho = 1060                              # blood density [kg/m^3]
k = 100 * sqrt(2 * 133.322 / rho)       # about 50, i.e. the clinical dP = 4*v^2

# %% 4. Heart stiffness E(t): smooth rise, then faster relaxation
Tpeak, Trel = 0.30, 0.15                # time of peak stiffness, relaxation time [s]
a = np.zeros(N)                         # activation: 0 = relaxed, 1 = fully contracted
rise = t < Tpeak
fall = (t >= Tpeak) & (t < Tpeak + Trel)
a[rise] = 0.5 * (1 - np.cos(np.pi * t[rise] / Tpeak))
a[fall] = 0.5 * (1 + np.cos(np.pi * (t[fall] - Tpeak) / Trel))
E_LV = (Ed_LV + (Emax_LV - Ed_LV) * a).tolist()   # plain lists are faster in loops
E_RV = (Ed_RV + (Emax_RV - Ed_RV) * a).tolist()

# %% 5. Simulation
nC = len(EROA)
P_LV, P_LA, P_ao, V_LV, Q_mitral, Q_MR, Q_aortic, P_PV = (
    np.zeros((nC, N)) for _ in range(8))          # waveforms of the last beat
vol_error, beat_change = np.zeros(nC), np.zeros(nC)

for c in range(nC):
    # Same starting volumes [mL] in every case, so same total blood volume
    Vlv, Vla, Va, Vv, Vra, Vrv, Vpa, Vpv = 125, 32, 140, 650, 32, 125, 60, 85
    V_total = Vlv + Vla + Va + Vv + Vra + Vrv + Vpa + Vpv

    for beat in range(n_beats):
        Vlv_start = Vlv
        for n in range(N):
            # (a) Pressures from volumes
            Plv = E_LV[n] * (Vlv - V0)
            Prv = E_RV[n] * (Vrv - V0)
            Pla, Pra = Vla / C_LA, Vra / C_RA
            Pa, Pv = Va / Ca, Vv / Cv
            Ppa, Ppv = Vpa / C_PA, Vpv / C_PV

            # (b) Flows from pressures; max(0, ...) is the diode
            Qmi = max(0, (Pla - Plv) / R_mitral)          # LA -> LV
            Qlv = max(0, (Plv - Pa) / (R_aortic + Ra))    # LV -> arteries
            Qp = (Pa - Pv) / Rp                           # arteries -> veins
            Qv = (Pv - Pra) / Rv                          # veins -> RA
            Qtr = max(0, (Pra - Prv) / R_tricuspid)       # RA -> RV
            Qrv = max(0, (Prv - Ppa) / R_pulmonic)        # RV -> lung arteries
            Qlu = (Ppa - Ppv) / R_lung                    # lung arteries -> lung veins
            Qpv = (Ppv - Pla) / R_PV                      # lung veins -> LA
            Qmr = EROA[c] * k * sqrt(max(0, Plv - Pla))   # LEAK: LV -> LA

            # (c) Save the last beat
            if beat == n_beats - 1:
                P_LV[c, n], P_LA[c, n], P_ao[c, n] = Plv, Pla, Pa + Ra * Qlv
                V_LV[c, n], P_PV[c, n] = Vlv, Ppv
                Q_mitral[c, n], Q_MR[c, n], Q_aortic[c, n] = Qmi, Qmr, Qlv

            # (d) New volume = old volume + (flow in - flow out)*dt   (KCL)
            Vla += (Qpv + Qmr - Qmi) * dt
            Vlv += (Qmi - Qmr - Qlv) * dt
            Va += (Qlv - Qp) * dt
            Vv += (Qp - Qv) * dt
            Vra += (Qv - Qtr) * dt
            Vrv += (Qtr - Qrv) * dt
            Vpa += (Qrv - Qlu) * dt
            Vpv += (Qlu - Qpv) * dt
        beat_change[c] = abs(Vlv - Vlv_start)
    vol_error[c] = abs(Vlv + Vla + Va + Vv + Vra + Vrv + Vpa + Vpv - V_total)

# %% 6. Results table
EDV = V_LV.max(axis=1)                  # fullest LV volume [mL]
ESV = V_LV.min(axis=1)                  # emptiest LV volume [mL]
EF = 100 * (EDV - ESV) / EDV            # ejection fraction [%]
SVfwd = Q_aortic.sum(axis=1) * dt       # forward volume per beat [mL]
RVol = Q_MR.sum(axis=1) * dt            # leaked volume per beat [mL]
CO = SVfwd * HR / 1000                  # forward cardiac output [L/min]

print(f"{'Case':<12} {'EDV':>5} {'ESV':>5} {'EF%':>5} {'SVfwd':>6} {'RVol':>6} "
      f"{'CO':>6} {'LAmean':>6} {'LApeak':>6} {'Aorta':>9}")
for c in range(nC):
    print(f"{case_names[c]:<12} {EDV[c]:5.0f} {ESV[c]:5.0f} {EF[c]:5.0f} {SVfwd[c]:6.0f} "
          f"{RVol[c]:6.0f} {CO[c]:6.1f} {P_LA[c].mean():6.1f} {P_LA[c].max():6.1f} "
          f"{P_ao[c].max():5.0f}/{P_ao[c].min():.0f}")
print(f"\nChecks: blood volume error {vol_error.max():.1e} mL, "
      f"change between last beats {beat_change.max():.1e} mL")

# %% 7. Plots
colors = ["#595959", "#338CD9", "#ED9921", "#CC2626"]

fig1, axes = plt.subplots(2, 2, figsize=(10, 7), num="Pressures")
for c, ax in enumerate(axes.flat):
    ax.plot(t, P_LV[c], "k", label="Left ventricle")
    ax.plot(t, P_ao[c], "r", label="Aorta")
    ax.plot(t, P_LA[c], "b", label="Left atrium")
    ax.set(title=case_names[c], xlabel="Time [s]", ylabel="Pressure [mmHg]",
           xlim=(0, T), ylim=(0, 140))
    ax.grid(alpha=0.3)
axes[0, 0].legend()
fig1.tight_layout()

fig2, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(10, 8),
                                              num="Effect of leak size")
for c in range(nC):
    ax1.plot(t, P_LA[c], color=colors[c], label=case_names[c])
    ax2.plot(t, Q_mitral[c] - Q_MR[c], color=colors[c])
    ax3.plot(np.append(V_LV[c], V_LV[c, 0]), np.append(P_LV[c], P_LV[c, 0]),
             color=colors[c])
ax1.set(title="Left atrial pressure", xlabel="Time [s]", ylabel="[mmHg]", xlim=(0, T))
ax1.legend()
ax2.set(title="Mitral flow (negative = leak)", xlabel="Time [s]", ylabel="[mL/s]",
        xlim=(0, T))
ax3.set(title="Left ventricular P-V loop", xlabel="Volume [mL]", ylabel="Pressure [mmHg]")
labels = ["Normal", "Mild", "Moderate", "Severe"]
ax4.bar(labels, SVfwd, label="Forward to body")
ax4.bar(labels, RVol, bottom=SVfwd, label="Leaked back")
ax4.set(title="Where each beat goes", ylabel="[mL per beat]", ylim=(0, 150))
ax4.legend(loc="upper left")
for ax in (ax1, ax2, ax3, ax4):
    ax.grid(alpha=0.3)
fig2.tight_layout()

plt.show()
