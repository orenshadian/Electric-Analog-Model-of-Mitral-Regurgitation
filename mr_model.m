%% Electric analog model of the circulation with mitral regurgitation (MR)
% Volume V [mL] = charge | Flow Q [mL/s] = current | Pressure P [mmHg] = voltage
% The ONLY thing that differs between the four cases is EROA (leak size).
clc; clear; close all;

%% 1. Cases
caseNames = {'Normal','Mild MR','Moderate MR','Severe MR'};
EROA      = [0  0.10  0.25  0.40];      % effective leak area [cm^2]

%% 2. Time
HR     = 75;                            % heart rate [beats/min]
T      = 60/HR;                         % duration of one beat [s]
dt     = 5e-4;                          % time step [s]
N      = round(T/dt);                   % time steps per beat
nBeats = 60;                            % enough beats to reach steady state
t      = (0:N-1)*dt;                    % time within one beat [s]

%% 3. Parameters   (R in mmHg*s/mL, C in mL/mmHg, E in mmHg/mL)
% Ventricles: P = E(t)*(V - V0)
V0      = 15;                           % volume at zero pressure [mL]
Emax_LV = 2.5;   Ed_LV = 0.055;         % left : peak / relaxed stiffness
Emax_RV = 0.70;  Ed_RV = 0.035;         % right: peak / relaxed stiffness

% Atria: ordinary capacitors, P = V/C  (V = volume above the unstretched size)
C_LA = 4;        C_RA = 8;

% Valves: ideal diode in series with a small resistor
R_mitral = 0.01; R_aortic = 0.01; R_tricuspid = 0.01; R_pulmonic = 0.01;

% Body
Ra = 0.05;       Ca = 1.5;              % arteries
Rp = 1.0;                               % peripheral (small vessel) resistance
Cv = 100;        Rv = 0.02;             % veins

% Lungs
C_PA = 4;        R_lung = 0.08;         % lung arteries, lung resistance
C_PV = 10;       R_PV   = 0.02;         % lung veins

% Leak: v = sqrt(2*dP/rho).  k gives v in cm/s when dP is in mmHg
rho = 1060;                             % blood density [kg/m^3]
k   = 100*sqrt(2*133.322/rho);          % about 50, i.e. the clinical dP = 4*v^2

%% 4. Heart stiffness E(t): smooth rise, then faster relaxation
Tpeak = 0.30;                           % time of peak stiffness [s]
Trel  = 0.15;                           % relaxation time [s]
a = zeros(1,N);                         % activation: 0 = relaxed, 1 = fully contracted
rise = t < Tpeak;
fall = t >= Tpeak & t < Tpeak+Trel;
a(rise) = 0.5*(1 - cos(pi*t(rise)/Tpeak));
a(fall) = 0.5*(1 + cos(pi*(t(fall)-Tpeak)/Trel));
E_LV = Ed_LV + (Emax_LV - Ed_LV)*a;
E_RV = Ed_RV + (Emax_RV - Ed_RV)*a;

%% 5. Simulation
nC = numel(EROA);
[P_LV,P_LA,P_ao,V_LV,Q_mitral,Q_MR,Q_aortic,P_PV] = deal(zeros(nC,N)); % last beat
volError = zeros(1,nC);   beatChange = zeros(1,nC);

for c = 1:nC
    % Same starting volumes [mL] in every case, so same total blood volume
    Vlv = 125; Vla = 32; Va = 140; Vv = 650; Vra = 32; Vrv = 125; Vpa = 60; Vpv = 85;
    Vtotal = Vlv+Vla+Va+Vv+Vra+Vrv+Vpa+Vpv;

    for b = 1:nBeats
        VlvStart = Vlv;
        for n = 1:N
            % (a) Pressures from volumes
            Plv = E_LV(n)*(Vlv - V0);    Prv = E_RV(n)*(Vrv - V0);
            Pla = Vla/C_LA;              Pra = Vra/C_RA;
            Pa  = Va/Ca;                 Pv  = Vv/Cv;
            Ppa = Vpa/C_PA;              Ppv = Vpv/C_PV;

            % (b) Flows from pressures; max(0,...) is the diode
            Qmi = max(0, (Pla - Plv)/R_mitral);         % LA -> LV
            Qlv = max(0, (Plv - Pa )/(R_aortic + Ra));  % LV -> arteries
            Qp  = (Pa  - Pv )/Rp;                       % arteries -> veins
            Qv  = (Pv  - Pra)/Rv;                       % veins -> RA
            Qtr = max(0, (Pra - Prv)/R_tricuspid);      % RA -> RV
            Qrv = max(0, (Prv - Ppa)/R_pulmonic);       % RV -> lung arteries
            Qlu = (Ppa - Ppv)/R_lung;                   % lung arteries -> lung veins
            Qpv = (Ppv - Pla)/R_PV;                     % lung veins -> LA
            Qmr = EROA(c)*k*sqrt(max(0, Plv - Pla));    % LEAK: LV -> LA

            % (c) Save the last beat
            if b == nBeats
                P_LV(c,n) = Plv;  P_LA(c,n) = Pla;  P_ao(c,n) = Pa + Ra*Qlv;
                V_LV(c,n) = Vlv;  P_PV(c,n) = Ppv;
                Q_mitral(c,n) = Qmi;  Q_MR(c,n) = Qmr;  Q_aortic(c,n) = Qlv;
            end

            % (d) New volume = old volume + (flow in - flow out)*dt   (KCL)
            Vla = Vla + (Qpv + Qmr - Qmi)*dt;
            Vlv = Vlv + (Qmi - Qmr - Qlv)*dt;
            Va  = Va  + (Qlv - Qp )*dt;
            Vv  = Vv  + (Qp  - Qv )*dt;
            Vra = Vra + (Qv  - Qtr)*dt;
            Vrv = Vrv + (Qtr - Qrv)*dt;
            Vpa = Vpa + (Qrv - Qlu)*dt;
            Vpv = Vpv + (Qlu - Qpv)*dt;
        end
        beatChange(c) = abs(Vlv - VlvStart);
    end
    volError(c) = abs(Vlv+Vla+Va+Vv+Vra+Vrv+Vpa+Vpv - Vtotal);
end

%% 6. Results table
EDV   = max(V_LV,[],2);                 % fullest LV volume [mL]
ESV   = min(V_LV,[],2);                 % emptiest LV volume [mL]
SVtot = EDV - ESV;                      % LV volume swing [mL]
EF    = 100*SVtot./EDV;                 % ejection fraction [%]
SVfwd = sum(Q_aortic,2)*dt;             % forward volume per beat [mL]
RVol  = sum(Q_MR,2)*dt;                 % leaked volume per beat [mL]
CO    = SVfwd*HR/1000;                  % forward cardiac output [L/min]
fprintf('%-12s %5s %5s %5s %6s %6s %6s %6s %6s %9s\n','Case','EDV','ESV','EF%', ...
        'SVfwd','RVol','CO','LAmean','LApeak','Aorta');
for c = 1:nC
    fprintf('%-12s %5.0f %5.0f %5.0f %6.0f %6.0f %6.1f %6.1f %6.1f %5.0f/%.0f\n', ...
        caseNames{c},EDV(c),ESV(c),EF(c),SVfwd(c),RVol(c),CO(c), ...
        mean(P_LA(c,:)),max(P_LA(c,:)),max(P_ao(c,:)),min(P_ao(c,:)));
end
fprintf('\nChecks: blood volume error %.1e mL, change between last beats %.1e mL\n', ...
        max(volError),max(beatChange));

%% 7. Plots
col = [0.35 0.35 0.35; 0.20 0.55 0.85; 0.93 0.60 0.13; 0.80 0.15 0.15];

figure('Name','Pressures','Color','w','Position',[80 80 900 600]);
for c = 1:nC
    subplot(2,2,c); hold on; grid on;
    plot(t,P_LV(c,:),'k','LineWidth',1.5);
    plot(t,P_ao(c,:),'r','LineWidth',1.5);
    plot(t,P_LA(c,:),'b','LineWidth',1.5);
    title(caseNames{c}); xlabel('Time [s]'); ylabel('Pressure [mmHg]');
    axis([0 T 0 140]);
    if c == 1, legend('Left ventricle','Aorta','Left atrium'); end
end

figure('Name','Effect of leak size','Color','w','Position',[120 60 900 700]);
subplot(2,2,1); hold on; grid on;
for c = 1:nC, plot(t,P_LA(c,:),'Color',col(c,:),'LineWidth',1.5); end
title('Left atrial pressure'); xlabel('Time [s]'); ylabel('[mmHg]'); xlim([0 T]);
legend(caseNames,'Location','northeast');

subplot(2,2,2); hold on; grid on;
for c = 1:nC, plot(t,Q_mitral(c,:)-Q_MR(c,:),'Color',col(c,:),'LineWidth',1.5); end
title('Mitral flow (negative = leak)'); xlabel('Time [s]'); ylabel('[mL/s]'); xlim([0 T]);

subplot(2,2,3); hold on; grid on;
for c = 1:nC
    plot(V_LV(c,[1:N 1]),P_LV(c,[1:N 1]),'Color',col(c,:),'LineWidth',1.5);
end
title('Left ventricular P-V loop'); xlabel('Volume [mL]'); ylabel('Pressure [mmHg]');

subplot(2,2,4);
bar([SVfwd RVol],'stacked'); grid on;
set(gca,'XTick',1:nC,'XTickLabel',{'Normal','Mild','Moderate','Severe'});
ylim([0 150]); title('Where each beat goes'); ylabel('[mL per beat]');
legend('Forward to body','Leaked back','Location','northwest');
