%% AE_430_Final_Proj_Inlet.m
% AE 430 Final Project - Inlet (single-spool turbojet)
% Uses the equations in the report, Section II: Eqs. 2 and 4-28.
%
% HOW TO USE: only change the values in the INPUTS section.
%   Part A - values given in the project document
%   Part B - values ASSUMED for the inlet step
%   Part C - values WAITING ON from the compressor, burner, turbine and
%            nozzle steps (preliminary values are entered for now)

clear; clc;

%% ============================ INPUTS ============================
% ---------------- Part A: GIVEN in the project document ----------------
V0    = 250;       % flight speed [m/s]
T0    = 220;       % freestream static temperature [K]
p0    = 23000;     % freestream static pressure [Pa]
gam_c = 1.4;       % specific heat ratio, stations 0-3
cp_c  = 1000;      % specific heat, stations 0-3 [J/(kg*K)]
R     = 285.7;     % specific gas constant [J/(kg*K)]
gam_h = 1.3;       % specific heat ratio, stations 4-9
cp_h  = 1250;      % specific heat, stations 4-9 [J/(kg*K)]
F     = 350e3;     % required thrust [N]
pi_b  = 0.98;      % burner stagnation pressure ratio
eta_m = 0.98;      % mechanical efficiency
eta_n = 0.95;      % nozzle efficiency

% ---------------- Part B: ASSUMED for the inlet step ----------------
M1      = 0.625;   % Mach number at the highlight (0.5 to 0.65)
Mth     = 0.725;   % Mach number at the throat (0.6 to 0.75)
M2      = 0.60;    % Mach number at the compressor face (0.5 to 0.6)
eps_d   = 0.70;    % Cp_bar/Cp_ideal, extrapolated from Fig. 3 (Eq. 12)
N_R1    = 0.9;     % optimum diffuser length N/R1, extrapolated from Fig. 3 (Eq. 16)
Cp_frac = 0.5;     % cowl Cp_bar = Cp_frac*Cp* (Eqs. 20-21)
% Also assumed: flow from freestream to throat is isentropic (pt,th = pt0),
% Tt2 = Tt0 (adiabatic inlet), and the cowl is sized so F_lip = D_add.

%% ---------------- Part C: WAITING ON from other steps ----------------
% (preliminary values entered for now; replace when each step is finished)
pi_c    = 24;      % COMPRESSOR: stagnation pressure ratio (Eq. 22)
e_c     = 0.89;    % COMPRESSOR: polytropic efficiency (Eq. 22)
Tt4     = 1300;    % BURNER: turbine inlet stagnation temperature [K] (Eq. 23)
Q       = 43.5e6;  % BURNER: fuel heating value [J/kg] (Eq. 23)
eta_t   = 0.91;    % TURBINE: turbine efficiency (Eq. 25)
theta   = 15;      % NOZZLE: conical nozzle half-angle [deg] (Eq. 27)

%% ================= FREESTREAM CONDITIONS (Eqs. 4-9) =================
rho0 = p0/(R*T0);                                          % Eq. 4
a0   = sqrt(gam_c*R*T0);                                   % Eq. 5
M0   = V0/a0;                                              % Eq. 6
q0   = 0.5*rho0*V0^2;                                      % Eq. 7
Tt0  = T0*(1 + (gam_c - 1)/2*M0^2);                        % Eq. 8
pt0  = p0*(1 + (gam_c - 1)/2*M0^2)^(gam_c/(gam_c - 1));    % Eq. 9

%% ================= AREA RATIOS (Eq. 10) =================
A0_A1      = area_ratio(M0, M1, gam_c);                    % Eq. 10
A1_Ath     = area_ratio(M1, Mth, gam_c);                   % Eq. 10
A0_A2_isen = area_ratio(M0, M2, gam_c);                    % Eq. 10 (no diffuser loss)
A1_A0  = 1/A0_A1;                                          % A1 in terms of A0
Ath_A0 = A1_A0/A1_Ath;                                     % Ath in terms of A0

%% ======== INLET DIFFUSER PRESSURE RECOVERY (Eqs. 11-15, iterated) ========
pth = pt0*(1 + (gam_c - 1)/2*Mth^2)^(-gam_c/(gam_c - 1)); % Eq. 13
qth = gam_c/2*pth*Mth^2;                                   % Eq. 13

pi_d = 1;                                                  % first guess
for it = 1:200
    A0_A2    = pi_d*A0_A2_isen;                            % Eq. 15
    AR       = (1/A0_A2)/Ath_A0;                           % Eq. 11, AR = A2/Ath
    Cp_ideal = 1 - 1/AR^2;                                 % Eq. 11
    Cp_bar   = eps_d*Cp_ideal;                             % Eq. 12
    pi_d_new = 1 - (Cp_ideal - Cp_bar)*qth/pt0;            % Eq. 14
    if abs(pi_d_new - pi_d) < 1e-10
        pi_d = pi_d_new;
        break
    end
    pi_d = pi_d_new;
end
A0_A2    = pi_d*A0_A2_isen;                                % Eq. 15 (converged)
AR       = (1/A0_A2)/Ath_A0;                               % Eq. 11
Cp_ideal = 1 - 1/AR^2;                                     % Eq. 11
Cp_bar   = eps_d*Cp_ideal;                                 % Eq. 12
A2_A0    = 1/A0_A2;                                        % A2 in terms of A0
pt2      = pi_d*pt0;                                       % Eq. 14

%% ======== ADDITIVE DRAG AND LIP SUCTION (Eqs. 17-21) ========
T1 = Tt0/(1 + (gam_c - 1)/2*M1^2);                         % Eq. 17
p1 = pt0*(1 + (gam_c - 1)/2*M1^2)^(-gam_c/(gam_c - 1));    % Eq. 17
V1 = M1*sqrt(gam_c*R*T1);                                  % Eq. 17
A1_mdot   = 1/(rho0*V0*A0_A1);                             % Eq. 18 [m^2 per kg/s]
Dadd_mdot = (V1 - V0) + (p1 - p0)*A1_mdot;                 % Eq. 18 divided by mdot0 [N per kg/s]

Cp_star = 2/(gam_c*M0^2)*(((2 + (gam_c - 1)*M0^2)/(gam_c + 1))^(gam_c/(gam_c - 1)) - 1);   % Eq. 20
Cp_cowl = Cp_frac*Cp_star;                                 % average Cp on the cowl
Amax_A1 = 1 + Dadd_mdot/(q0*A1_mdot*(-Cp_cowl));           % Eq. 21

%% ======== CYCLE AND SPECIFIC THRUST (Eqs. 22-27) ========
Tt2 = Tt0;                                                 % adiabatic inlet
Tt3 = Tt2*pi_c^((gam_c - 1)/(gam_c*e_c));                  % Eq. 22
pt3 = pi_c*pt2;                                            % Eq. 22
pt4 = pi_b*pt3;                                            % Eq. 22
f   = (cp_h*Tt4 - cp_c*Tt3)/(Q - cp_h*Tt4);                % Eq. 23
Tt5 = Tt4 - cp_c*(Tt3 - Tt2)/(eta_m*cp_h*(1 + f));         % Eq. 24
pt5 = pt4*(1 - (1 - Tt5/Tt4)/eta_t)^(gam_h/(gam_h - 1));   % Eq. 25
if ~isreal(pt5) || pt5 <= p0
    error('pt5 must be above p0. Check pi_c, Tt4, e_c and eta_t.');
end
V9 = sqrt(2*cp_h*eta_n*Tt5*(1 - (p0/pt5)^((gam_h - 1)/gam_h)));   % Eq. 26
lambda = (1 + cosd(theta))/2;                              % Eq. 27
F_mdot = lambda*(1 + f)*V9 - V0;                           % Eq. 27 [N per kg/s]

%% ======== MASS FLOW RATE, AREAS AND FORCES (Eqs. 2, 16, 18, 19, 28) ========
mdot0 = F/F_mdot;                                          % Eq. 28
A0    = mdot0/(rho0*V0);                                   % Eq. 28
A1    = A1_A0*A0;
Ath   = Ath_A0*A0;
A2    = A2_A0*A0;
Amax  = Amax_A1*A1;                                        % Eq. 21
Rth   = sqrt(Ath/pi);                                      % Eq. 16
l_id  = N_R1*Rth;                                          % Eq. 16
D_add = mdot0*(V1 - V0) + (p1 - p0)*A1;                    % Eq. 18
F_lip = q0*A1*(-Cp_cowl*(Amax/A1 - 1));                    % Eq. 19 (rho0*V0^2/2 = q0)
F_uninst = F + D_add - F_lip;                              % Eq. 2

%% ============================ OUTPUT ============================
fprintf('================ AE 430 INLET RESULTS ================\n');
fprintf('Eqs. 4-9:   rho0 = %.5f kg/m^3, a0 = %.3f m/s, M0 = %.4f\n', rho0, a0, M0);
fprintf('            q0 = %.2f Pa, Tt0 = %.2f K, pt0 = %.1f Pa\n', q0, Tt0, pt0);
fprintf('Eq. 10:     A0/A1 = %.4f, A1/Ath = %.4f, A0/A2 (isentropic) = %.4f\n', A0_A1, A1_Ath, A0_A2_isen);
fprintf('Eqs. 11-15: pth = %.1f Pa, qth = %.1f Pa (converged in %d iterations)\n', pth, qth, it);
fprintf('            AR = %.4f, Cp_ideal = %.4f, Cp_bar = %.4f\n', AR, Cp_ideal, Cp_bar);
fprintf('            pi_d = %.5f, pt2 = %.1f Pa, A0/A2 = %.4f\n', pi_d, pt2, A0_A2);
fprintf('Areas:      A1 = %.4f*A0, Ath = %.4f*A0, A2 = %.4f*A0\n', A1_A0, Ath_A0, A2_A0);
fprintf('Eq. 17:     T1 = %.2f K, p1 = %.1f Pa, V1 = %.2f m/s\n', T1, p1, V1);
fprintf('Eq. 18:     A1/mdot0 = %.6f m^2 s/kg, D_add/mdot0 = %.3f N s/kg\n', A1_mdot, Dadd_mdot);
fprintf('Eqs. 20-21: Cp* = %.4f, Cp_bar(cowl) = %.4f, Amax/A1 = %.4f\n', Cp_star, Cp_cowl, Amax_A1);
fprintf('Eq. 22:     Tt3 = %.2f K, pt3 = %.1f Pa, pt4 = %.1f Pa\n', Tt3, pt3, pt4);
fprintf('Eqs. 23-26: f = %.5f, Tt5 = %.2f K, pt5 = %.1f Pa, V9 = %.2f m/s\n', f, Tt5, pt5, V9);
fprintf('Eq. 27:     lambda = %.5f, F/mdot0 = %.2f N s/kg\n', lambda, F_mdot);
fprintf('Eq. 28:     mdot0 = %.2f kg/s, A0 = %.4f m^2\n', mdot0, A0);
fprintf('Areas:      A1 = %.4f m^2, Ath = %.4f m^2, A2 = %.4f m^2, Amax = %.4f m^2\n', A1, Ath, A2, Amax);
fprintf('Eq. 16:     Rth = %.4f m, l_id = %.4f m\n', Rth, l_id);
fprintf('Eqs. 18-19: D_add = %.1f N, F_lip = %.1f N\n', D_add, F_lip);
fprintf('Eq. 2:      F_uninst = %.1f N for F = %.1f N\n', F_uninst, F);
fprintf('=====================================================\n');

%% ======================= LOCAL FUNCTION =======================
function r = area_ratio(Ma, Mb, g)
% Eq. 10: area ratio Aa/Ab between a station with Mach Ma and one with Mach Mb
r = (Mb/Ma)*((1 + (g - 1)/2*Ma^2)/(1 + (g - 1)/2*Mb^2))^((g + 1)/(2*(g - 1)));
end