%% compressor_design.m
% AE 430 Final Project - preliminary repeated-stage axial compressor
%
% This script is intended to be run after the inlet calculation, but the
% required inlet/cycle values are included below so it can also be run by
% itself.  Replace the values in the INPUTS section with the final values
% passed from the group's inlet and cycle code.

clear; clc;

%% ============================ INPUTS ============================
% Conditions passed from the inlet and macro-cycle design
Tt2     = 251.25;       % compressor-face stagnation temperature [K]
pt2     = 35.929e3;     % compressor-face stagnation pressure [Pa]
pi_c    = 24;           % compressor pressure ratio
e_c     = 0.89;         % compressor polytropic efficiency
gamma_c = 1.4;
cp_c    = 1000;         % [J/(kg K)]
R       = 285.7;        % [J/(kg K)]
M2      = 0.60;         % compressor-face Mach number
A2      = 6.718;        % compressor-face annulus area [m^2]

% Preliminary compressor design choices
Ns          = 25;       % number of repeated stages
hub_tip     = 0.75;     % r_h/r_t
alpha1_m    = 10;       % rotor-inlet absolute angle at mean radius [deg]
beta2_m     = -10;      % rotor-exit relative angle at mean radius [deg]
c_core      = 0.085;    % required core blade chord [m]
gap_fraction = 0.25;    % preliminary axial gap as a fraction of chord
rho_blade   = 8000;     % blade density [kg/m^3]

% Corrected course value.  This is reported, but no tip-clearance loss is
% added because the assignment allows tip clearance to be excluded from the
% compressor stall calculation.
epsilon_over_g = 0.055;

% Preliminary cascade inputs.  Replace these with the solidity selected in
% the final blade-row design or with the exact cascade model from lecture.
% Solidity is sigma = c/s, where s is blade pitch.
solidity_rotor  = 1.0;
solidity_stator = 1.0;

%% ==================== THERMODYNAMIC REQUIREMENT ====================
Tt3 = Tt2*pi_c^((gamma_c - 1)/(gamma_c*e_c));
pt3 = pi_c*pt2;
deltaT = Tt3 - Tt2;
delta_h_stage = cp_c*deltaT/Ns;
pi_stage = pi_c^(1/Ns);

% Static compressor-face state and constant axial velocity assumption
T2 = Tt2/(1 + (gamma_c - 1)/2*M2^2);
a2 = sqrt(gamma_c*R*T2);
Cz = M2*a2;

%% ======================== ANNULUS GEOMETRY ======================
rt = sqrt(A2/(pi*(1 - hub_tip^2)));
rh = hub_tip*rt;
rm = (rt + rh)/2;
hb = rt - rh;

% Casing area is larger than the gas annulus because it includes the hub.
A_casing = A2/(1 - hub_tip^2);
D_casing = 2*sqrt(A_casing/pi);

%% ===================== MEAN-RADIUS TRIANGLE =====================
Ctheta1_m = Cz*tand(alpha1_m);

% Euler equation with Ctheta2 = U + Cz*tan(beta2_m):
% delta_h_stage = U*(Ctheta2-Ctheta1_m)
B = Cz*tand(beta2_m) - Ctheta1_m;
U_m = (-B + sqrt(B^2 + 4*delta_h_stage))/2;
omega = U_m/rm;
Ctheta2_m = U_m + Cz*tand(beta2_m);

%% ====================== FREE-VORTEX CHECKS ======================
% Free vortex: r*Ctheta is constant for each blade row; Cz is constant.
r = [rh, rm, rt];
U = omega*r;
Ctheta1 = Ctheta1_m*(rm./r);
Ctheta2 = Ctheta2_m*(rm./r);

% Absolute and relative velocity magnitudes
W1 = sqrt(Cz^2 + (Ctheta1 - U).^2);
W2 = sqrt(Cz^2 + (Ctheta2 - U).^2);
C1_stator = sqrt(Cz^2 + Ctheta2.^2);
C2_stator = sqrt(Cz^2 + Ctheta1.^2);

% Flow angles at hub, mean radius, and tip
alpha1 = atan2d(Ctheta1, Cz);       % rotor inlet absolute angle
alpha2 = atan2d(Ctheta2, Cz);       % rotor exit/stator inlet absolute angle
alpha3 = alpha1;                    % repeating-stage stator exit angle
beta1  = atan2d(Ctheta1 - U, Cz);   % rotor inlet relative angle
beta2  = atan2d(Ctheta2 - U, Cz);   % rotor exit relative angle

% Repeated-stage performance quantities
phi = Cz./U;
psi = delta_h_stage./U.^2;
reaction = 1 - (Ctheta1 + Ctheta2)./(2*U);
de_haller = W2./W1;

%% ===================== CASCADE AERODYNAMICS =====================
% Lieblein-style diffusion-factor form.  Use the exact course convention
% if it differs from this preliminary form.
D_rotor = 1 - W2./W1 + abs(Ctheta2 - Ctheta1)./(2*solidity_rotor.*W1);
D_stator = 1 - C2_stator./C1_stator + ...
    abs(Ctheta2 - Ctheta1)./(2*solidity_stator.*C1_stator);

% Course-provided momentum-thickness estimate:
% theta_star/c = 0.02*(1 + 2*D^2)
thetaStar_over_c_rotor = 0.02*(1 + 2*D_rotor.^2);
thetaStar_over_c_stator = 0.02*(1 + 2*D_stator.^2);

%% ======================== CONSTRAINTS ===========================
% The first-stage rotor-tip relative Mach number is conservative because
% the compressor-face speed of sound is the lowest speed of sound in the
% cold compressor section.
Mrel_tip = W1(3)/a2;

% Preliminary rotating-annulus centrifugal stress estimate
sigma_c = 0.5*rho_blade*omega^2*(rt^2 - rh^2);

% Basic stall/diffusion screening used here.  The cascade calculation above
% must still be interpreted with the final solidity/cascade criterion.
min_de_haller = min(de_haller);
min_reaction = min(reaction);
max_reaction = max(reaction);
stall_screen_pass = min_de_haller >= 0.72;
reaction_pass = min_reaction > 0 && max_reaction < 1;
stress_pass = sigma_c <= 70e6;
tip_mach_pass = Mrel_tip < 1.2;

%% ====================== CHORD AND LENGTH ========================
% The assignment gives the blade chord c.  Convert it to axial chord using
% the average of the inlet and outlet angles for each row.
cz_rotor = c_core*cosd((beta1 + beta2)/2);
cz_stator = c_core*cosd((alpha2 + alpha3)/2);

% A repeated stage contains one rotor, one stator, and two preliminary gaps.
% This convention matches the report's earlier 2*c + 2*gap estimate.
axial_gap = gap_fraction*c_core;
lc = Ns*(cz_rotor(2) + cz_stator(2) + 2*axial_gap);

% With the chord specified by the assignment, aspect ratio is a result.
AR_blade = hb/c_core;

%% ============================ OUTPUT =============================
fprintf('============= COMPRESSOR DESIGN RESULTS =============\n');
fprintf('Tt3 = %.2f K, pt3 = %.1f Pa, deltaT = %.2f K\n', Tt3, pt3, deltaT);
fprintf('Stage pressure ratio = %.4f, stage work = %.1f J/kg\n', ...
    pi_stage, delta_h_stage);
fprintf('T2 = %.2f K, a2 = %.2f m/s, Cz = %.2f m/s\n', T2, a2, Cz);
fprintf('rt = %.4f m, rh = %.4f m, rm = %.4f m, blade height = %.4f m\n', ...
    rt, rh, rm, hb);
fprintf('A_casing = %.4f m^2, D_casing = %.4f m\n', A_casing, D_casing);
fprintf('Um = %.2f m/s, omega = %.2f rad/s, rpm = %.1f\n', ...
    U_m, omega, omega*60/(2*pi));
fprintf('Mrel,tip = %.3f, stress = %.2f MPa\n', Mrel_tip, sigma_c/1e6);
fprintf('min De Haller = %.3f, reaction range = %.3f to %.3f\n', ...
    min_de_haller, min_reaction, max_reaction);
fprintf('epsilon/g = %.3f\n', epsilon_over_g);
fprintf('Rotor axial chord at mean radius = %.4f m\n', cz_rotor(2));
fprintf('Stator axial chord at mean radius = %.4f m\n', cz_stator(2));
fprintf('Axial gap = %.4f m, compressor length lc = %.4f m\n', axial_gap, lc);
fprintf('Blade aspect ratio h/c = %.3f\n', AR_blade);
fprintf('Checks: De Haller=%d, reaction=%d, stress=%d, tip Mach=%d\n', ...
    stall_screen_pass, reaction_pass, stress_pass, tip_mach_pass);

% Optional stage-count sweep.  This is only a preliminary screen based on
% the simple constraints above; the final choice must also pass the course's
% full cascade/stall criterion after the final solidity is selected.
candidate_Ns = 15:35;
basic_pass = false(size(candidate_Ns));
for k = 1:numel(candidate_Ns)
    n = candidate_Ns(k);
    dh_n = cp_c*deltaT/n;
    U_n = (-B + sqrt(B^2 + 4*dh_n))/2;
    omega_n = U_n/rm;
    Ctheta2_n = U_n + Cz*tand(beta2_m);
    U_span_n = omega_n*r;
    Ctheta1_span_n = Ctheta1_m*(rm./r);
    Ctheta2_span_n = Ctheta2_n*(rm./r);
    W1_n = sqrt(Cz^2 + (Ctheta1_span_n - U_span_n).^2);
    W2_n = sqrt(Cz^2 + (Ctheta2_span_n - U_span_n).^2);
    R_n = 1 - (Ctheta1_span_n + Ctheta2_span_n)./(2*U_span_n);
    DH_n = W2_n./W1_n;
    stress_n = 0.5*rho_blade*omega_n^2*(rt^2-rh^2);
    Mtip_n = W1_n(3)/a2;
    basic_pass(k) = min(DH_n) >= 0.72 && min(R_n) > 0 && ...
        max(R_n) < 1 && stress_n <= 70e6 && Mtip_n < 1.2;
end
fprintf('Stages passing basic radial screens: %s\n', ...
    mat2str(candidate_Ns(basic_pass)));

span_table = table(r(:), U(:), alpha1(:), alpha2(:), beta1(:), beta2(:), ...
    reaction(:), de_haller(:), W1(:)/a2, D_rotor(:), D_stator(:), ...
    thetaStar_over_c_rotor(:), thetaStar_over_c_stator(:), ...
    'VariableNames', {'r_m','U_mps','alpha1_deg','alpha2_deg', ...
    'beta1_deg','beta2_deg','R','DeHaller','Mrel_inlet', ...
    'D_rotor','D_stator','thetaStar_c_rotor','thetaStar_c_stator'});

disp('Hub / mean / tip radial checks:');
disp(span_table);
fprintf('======================================================\n');

