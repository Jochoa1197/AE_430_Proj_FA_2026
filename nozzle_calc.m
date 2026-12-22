function radius = nozzle_calc
%=====Values From Previous Stages=====
mdot0 = 518.77;
fta_ratio = 0.0222;
mdot_f = mdot0*fta_ratio;
p_am= 23000;
rad = 0.724 + 0.724*0.055;
M_5 = 1.028;
R = 288.46;
gamma = 1.3;
T_t5 = 945.2;
p_t5 = 205700;
area = pi*rad^2;
M_guess = 1.5;

%=====Flow Value Calculations=====
a_as = (((gamma+1)/2)^(-1*((gamma+1)/(2*(gamma-1)))))*(((1+((gamma-1)/2)*M_5^2)^((gamma+1)/(2*(gamma-1))))/M_5);
t_to = (1+((gamma-1)/2)*M_5^2)^(-1);
p_po = (1+((gamma-1)/2)*M_5^2)^(-gamma/(gamma-1));

T = t_to*T_t5;
P = p_po*p_t5;
As = area/a_as;
sos = sqrt(R*gamma*T);
V_e = M_5*sos;

%===== Preliminary Force Calc=====
f_unin = (area*(P-p_am))-(mdot0*250)+((mdot0+mdot_f)*V_e);
fprintf("force = " + f_unin + "\n");

%=====Root Finding And Geometry Optimization Loop=====
radius = rad;
    while f_unin < 350000
        radius = radius+0.01;
        area = pi*radius^2;
        a_as = area/As;

        %=====Mach Number Root Finding Function=====
        rootfunc = @(M) (1./M) .* ...
            ((2./(gamma + 1)) .* ...
            (1 + ((gamma - 1)./2).*M.^2)) ...
            .^((gamma + 1)./(2.*(gamma - 1))) ...
            - a_as;

        M_supa = fzero(rootfunc, M_guess);

        %=====Flow Prop Calculations=====
        t_to = (1+((gamma-1)/2)*M_supa^2)^(-1);
        p_po = (1+((gamma-1)/2)*M_supa^2)^(-gamma/(gamma-1));
        T = t_to*T_t5*0.95;
        P = p_po*p_t5;

        %======Speed of Sound and Exit Vel Calc=====
        sos = sqrt(R*gamma*T);
        V_e = M_supa*sos;

        %=====Prelim Uninstalled Thrust Calc=====
        f_unin = (area*(P-p_am))-(mdot0*250)+((mdot0+mdot_f)*V_e);

        %=====Flow Angularity Correction=====
        alpha = atand((radius-rad)/0.5);
        C_conic = (1+cosd(alpha))/2;
        f_unin = f_unin*C_conic;

    end

%=====Results=====
fprintf("Uninstalled Thrust = " + f_unin + "\n");
fprintf("Exit Pressure = " + P + " Pa"+ "\n");
fprintf("Exit Temp  = " + T + " K"+ "\n");
fprintf("Exit Radius  = " + radius + " m"+ "\n");
fprintf("Exit Area = " + pi*radius^2 + " m^2"+"\n");
fprintf("Exit Velocity  = " + V_e + " m/s"+ "\n");
fprintf("Exit Mach  = " + M_supa + "\n");
fprintf("Nozzle Half Angle  = " + alpha + " deg"+ "\n");
fprintf("Nozzle Length  = 0.5 m"+ "\n");
fprintf("Flow Angularity Correction Factor  = " + C_conic + "\n");
end