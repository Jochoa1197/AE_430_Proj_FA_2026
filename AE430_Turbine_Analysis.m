clearvars
clc

Tt2 = 251.25;
Tt3 = 696.4;
pt3 = 862.304e3;
Tt4 = 1300.802;
pt4 = 845.05792e3;
fuelAirRatio = 0.0222;
epsilonOverGap = 0.055;

gammaCold = 1.4;
cpCold = 1000;
gammaHot = 1.3;
cpHot = 1250;
etaMechanical = 0.98;

mdot0 = 518.8;
speedRPM = 5000;
omegaShaft = 2*pi*speedRPM/60;
Cz = 250;
rm = [1.00, 1.05];
rh = [0.923, 0.923];
referenceStageWork = [235.00, 209.45];

bladeChord = 0.085;
sOverCStator = 0.833;
sOverCRotor = 0.556;
omegaStatorLoss = [0.026, 0.024];
omegaRotorLoss = [0.036, 0.037];

rhoBlade = 8;
taperAreaRatio = 0.8;

hg = 7000;
kw = 50;
tw = 0.002;
PrCoolant = 0.7;
muCoolant = 4e-5;
coolantVelocity = 200;
coolantTemperatureLimit = 1000;
wallTemperatureLimit = 1300;
wallTemperatureMargin = 1;

RCold = cpCold*(gammaCold - 1)/gammaCold;
RHot = cpHot*(gammaHot - 1)/gammaHot;
compressorWork = cpCold*(Tt3 - Tt2)/1000;
numberFirstStatorBlades = round(2*pi*rm(1)/(sOverCStator*bladeChord));

mdotCoolant = 0.09;
for i = 1:100
    mdot3 = mdot0 - mdotCoolant;
    mdotGas = (1 + fuelAirRatio)*mdot3;
    areaStage1 = annulusArea(mdotGas,Tt4,pt4,Cz,gammaHot,RHot,cpHot);
    rtStage1 = sqrt(rh(1)^2 + areaStage1/pi);
    spanStage1 = rtStage1 - rh(1);
    cooling = coolingCalculation(Tt3,pt3,Tt4,areaStage1,spanStage1,...
        numberFirstStatorBlades,bladeChord,hg,kw,tw,PrCoolant,...
        muCoolant,coolantVelocity,cpCold,gammaCold,RCold,...
        coolantTemperatureLimit,wallTemperatureLimit,wallTemperatureMargin);
    if abs(cooling.mdotTotal - mdotCoolant) < 1e-10
        mdotCoolant = cooling.mdotTotal;
        break
    end
    mdotCoolant = cooling.mdotTotal;
end

mdot3 = mdot0 - mdotCoolant;
mdotGas = (1 + fuelAirRatio)*mdot3;
turbineWorkRequired = mdot0*compressorWork/(etaMechanical*mdotGas);
stageWorkFraction = referenceStageWork/sum(referenceStageWork);
stageWork = stageWorkFraction*turbineWorkRequired;

Umean = omegaShaft*rm;
CthetaIn = stageWork*1000./Umean;
CthetaOut = [0, 0];
alphaStatorExit = atand(CthetaIn/Cz);
betaRotorInlet = atand((CthetaIn - Umean)/Cz);
betaRotorExit = atand((CthetaOut - Umean)/Cz);

[ptStage1StatorExit,rowStage1Stator] = statorProfileLoss(...
    Tt4,pt4,0,Cz,cpHot,gammaHot,omegaStatorLoss(1));
[ptStage1RotorExit,Tt5Stage1,rowStage1Rotor] = rotorProfileLoss(...
    Tt4,ptStage1StatorExit,stageWork(1),Umean(1),CthetaIn(1),...
    CthetaOut(1),Cz,cpHot,gammaHot,omegaRotorLoss(1));
[ptStage2StatorExit,rowStage2Stator] = statorProfileLoss(...
    Tt5Stage1,ptStage1RotorExit,0,Cz,cpHot,gammaHot,omegaStatorLoss(2));
[pt5,Tt5,rowStage2Rotor] = rotorProfileLoss(...
    Tt5Stage1,ptStage2StatorExit,stageWork(2),Umean(2),CthetaIn(2),...
    CthetaOut(2),Cz,cpHot,gammaHot,omegaRotorLoss(2));

areaStage1 = annulusArea(mdotGas,Tt4,pt4,Cz,gammaHot,RHot,cpHot);
areaStage2 = annulusArea(mdotGas,Tt5Stage1,ptStage1RotorExit,Cz,...
    gammaHot,RHot,cpHot);
area = [areaStage1,areaStage2];
rt = sqrt(rh.^2 + area/pi);
span = rt - rh;

alphaStatorInlet = [0, 0];
axialChordStator = bladeChord*cosd((alphaStatorInlet + alphaStatorExit)/2);
axialChordRotor = bladeChord*cosd((betaRotorInlet + betaRotorExit)/2);
turbineLength = sum(axialChordStator + axialChordRotor);

stageNumber = [1;1;1;2;2;2];
location = {'Hub';'Mean';'Tip';'Hub';'Mean';'Tip'};
radius = [rh(1);rm(1);rt(1);rh(2);rm(2);rt(2)];
reaction = zeros(6,1);
relativeExitMach = zeros(6,1);
relativeTotalTemperature = zeros(6,1);

for stage = 1:2
    rows = (3*stage - 2):(3*stage);
    localRadius = radius(rows);
    localU = omegaShaft*localRadius;
    localCthetaIn = CthetaIn(stage)*rm(stage)./localRadius;
    reaction(rows) = 1 - (localCthetaIn + CthetaOut(stage))./(2*localU);

    if stage == 1
        stageExitTotalTemperature = Tt5Stage1;
        rotorInletTotalTemperature = Tt4;
    else
        stageExitTotalTemperature = Tt5;
        rotorInletTotalTemperature = Tt5Stage1;
    end

    stageExitStaticTemperature = stageExitTotalTemperature - ...
        (Cz^2 + CthetaOut(stage)^2)/(2*cpHot);
    localSpeedOfSound = sqrt(gammaHot*RHot*stageExitStaticTemperature);
    localRelativeExitSpeed = hypot(Cz,CthetaOut(stage) - localU);
    relativeExitMach(rows) = localRelativeExitSpeed/localSpeedOfSound;
    relativeTotalTemperature(rows) = rotorInletTotalTemperature + ...
        (localU.^2 - 2*localU.*localCthetaIn)/(2*cpHot);
end

etaTProfile = (Tt4 - Tt5)/(Tt4*(1 - ...
    (pt5/pt4)^((gammaHot - 1)/gammaHot)));
coolantPercentOfGasFlow = 100*mdotCoolant/mdotGas;
etaTWithCooling = etaTProfile - 0.032*coolantPercentOfGasFlow;

stressMPa = rhoBlade*(omegaShaft^2).*area/(4*pi)*...
    (1 + taperAreaRatio)/1e6;

fprintf('\nAE 430 TURBINE ANALYSIS\n');
fprintf('epsilon/g = %.3f\n\n',epsilonOverGap);

fprintf('MASS FLOW AND POWER BALANCE\n');
fprintf('m_dot_0 = %.1f kg/s\n',mdot0);
fprintf('m_dot_coolant = %.4f kg/s\n',mdotCoolant);
fprintf('m_dot_3 = %.1f kg/s\n',mdot3);
fprintf('m_dot_g = %.1f kg/s\n',mdotGas);
fprintf('compressor work = %.2f kJ/kg\n',compressorWork);
fprintf('turbine work required = %.2f kJ/kg\n\n',turbineWorkRequired);

fprintf('VELOCITY TRIANGLES\n');
fprintf('Stage     r_m (m)     U (m/s)     Work (kJ/kg)     Ctheta_in (m/s)     alpha (deg)     beta_in (deg)     beta_out (deg)\n');
for i = 1:2
    fprintf('%3d       %.2f       %.1f        %.2f             %.1f              %.1f          %.1f            %.1f\n',...
        i,rm(i),Umean(i),stageWork(i),CthetaIn(i),alphaStatorExit(i),...
        betaRotorInlet(i),betaRotorExit(i));
end

fprintf('\nSPANWISE CHECKS\n');
fprintf('Stage   Location     Radius (m)     Reaction     Rotor exit Mach     Relative Tt (K)\n');
for i = 1:6
    fprintf('%3d     %-6s       %.3f         %.3f          %.3f              %.1f\n',...
        stageNumber(i),location{i},radius(i),reaction(i),...
        relativeExitMach(i),relativeTotalTemperature(i));
end
fprintf('maximum rotor tip Mach = %.3f\n',max(relativeExitMach));

fprintf('\nPROFILE-LOSS STATIONS\n');
fprintf('Inlet                  Tt = %.1f K    pt = %.1f kPa\n',Tt4,pt4/1000);
fprintf('Stage 1 stator exit    Tt = %.1f K    pt = %.1f kPa\n',rowStage1Stator.TtOut,ptStage1StatorExit/1000);
fprintf('Stage 1 rotor exit     Tt = %.1f K    pt = %.1f kPa\n',Tt5Stage1,ptStage1RotorExit/1000);
fprintf('Stage 2 stator exit    Tt = %.1f K    pt = %.1f kPa\n',rowStage2Stator.TtOut,ptStage2StatorExit/1000);
fprintf('Stage 2 rotor exit     Tt = %.1f K    pt = %.1f kPa\n',Tt5,pt5/1000);

fprintf('\nANNULUS GEOMETRY AND STRESS\n');
fprintf('Stage 1 area = %.3f m^2    span = %.3f m    tip radius = %.3f m\n',area(1),span(1),rt(1));
fprintf('Stage 2 area = %.3f m^2    span = %.3f m    tip radius = %.3f m\n',area(2),span(2),rt(2));
fprintf('turbine length = %.3f m\n',turbineLength);
fprintf('Stage 1 rotor stress = %.3f MPa\n',stressMPa(1));
fprintf('Stage 2 rotor stress = %.3f MPa\n',stressMPa(2));

fprintf('\nCOOLING\n');
fprintf('first stator blades = %d\n',numberFirstStatorBlades);
fprintf('stator blade area = %.5f m^2\n',cooling.areaPerBlade);
fprintf('heat transferred per blade = %.1f W\n',cooling.QPerBlade);
fprintf('coolant-side wall temperature = %.1f K\n',cooling.Twc);
fprintf('coolant temperature at inlet = %.1f K\n',cooling.TcInitial);
fprintf('Reynolds number = %.0f\n',cooling.ReX);
fprintf('Stanton number = %.5f\n',cooling.Stanton);
fprintf('coolant coefficient = %.1f W/(m^2 K)\n',cooling.hc);
fprintf('coolant flow per blade = %.6f kg/s\n',cooling.mdotPerBlade);
fprintf('total coolant bleed = %.4f kg/s\n',mdotCoolant);
fprintf('coolant fraction = %.4f %%\n',coolantPercentOfGasFlow);

fprintf('\nFINAL TURBINE RESULTS\n');
fprintf('spool speed = %d rpm\n',speedRPM);
fprintf('turbine length = %.3f m\n',turbineLength);
fprintf('Tt5 = %.1f K\n',Tt5);
fprintf('pt5 = %.1f kPa\n',pt5/1000);
fprintf('profile turbine efficiency = %.4f\n',etaTProfile);
fprintf('overall turbine efficiency = %.4f\n',etaTWithCooling);
fprintf('maximum rotor tip Mach = %.2f\n',max(relativeExitMach));
fprintf('maximum centrifugal stress = %.3f MPa\n',max(stressMPa));
fprintf('total coolant bleed = %.4f kg/s\n',mdotCoolant);

function area = annulusArea(mdot,Tt,pt,Cz,gamma,R,cp)
Tstatic = Tt - Cz^2/(2*cp);
speedOfSound = sqrt(gamma*R*Tstatic);
Mz = Cz/speedOfSound;
massFlowFactor = sqrt(gamma/R)*(pt/sqrt(Tt))*Mz*...
    (1 + (gamma - 1)*Mz^2/2)^(-(gamma + 1)/(2*(gamma - 1)));
area = mdot/massFlowFactor;
end

function [ptOut,row] = statorProfileLoss(TtIn,ptIn,CthetaIn,Cz,cp,gamma,omegaLoss)
CIn = hypot(Cz,CthetaIn);
TstaticIn = TtIn - CIn^2/(2*cp);
pstaticIn = ptIn*(TstaticIn/TtIn)^(gamma/(gamma - 1));
ptOut = ptIn - omegaLoss*(ptIn - pstaticIn);
row.TtOut = TtIn;
end

function [ptOut,TtOut,row] = rotorProfileLoss(TtIn,ptIn,workKJkg,U,...
    CthetaIn,CthetaOut,Cz,cp,gamma,omegaLoss)
TtOut = TtIn - workKJkg*1000/cp;
CIn = hypot(Cz,CthetaIn);
COut = hypot(Cz,CthetaOut);
TstaticIn = TtIn - CIn^2/(2*cp);
TstaticOut = TtOut - COut^2/(2*cp);
pstaticIn = ptIn*(TstaticIn/TtIn)^(gamma/(gamma - 1));
WIn = hypot(Cz,CthetaIn - U);
WOut = hypot(Cz,CthetaOut - U);
TtRelativeIn = TstaticIn + WIn^2/(2*cp);
TtRelativeOut = TstaticOut + WOut^2/(2*cp);
ptRelativeIn = pstaticIn*(TtRelativeIn/TstaticIn)^(gamma/(gamma - 1));
ptRelativeOut = ptRelativeIn - omegaLoss*(ptRelativeIn - pstaticIn);
pstaticOut = ptRelativeOut/(TtRelativeOut/TstaticOut)^(gamma/(gamma - 1));
ptOut = pstaticOut*(TtOut/TstaticOut)^(gamma/(gamma - 1));
row.TtOut = TtOut;
end

function cooling = coolingCalculation(Tt3,pt3,Tt4,areaStage1,spanStage1,...
    numberBlades,chord,hg,kw,tw,Pr,mu,velocity,cpCold,gammaCold,RCold,...
    coolantTemperatureLimit,wallTemperatureLimit,wallTemperatureMargin)
areaPerBlade = 2*chord*spanStage1;
Taw = Tt4;
if Taw > wallTemperatureLimit
    Twg = wallTemperatureLimit - wallTemperatureMargin;
else
    Twg = Taw;
end
QPerBlade = areaPerBlade*hg*(Taw - Twg);
Twc = Twg - QPerBlade*tw/(areaPerBlade*kw);
TcInitial = Tt3 - velocity^2/(2*cpCold);
pcStatic = pt3*(TcInitial/Tt3)^(gammaCold/(gammaCold - 1));
rhoCoolant = pcStatic/(RCold*TcInitial);
x = spanStage1/2;
ReX = rhoCoolant*velocity*x/mu;
Stanton = 0.0296*Pr^(-2/3)*ReX^(-1/5);
hc = Stanton*rhoCoolant*velocity*cpCold;
mdotPerBlade = QPerBlade/(cpCold*(coolantTemperatureLimit - TcInitial));
cooling.areaPerBlade = areaPerBlade;
cooling.QPerBlade = QPerBlade;
cooling.Twc = Twc;
cooling.TcInitial = TcInitial;
cooling.ReX = ReX;
cooling.Stanton = Stanton;
cooling.hc = hc;
cooling.mdotPerBlade = mdotPerBlade;
cooling.mdotTotal = numberBlades*mdotPerBlade;
end
