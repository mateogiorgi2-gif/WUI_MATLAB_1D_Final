% Number of embers shed by different condition, (fuel status and wind velocity)
function N_EMBER = EMBER_NUMBER_PER_CELL(IFBFM, C, delX, a_0, GR_PER_MW_UB, GR_PER_MW_WL)
% function N_EMBER = EMBER_NUMBER_PER_CELL(IFBFM, FMT, FMC, U_wind, AF, DX)
% g = 9.81;
% D_trunk = 0.2; %m
% m_firebrand = 2e-4; % kg
% m_fuel = DX*(FMT.WN_DEAD+FMT.WN_LIVE)*1;
% U_wind = U_wind*0.447; %m/s
% Y_firebrand = 1.70*FMC^(-0.14)*(U_wind/sqrt(g*D_trunk))^0.63+0.15;
% N_EMBER = Y_firebrand*m_fuel/m_firebrand;
% if(delX<=a_0)
%     DY=a_0;
% else
%     DY=delX;
% end
DY=delX;

if IFBFM==91
    % Lee and Davidson, 2010
%     N_EMBER = 206.66*exp(0.1876*U_wind)*(DX*AF*1);
    GR_PER_MW = GR_PER_MW_UB; % pcs/s/MW
    N_EMBER = GR_PER_MW*(C.FLIN_SURFACE/1000)*DY; % Ember generation rate per unit length, pcs/m/s
else
    % Gollner et al, 2023
%     HOC = 15000; %kJ/kg
%     M_PARTICLE = 2e-4; % kg
%     MLRPUL = FLIN/HOC; % Mass loss rate per unit length, kg/m/s
%     MFIREBRAND_RATE=MLRPUL*0.1;
%     N_EMBER = MFIREBRAND_RATE/M_PARTICLE; % Ember generation rate per unit length, pcs/m/s
    GR_PER_MW=GR_PER_MW_WL;
    N_EMBER = GR_PER_MW*(C.FLIN_SURFACE/1000)*1; % Ember generation rate per unit length, pcs/m/s
end