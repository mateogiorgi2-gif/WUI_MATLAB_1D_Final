% Ignition time model
function IGNITION_TIME = SPOTTING_IGNITION_TIME(FMC, U_WIND)
% RHO_F
% DELTA_F
% T_IG: pilot ignition temperature of the fuel
% DELTA_F: characteristic length of fuel
% h_p(T_P-T_F): heat flux from the particle to the fuel
% FMC: Fuel moisture content
% h_p: effective heating coefficient
% K_F = 0.05; % heat conduction coefficient, W/m/K
% RHO_P = 8000;  % particle density, kg/m^3
% C_P = 500;  % specific heat, J/kg/K
% H_C = 120;  % convective heat transfer coefficient, W/m2/K
% RHO_F = 40; % fuel density, kg/m3
% C_F = 1200; % fuel specific heat, J/kg/K 
% T_A = 15;   % ambient air temperature of the fuel, degC
% 
% T_IG = 1;   % pilot ignition temperature of the fuel, degC
% 
% T_sm = 1;
% FMC   = 1;
% DH_EV = 1; % latent heat temp 
% l_crt = 1;
% D = 1;
% V_sm = a*FMC^b*U_WIND^c+d;   % smoldering spread rate, function of fuel and wind condition
% 
% T_pcrt = 1800/D*(1+4*FMC)+500;
% T_p = (T_pcrt+T_IG)/2;
% T_f = (T_IG+T_A)/2;
% Chi = 1/V_sm*sqrt(K_F*RHO_P*C_P/12/H_C/RHO_F/(C_F*T_sm+FMC*DH_EV));
% 
% t_h = RHO_P*C_P*D/6/H_C*(1-T_sm/T_p);
% t_sm = l_crt/V_sm-Chi*D^0.5*(T_p-T_sm)^0.5;
% IGNITION_TIME = t_h+t_sm;
IGNITION_TIME = 0; %s