% Function for Albini Spotting Model in FARSITE/FlamMap
function [z_l,z_init,v_0,tau]=FARSITE_SPOTTING(H,z_f,D_p,t_0)
% Input parameters
% D_p : Particle diameter, m
% t_0 : Tree crown burning enters steady state, dimensionless
% H   : Canopy top height, m
% z_f : Flame height, m
% z_0 : Initial releasing height, m

H_o_zf = H/z_f;
if (H_o_zf<=0.5)
    z_0 = 0.2*z_f;
elseif (H_o_zf<=1.0 && H_o_zf>.5)
    z_0 = 0.4*z_f;
elseif (H_o_zf<=1.5 && H_o_zf>1.)
    z_0 = 0.6*z_f;
elseif (H_o_zf>1.5)
    z_0 = 0.8*z_f;
end

% Constants
K = 0.0064;
g = 9.8;
rho_s = 0.3;    % Char wood cylinder density, g/cm^3
rho_a = 1.2e-3; % Air density, g/cm^3
C_d = 1.2;      % Drag coefficient of cylinder particle
a_x = 5.963;
b_x = 4.563;
B   = 40;

% Derived quantities
Dp_o_zf = D_p/z_f;
z0_o_zf = z_0/z_f;
v0_o_wf = B*(Dp_o_zf)^0.5;
v_0 = (pi*rho_s*g*D_p/2/C_d/rho_a)^0.5; % Ember terminal velocity, m
tau = 4*C_d*v_0/K/pi/g;                 % Ember burn-out time, dimensionless
% The friction length, used by Albini 1979, unit m
z_l = 0.1313*H;
%     Loft time to flame tip, dimensionless
if((1-v0_o_wf)/((z0_o_zf)^0.5-v0_o_wf)<=0)
    t_1 = -1;
else
    t_1 = 1-(z0_o_zf)^0.5+v0_o_wf*log((1-v0_o_wf)/((z0_o_zf)^0.5-v0_o_wf));
end

%     Loft time in the transient region, dimensionless
if(1+1/(1-v0_o_wf)<=0)
    t_2 = -1;
else
    t_2 = 0.2+v0_o_wf*(1+v0_o_wf*log(1+1/(1-v0_o_wf)));
end

%     Loft time in the plume, dimensionless, solved implicitly
z_init_table = [0.1:0.1:1000];
r_iter = sqrt((b_x+z_init_table/z_f)/a_x);
t_3 = a_x/(0.8*v0_o_wf)^3*(log((1-0.8*v0_o_wf)./(1-0.8*r_iter*v0_o_wf))-...
                       0.8*(r_iter-1)*v0_o_wf-...
                       0.5*(0.8*v0_o_wf)^2*(r_iter.^2-1));

% Correction!! Mistake in FARSITE document, no t_0 term 
t_t = t_1+t_2+t_3;     
t_f = t_0+1.2+a_x/3*(r_iter.^3-1);

t_diff = t_t-t_f;
t_diff_prod = t_diff(1:end-1).*t_diff(2:end);
root_ind = find(t_diff_prod<=0,1,'last');

if(isempty(root_ind) || t_1 <=0 || t_2<=0)
    z_init = H;
else
    z_init = z_init_table(root_ind);
end