% Ember accumulation criterion
function [T_LOCAL_IGNITION,LOCAL_IGNITION] = SPOTTING_IGNITION_CONDITION(...
     T_ELMFIRE, T_IGN_LOCAL, IX, DX, EMBER_LOAD, UWIND, T_LOCAL_IGNITION,...
     LOCAL_IGNITION, DT_ELMFIRE, DT_WIND, USE_SIMPLE_IGNITION, P_IGN, CC,...
     CH, FUEL_BED_HEIGHT, a_0, TIME_OF_ARRIVAL_FIREBRANDS)

if(~USE_SIMPLE_IGNITION)
    P_IGN = 0.9; % To be calculated using the map
end

% if(DX<=a_0)
%     DY=a_0;
% else
%     DY=DX;
% end
DY=DX;

M_FIREBRAND = 0.2; % gram
CC_LOCAL=CC(IX);
CH_LOCAL=CH(IX);
if (CC_LOCAL > 1E-4 && CH_LOCAL > 1E-4)  %Canopy is present
    HFT = CH_LOCAL / 0.3048 ;
    F = CC_LOCAL / 3. ;%Same as BEHAVE
else %Canopy is not present
    HFT = FUEL_BED_HEIGHT;
    F = 1;%Same as BEHAVE
end
HFT=8;F=1;
NUMER = 20. + 0.36*HFT;
DENOM = 0.13 * HFT;
UHOU20PH = 1. / log(NUMER/DENOM);
UCOUH = 0.555 / sqrt(F * HFT);
COEF_WIND = UHOU20PH * UCOUH;

if ~LOCAL_IGNITION(IX)
%     IT_H = ceil(T_ELMFIRE/DT_SPOTTING_TABLE);% note_October-2023, interpolate wind velocity
%     IT_H = min(length(EMBER_ACCUMULATION_X),IT_H);
%     IT_L = max(IT_H-1,1);
%     EMBER_LOAD_END = EMBER_ACCUMULATION_X(IT_L)+(EMBER_ACCUMULATION_X(IT_H)-EMBER_ACCUMULATION_X(IT_L))/DT_SPOTTING_TABLE*(T_ELMFIRE-IT_L*DT_SPOTTING_TABLE);
%     EMBER_LOAD = EMBER_LOAD_END+sum(EMBER_ACCUMULATION_X(1:IT_L));
    if(~USE_SIMPLE_IGNITION)
        EMBER_LOAD_PER_SQMETER=EMBER_LOAD/(DX*DY); % number per meter square
        PSI = EMBER_LOAD_PER_SQMETER * M_FIREBRAND/1E4; % g/cm2

        IT = round(T_ELMFIRE/DT_WIND);% note_October-2023, round wind velocity  
        IT = min(size(UWIND,1),max(IT,1));
        WS = abs(UWIND(IT,IX))*0.447*COEF_WIND; % m/s
%         IGNITION_CRITERION = PSI*(WS-0.003)*(WS-4.017)+0.188; % WRC
        IGNITION_CRITERION = PSI*(WS+0.073)*(WS-4.111)+0.211; % PTW
%         if EMBER_LOAD_PER_SQMETER>6191.96858183640
%             
%         end
        % fprintf('%d,%.3f\n',IX, IGNITION_CRITERION)
        if IGNITION_CRITERION<=0
            R0 = rand(1);
            fprintf('%.5f, %.5f, %.5f, %.5f, %.5f, %.5f, %.5f, %.5f \n', PSI, WS, abs(UWIND(IT,IX)), COEF_WIND, F, HFT, IGNITION_CRITERION, EMBER_LOAD_PER_SQMETER);
            P_IGN_LOCAL = 1-(1-P_IGN)^(DT_ELMFIRE/T_IGN_LOCAL);
            if R0<=P_IGN_LOCAL
                T_LOCAL_IGNITION(IX)=T_ELMFIRE;
                LOCAL_IGNITION(IX)=true;
                if(IX==7)
                    fprintf('PSI:%.2f pcs/m2, Ignition time: %.2f s\n',PSI*10000/M_FIREBRAND, T_ELMFIRE);
                end
            end
        end
    else
        if EMBER_LOAD>1e-3
            R0 = rand(1);

            P_IGN_LOCAL = 1-(1-P_IGN)^(DT_ELMFIRE/max(T_IGN_LOCAL, 1E-5));
            if R0<=P_IGN_LOCAL
                T_LOCAL_IGNITION(IX)=T_ELMFIRE;
                LOCAL_IGNITION(IX)=true;
            end
        end
    end
end

