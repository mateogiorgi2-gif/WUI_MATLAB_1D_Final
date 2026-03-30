function DL2 = APPEND(DL2, IX, IS_LISTBURNED, T, FuelMap, FOLIAR_MOISTURE_CONTENT, ...
                M1, M10, M100, MLH, MLW, SLP, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND)
CONVERSION_FACTOR = 5280./60.;
%     IT = round(T/DT_WIND);% note_October-2023, round wind velocity  
%     ws = UWIND(IT,IX);
IT_H = ceil(T/DT_WIND);% note_October-2023, interpolate wind velocity
IT_H = min(size(U_wind,1),IT_H);
IT_L = max(IT_H-1,1);
ws = U_wind(IT_L,IX)+(U_wind(IT_H,IX)-U_wind(IT_L,IX))/DT_WIND*(T-IT_L*DT_WIND);
% If the list is empty
if(isempty(DL2))
    DL2 = SIMU_VAR_INIT();
    DL2.IX         =  IX;
    DL2.TIME_ADDED =  T;
    DL2.IFBFM   =  FuelMap(IX);
    DL2.M1      =  M1(IX);
    DL2.M10     =  M10(IX);
    DL2.M100    =  M100(IX);
    DL2.MLH     =  MLH;
    DL2.MLW     =  MLW;
    DL2.TANSLP2 =  tan(SLP);
    DL2.WSMF    =  ws * WAF(DL2.IX) * CONVERSION_FACTOR;
    DL2.WS20_NOW=  ws;
    
    DL2.HPUA_CANOPY = 0;
    DL2.FMC = FOLIAR_MOISTURE_CONTENT;
    DL2.CROWN_FIRE = 0;
    DL2.PHIW_CROWN = 0;
    DL2.CRITICAL_FLIN = 0;
    DL2.AF = STRUCT_OCCUPANCY(IX); % Occupancy of structure, Structure area/Cell area
    DL2.TR = 0; % Residence time,
    DL2.RESIDENCE_TIME_INCELL=0; % residence time, s
    
else
    LEN=length(DL2)+1;
    % Add new element ot the end
    DL2(LEN)            =  DL2(1);
    DL2(LEN).IX         =  IX;
    DL2(LEN).TIME_ADDED =  T;

    if (~ IS_LISTBURNED)
        DL2(LEN).IFBFM   =  FuelMap(IX);
        DL2(LEN).TANSLP2 =  tan(SLP);
        DL2(LEN).M1      =  M1(IX);
        DL2(LEN).M10     =  M10(IX);
        DL2(LEN).M100    =  M100(IX);
        DL2(LEN).MLH     =  MLH;
        DL2(LEN).MLW     =  MLW;
        DL2(LEN).TANSLP2 =  tan(SLP);
        DL2(LEN).WSMF    =  ws * WAF(IX) * CONVERSION_FACTOR;
        DL2(LEN).WS20_NOW=  ws;
        DL2(LEN).AF = STRUCT_OCCUPANCY(IX); % Occupancy of structure, Structure area/Cell area
        DL2(LEN).TR = 0; 
        DL2(LEN).RESIDENCE_TIME_INCELL=0; % residence time, s
    end
end
   
end