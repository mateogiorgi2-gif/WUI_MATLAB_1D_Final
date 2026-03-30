function DT = CALC_CFL(T_ELMFIRE, LIST_TAGGED,DT,DT_WIND, ANALYSIS_CELLSIZE,SIMULATION_DTMAX, FORCE_DT, U_wind)
% Calculation of the CFL number is still based on the Rothermel ROS,
% instead of the wind speed. But it is suggested to make the simulation time
% step controlled by CFL number defined with respect to wind speed
% UMAX = 0.;
IT_H = ceil(T_ELMFIRE/DT_WIND);% note_October-2023, interpolate wind velocity
IT_H = min(size(U_wind,1),IT_H);
IT_L = max(IT_H-1,1);
ws = U_wind(IT_L,:)+(U_wind(IT_H,:)-U_wind(IT_L,:))/DT_WIND*(T_ELMFIRE-IT_L*DT_WIND);

ws = reshape(ws, 1,[]);
UMAX = max(abs(ws))*0.447;
TARGET_CFL = 0.5;

for I = 1:length(LIST_TAGGED)
    U  = abs(LIST_TAGGED(I).UX);
    if (U > UMAX) 
        UMAX = U;
    end
end
CFL = UMAX * DT / ANALYSIS_CELLSIZE;
if (CFL > 0.)
    DT = min(TARGET_CFL * DT / CFL, SIMULATION_DTMAX);
else
    DT = SIMULATION_DTMAX;
end

if(FORCE_DT)
    DT = FORCE_DT;
end

end