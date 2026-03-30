function [TIME_OF_ARRIVAL_FIREBRANDS,EMBER_ACCUMULATION_RATE]=...
    PARTICLE_DRIVER_ELMFIRE_EULERIAN( ...
       T_ELMFIRE                 , ...
       DT_SPOTTING_TABLE         , ...
       NX                        , ...
       XLLCORNER                 , ...
       delX                      , ...
       X0_ELM                    , ... 
       TSTOP_SPOT                , ... 
       SIGMA_DIST                , ...
       MU_DIST                   , ...
       SPOTTING_DISTRIBUTION_TYPE, ...
       N_EMBER_FROM_SOURCE       , ...
       TIME_OF_ARRIVAL_FIREBRANDS, ...
       SPOTTING_TIME_TABLE_LENGTH, ...
       EMBER_ACCUMULATION_RATE   , ...
       U_wind                    , ...
       DT_WIND                   , ...
       EPS                       , ...
       BLDG_ID)  

if (SPOTTING_DISTRIBUTION_TYPE==2 || SPOTTING_DISTRIBUTION_TYPE==3)
    % Definition of X_max - CDF(k_max)=0.99 by default
    X_MAX = logninv(1-EPS,MU_DIST,SIGMA_DIST);
    X_MAX = round(X_MAX/delX)*delX;
end
% fprintf("%.2f, %d, %.2f; \n", T_ELMFIRE, X0_ELM, N_EMBER_FROM_SOURCE);
X0 = X0_ELM;
TSTOP = TSTOP_SPOT;   % Stop time 
UWIND = U_wind*0.447; % m/s

HIGH_CDF = 0.5 * (1 + erf((log(X_MAX)-MU_DIST) / sqrt(2)/SIGMA_DIST));
LOW_CDF = 0.5 * (1 + erf((log(1e-3)-MU_DIST) / sqrt(2)/SIGMA_DIST));
NORM_FACTOR = HIGH_CDF-LOW_CDF;

DIST = 0.;
% P_LAND_ALL = 0;

OFFSET = 0;
X  = X0 - OFFSET;
T_ember = T_ELMFIRE;

DIST_OLD = DIST;
IX = ceil((X + OFFSET - XLLCORNER) / delX)+2;
ORIGIN_BLDG_ID = BLDG_ID(IX);
iter = 0;
while(T_ember <= TSTOP && DIST < X_MAX )
    iter = iter+1;

    IT_H = ceil(T_ember/DT_WIND);% note_October-2023, interpolate wind velocity
    IT_H = min(size(UWIND,1),IT_H);
    IT_L = max(IT_H-1,1);
    ws = UWIND(IT_L,IX)+(UWIND(IT_H,IX)-UWIND(IT_L,IX))/DT_WIND*(T_ember-IT_L*DT_WIND);

    DT_ember = delX/abs(ws);
    T_ember = T_ember + DT_ember;
    
    if (IX>NX)
        break
    end
    
    if (abs(UWIND(IX)) <= 1E-6) 
        T_ember=9E9;
    end
    if ws>=0
        norm_wind = 1;
    else
        norm_wind = -1;
    end
    X = X + delX*norm_wind;
    DIST = DIST + delX*norm_wind;
    
    IX = round((X + OFFSET - XLLCORNER) / delX)+2;
    X = (IX-2)*delX;
    if IX > size(UWIND,2)-2
        break
    end
    
    % ember accumulation, new from notes_October-2023
    % Disable self-generated firebrand accumulation
    HIGH_CDF = 0.5 * (1 + erf((log(DIST)-MU_DIST) / sqrt(2)/SIGMA_DIST));
    LOW_CDF = 0.5 * (1 + erf((log(DIST_OLD)-MU_DIST) / sqrt(2)/SIGMA_DIST));
    
    P_LAND =  (HIGH_CDF-LOW_CDF)/NORM_FACTOR;

    DIST_OLD = DIST;
    if(T_ember<TIME_OF_ARRIVAL_FIREBRANDS(IX))
        TIME_OF_ARRIVAL_FIREBRANDS(IX) = T_ember;
    end

    IT_ember = round(T_ember/DT_SPOTTING_TABLE);
    IT_ember = max(IT_ember,1);IT_ember=min(IT_ember, SPOTTING_TIME_TABLE_LENGTH);

    if BLDG_ID(IX)==ORIGIN_BLDG_ID && BLDG_ID(IX)~=0
        continue        
    end
    
    % fprintf('%d, %.6f, %.2f; \n', IX, P_LAND, N_EMBER_FROM_SOURCE)
    EMBER_ACCUMULATION_RATE(IT_ember,IX) = ...
                EMBER_ACCUMULATION_RATE(IT_ember,IX)+N_EMBER_FROM_SOURCE*P_LAND;
    
    
end

end