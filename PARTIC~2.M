function [N_SPOT_FIRES, IX_SPOT_FIRE, TIME_OF_ARRIVAL_FIREBRANDS, PARTICLE, EMBER_ACCUMULATION_RATE]=...
    PARTICLE_DRIVER_ELMFIRE_LAGRANGIAN( ...
       T_ELMFIRE                 , ...
       DT_SPOTTING_TABLE         , ...
       DT_WIND                   , ...
       NX                        , ...
       XLLCORNER                 , ...
       delX                      , ...
       NUM_EMBERS_PER_TORCH_ELM  , ...
       X0_ELM                    , ... 
       TSTOP_SPOT                , ... 
       PIGN                      , ...
       PHIP                      , ...
       MIN_SPOTTING_DISTANCE     , ...
       MAX_SPOTTING_DISTANCE     , ...
       SIGMA_DIST                , ...
       MU_DIST                   , ...
       SPOTTING_DISTRIBUTION_TYPE, ...
       N_SPOT_FIRES              , ...
       PARTICLE                  , ...
       SPOTTING_TIME_TABLE_LENGTH, ...
       EMBER_ACCUMULATION_RATE   , ...
       PHYSICAL_EMBER_NUMBER     , ...
       N_PER_NUMER_EMBER         , ...
       IX_SPOT_FIRE              , ...
       TIME_OF_ARRIVAL_FIREBRANDS, ...
       U_wind                    , ...
       EPS)  
if (SPOTTING_DISTRIBUTION_TYPE==2)
    % Definition of X_max - PDF(k_max)<1e-3
    X_MAX = logninv(1-EPS,MU_DIST,SIGMA_DIST);
    X_MAX = floor(X_MAX/delX)*delX;
end
X0 = X0_ELM;
TSTOP = TSTOP_SPOT;   % Stop time 
UWIND = U_wind*0.447; % m/s

if(SPOTTING_DISTRIBUTION_TYPE == 6) % FlamMap/FARSITE
    PARTICLE_DIAMETERS = (1:16)/16*2.54e-2; % Ember diameters, m
%     RAND16 = rand(1,16);
%     P_SPOTTING = 1;
%     POSITIVE_EMBERS = find(RAND16<=P_SPOTTING);
    H = 10; % Tree top height according to DBH
    z_f = 48.98; % Typical value for Grand Fir, Diameter at Breast Height (DBH ~ (7.9 in)), used in FlamMap
    t_0 = 6; % Typical value for Grand Fir, Diameter at Breast Height (DBH ~ (7.9 in)) 
    NUM_EMBERS_PER_TORCH_ELM = 1;
%     PARTICLE_DIAMETERS = PARTICLE_DIAMETERS(POSITIVE_EMBERS);
    SPOTTING_DISTANCE_DI = zeros(1,16);
    for i_dp = 1:16
        D_p = PARTICLE_DIAMETERS(i_dp);
        [z_l,z_init,v_0,tau] = FARSITE_SPOTTING(H,z_f,D_p,t_0);
        UWIND_ADJUSTED_1     = UWIND/log((20+1.18*H)/0.43/H);
        SPOTTING_DISTANCE_DI(i_dp) = 4*UWIND_ADJUSTED_1./v_0*(z_init*z_l).^0.5/log(H/z_l).*...
                    ((z_init/z_l).^0.5.*(0.5*log(z_init/z_l)-1)+1);
    end
    MAX_SPOTTING_DISTANCE = max(SPOTTING_DISTANCE_DI);
end

for IEMBER = 1: NUM_EMBERS_PER_TORCH_ELM

    % Get spotting distance
    R0=rand(1);
    if (SPOTTING_DISTRIBUTION_TYPE == 0) % uniform
        SPOTTING_DISTANCE = MIN_SPOTTING_DISTANCE + R0 * (MAX_SPOTTING_DISTANCE - MIN_SPOTTING_DISTANCE);
    elseif(SPOTTING_DISTRIBUTION_TYPE == 3) %Truncated normal (Himoto, discarded);
        SPOTTING_DISTANCE = 100;
    elseif(SPOTTING_DISTRIBUTION_TYPE == 6)
%         D_p = PARTICLE_DIAMETERS(IEMBER);
%         [z_l,z_init,v_0,tau] = FARSITE_SPOTTING(H,z_f,D_p,t_0);
%         UWIND_ADJUSTED_1     = UWIND/log((20+1.18*H)/0.43/H);
%         SPOTTING_DISTANCE = 4*UWIND_ADJUSTED_1./v_0*(z_init*z_l).^0.5/log(H/z_l).*...
%                     ((z_init/z_l).^0.5.*(0.5*log(z_init/z_l)-1)+1);
        SPOTTING_DISTANCE = -log(R0)/5 * MAX_SPOTTING_DISTANCE; 
%         Z = z_init;X_old = 0;
    else
    % These lines are used in original ELMFIRE
        Low = logncdf(0,     MU_DIST, SIGMA_DIST);
        High= logncdf(X_MAX, MU_DIST, SIGMA_DIST);
        R0 = R0*(High-Low)+Low;
        SPOTTING_DISTANCE = logninv(R0, MU_DIST, SIGMA_DIST);
        SPOTTING_DISTANCE = ceil(SPOTTING_DISTANCE/delX)*delX;
    end
    DIST = 0.;

    OFFSET = X0;
    X  = X0 - OFFSET;
    T_ember = T_ELMFIRE;

    IXLAST = 0;
    while(T_ember <= TSTOP && DIST < SPOTTING_DISTANCE )
        IX = ceil((X + OFFSET - XLLCORNER) / delX)+2;
        
        if (IX ~= IXLAST)
            if (IX >= NX-2 || IX < 3)
                T_ember = 9E9; continue
            end
            IT = round(T_ember/DT_WIND);% note_October-2023, round wind velocity  
            IT = min(size(U_wind,1),max(IT,1));
            ws = UWIND(IT,IX);
            DT_ember = delX/abs(ws);
        end
        
        T_ember = T_ember + DT_ember;

        if (abs(ws) <= 1E-6) 
            T_ember=9E9;
        end
        X = X + ws * DT_ember;
        DIST = DIST + ws * DT_ember;
        IXLAST = IX;
    end
    % ember accumulation, new from notes_October-2023
    IX = ceil((X + OFFSET - XLLCORNER) / delX)+2 ; IX = max(IX,3) ; IX = min (IX,NX-2);
    IT_ember = round(T_ember/DT_SPOTTING_TABLE);%
    IT_ember = max(IT_ember,1);IT_ember = min(IT_ember,SPOTTING_TIME_TABLE_LENGTH);
    
    if(PHYSICAL_EMBER_NUMBER)
        SF=N_PER_NUMER_EMBER;
    else
        SF=1;
    end
    
    EMBER_ACCUMULATION_RATE(IT_ember,IX) = EMBER_ACCUMULATION_RATE(IT_ember,IX)+SF;
    
    if (T_ember < 1E9) 
        IX = ceil((X + OFFSET - XLLCORNER) / delX)+2 ; IX = max(IX,3) ; IX = min (IX,NX-2);

        IGNPROB=PIGN;
        
        R0=rand();

        if (IGNPROB > R0)
        % Condition DIST > 1.5*delX is removed, different from original ELMFIRE
            GO = true;
            I1 = max(IX,3   );
            I2 = min(IX,NX-2);
        % Requirment: No spotting ignition for cells around ignited cell,
        % removed
            for I = I1:I2
                if (PHIP(I) < 0.) 
                    GO = false;
                end
            end
            
            if (GO)
                N_SPOT_FIRES = N_SPOT_FIRES + 1;
                IX_SPOT_FIRE(N_SPOT_FIRES) = IX;
                
                N_PARTICLE = size(PARTICLE,1);
                PARTICLE.t_emit(N_PARTICLE+1) = T_ELMFIRE;
                PARTICLE.t_land(N_PARTICLE+1) = T_ember;
                PARTICLE.ix_source(N_PARTICLE+1) = ceil((X0_ELM + OFFSET - XLLCORNER) / delX)+2;
                PARTICLE.ix_target(N_PARTICLE+1) = IX;
                
                if(T_ember<TIME_OF_ARRIVAL_FIREBRANDS(IX))
                    TIME_OF_ARRIVAL_FIREBRANDS(IX) = T_ember;                   
                end
            end
        end
    end
end