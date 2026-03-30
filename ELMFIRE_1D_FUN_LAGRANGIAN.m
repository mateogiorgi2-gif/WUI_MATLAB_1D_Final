% fuelmap is defined outside
function [PARTICLE,LIST_TAGGED,PHIP,TIME_OF_ARRIVAL_FIREBRANDS, TIME_OF_ARRIVAL, EMBER_ACCUMULATION_RATE]=ELMFIRE_1D_FUN_LAGRANGIAN(...
        FORCE_RESIDENCE_TIME                    ,...
        SURFACE_SPREAD_ON                       ,...
        FUEL_MODEL_TABLE_2D                     ,...        
        U_wind                                  ,...
        DT_WIND                                 ,...
        a_0                                     ,...
        d                                       ,...
        f_b                                     ,...
        FuelMap                                 ,...
        M1                                      ,...
        M10                                     ,...
        M100                                    ,...
        MLH                                     ,...
        MLW                                     ,...
        FOLIAR_MOISTURE_CONTENT                 ,...
        CC                                      ,...
        CH                                      ,...
        CBD                                     ,...
        CBH                                     ,...
        CROWN_FIRE_SPREAD_RATE_LIMIT            ,...
        CRITICAL_CANOPY_COVER                   ,...
        CROWN_FIRE_MODEL                        ,...
        ENABLE_SPOTTING                         ,...
        SPOTTING_DISTRIBUTION_TYPE              ,...
        PHYSICAL_EMBER_NUMBER                   ,...
        N_PER_NUMER_EMBER                       ,... 
        GR_PER_MW_UB                            ,...
        GR_PER_MW_WL                            ,...
        CRITICAL_SPOTTING_FIRELINE_INTENSITY    ,...
        PIGN                                    ,...
        T_IGN_LOCAL                             ,...
        T_GROW                                  ,...
        USE_SIMPLE_IGNITION                     ,...
        SURFACE_FIRE_SPOTTING_PERCENT           ,...
        MIN_SPOTTING_DISTANCE                   ,...
        MAX_SPOTTING_DISTANCE                   ,...
        DT_SPOTTING_TABLE                       ,...
        SimuTime                                ,...
        delT                                    ,...
        delX                                    ,...
        SimuRegion                              ,...
        Ignition                                ,...
        BANDTHICKNESS                           ,...
        EPS_MAX                                 ,...
        I_SIMU                                  ,...
        FORCE_DT                                ,...
        EMBER_TRAVEL_BY_WIND                    ,...
        STRUCT_OCCUPANCY                        ,...
        WRITE_ACTIVE_EMITTING_CELLS             ,...
        RES_DIR)

% Solver for 1-D fire propagation test, coupling with Rothermel model, 
% Hamada model and  various firebrand model

%% Model Initializing

SimuMap = [0,0,SimuRegion(1):delX:SimuRegion(2),0,0];
NX      = length(SimuMap);

if length(U_wind)==1
    U_wind = zeros(size(SimuMap))+U_wind;
end

M1     = zeros(size(SimuMap))+M1;
M10    = zeros(size(SimuMap))+M10;
M100   = zeros(size(SimuMap))+M100;

CC     = zeros(size(SimuMap))+CC;
CH     = zeros(size(SimuMap))+CH;
CBD     = zeros(size(SimuMap))+CBD;
CBH     = zeros(size(SimuMap))+CBH;
SURFACE_FIRE_SPOTTING_PERCENT=SURFACE_FIRE_SPOTTING_PERCENT+zeros([1,256]);

T_IGN = 0.0;
IX_IGN = ceil(Ignition/delX)+2;IX_IGN = max(3,IX_IGN);IX_IGN=min(NX-2,IX_IGN);

PHIP = ones(size(SimuMap));
PHIP = PHIP+(0.5-rand(size(PHIP)))*1e-4;
PHIP([1,2,end-1,end]) = -1;
PHIP(IX_IGN) = -1; 
PHIP_OLD = PHIP;
ACTIVE_CELLS   = zeros(size(SimuMap));
SURFACE_FIRE   = zeros(size(SimuMap));
SPOT_FIRE      = zeros(size(SimuMap));
TIME_OF_ARRIVAL= zeros(size(SimuMap))-1;

T = 0;

NUM_EVERTAGGED = 0;
TAGGED         = zeros(size(SimuMap));
EVERTAGGED     = zeros(size(SimuMap));

EVERTAGGED_IX   = zeros([1 10000]);
ALREADY_IGNITED = zeros([1 10000]);
IX_TO_TAG       = zeros([1 10000]);

RCELLSIZE       = 1. / delX;
HALFRCELLSIZE   = 1./(2*delX);
NUM_IGNITIONS = 1;

LIST_TAGGED=[];
DT = delT;

MAX_LOW = 8;
I = 2:100001;
WSMFEFF=(I-1) * 0.1;
LOW_FROM_WSMFEFF = [1,min( 0.936*exp(0.2566*WSMFEFF*60./5280.) + ...
  0.461*exp(-0.1548*WSMFEFF*60.0/5280.) - 0.397, MAX_LOW)];

I = 1002:20001;
LOW = (I-1) * 0.001;
BOH_FROM_LOW = [ones([1,1001]),1.0 ./ ((LOW + sqrt(LOW.*LOW - 1.0)) ./...
  (LOW - sqrt(LOW.*LOW -1.0)))];

WAF=CALC_WIND_ADJUSTMENT_FACTOR_EVERYWHERE(CC, CH, FuelMap, FUEL_MODEL_TABLE_2D, NX);

% Ember ignition time correction
TIME_OF_ARRIVAL_FIREBRANDS = zeros(size(SimuMap))+9999;
T_LOCAL_IGNITION = zeros(size(SimuMap))+1E5;
LOCAL_IGNITION = zeros(size(SimuMap));
SPOT_IGNITION = zeros(size(SimuMap));

SPOTTING_TIME_TABLE_LENGTH = length(T:DT_SPOTTING_TABLE:SimuTime);
EMBER_ACCUMULATION_RATE = zeros(SPOTTING_TIME_TABLE_LENGTH, length(PHIP));
                    
PARTICLE=table([],[],[],[],'VariableNames',{'t_emit','t_land','ix_source','ix_target'});

%%
% Generate new folder, containing all outputs, free from covering previous
% results.

PROP_LOG_DIR=strcat(RES_DIR,'/prop_log');
if(~exist(PROP_LOG_DIR,'dir'))
    mkdir(PROP_LOG_DIR)
end

log_bin=[PROP_LOG_DIR,sprintf('/prop_log_%03d.bin',I_SIMU)];
active_bin=[PROP_LOG_DIR,sprintf('/active_log_%03d.bin',I_SIMU)];

if(~exist(log_bin,'file'))
    FileID1=fopen(log_bin,'w');
else
    FileID1=fopen(log_bin,'a');
end

if(~exist(active_bin,'file'))
    FileID2=fopen(active_bin,'w');
else
    FileID2=fopen(active_bin,'a');
end
T_OLD=T;
while(T < SimuTime)
    
    VAR_TO_WRITE1=double([T,PHIP]);
    fwrite(FileID1,VAR_TO_WRITE1,'double');

    if WRITE_ACTIVE_EMITTING_CELLS
        VAR_TO_WRITE2=double([T,ACTIVE_CELLS]);
        fwrite(FileID2,VAR_TO_WRITE2,'double');
    end
    
    ACTIVE_CELLS=zeros(size(SimuMap));
    T = T + DT;
    if (NUM_IGNITIONS > 0) 
        for I = 1:NUM_IGNITIONS
            if (ALREADY_IGNITED(I)) 
                PHIP    (IX_IGN) = -1.0;
                PHIP_OLD(IX_IGN) = -1.0;
                continue
            end
            if (T >= T_IGN(I)) 
                ALREADY_IGNITED(I) = true;
                IXLOC  = IX_IGN;
                [LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX] =...
                    TAG_BAND(NX, IXLOC, T, LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX, BANDTHICKNESS, ...
                    FuelMap, FOLIAR_MOISTURE_CONTENT, M1, M10, M100, MLH, MLW, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND);
                PHIP    (IX_IGN) = -1.0;
                PHIP_OLD(IX_IGN) = -1.0;
            end
        end
    end
    PHIP    (FuelMap==92) = -1.0;
    PHIP_OLD(FuelMap==92) = -1.0;
    
    LIST_TAGGED = SURFACE_SPREAD_RATE(LIST_TAGGED,FUEL_MODEL_TABLE_2D);
    if(CROWN_FIRE_MODEL > 0)
        LIST_TAGGED = CROWN_SPREAD_RATE(LIST_TAGGED, CBD, CC, CH, CBH, CROWN_FIRE_SPREAD_RATE_LIMIT, CRITICAL_CANOPY_COVER);
    end
    
    for ISTEP=1:2
        
        [LIST_TAGGED, PHIP_OLD] = CALC_NORMAL_VECTORS(ISTEP, LIST_TAGGED,HALFRCELLSIZE, PHIP, PHIP_OLD);
        
        LIST_TAGGED = UX_AND_UY_ELLIPTICAL(LIST_TAGGED,ISTEP,SURFACE_FIRE, FUEL_MODEL_TABLE_2D, ...
                                            1.0, LOW_FROM_WSMFEFF, BOH_FROM_LOW,...
                                            U_wind, a_0, d, f_b, SURFACE_SPREAD_ON, ...
                                            T, delX, DT_WIND);
                                        
        if(ISTEP==1)
            DT = CALC_CFL(T, LIST_TAGGED,DT,DT_WIND, delX, delT, FORCE_DT, U_wind);
        end
        LIST_TAGGED=LIMIT_GRADIENTS(LIST_TAGGED,PHIP,RCELLSIZE);
        PHIP=RK2_INTEGRATE(LIST_TAGGED,DT,ISTEP,PHIP,PHIP_OLD);
    end
    % Find newly-burned cells and call spotting:
    N_TO_TAG = 0;
    
    N_SPOT_FIRES = 0;
    IX_SPOT_FIRE = [];
    
    C = LIST_TAGGED;
    LIST_LENGTH = length(LIST_TAGGED);

    for I = 1:LIST_LENGTH
        IX = C(I).IX;
        
        if (PHIP(IX) <= 0. && SURFACE_FIRE(IX) == 0 )
            C(I).BURNED      = true;
            SURFACE_FIRE   (IX) = 1;
            if TIME_OF_ARRIVAL(IX)<0
                TIME_OF_ARRIVAL(IX) = T;
            end
            C(I).TIME_OF_ARRIVAL  = TIME_OF_ARRIVAL(IX);

            N_TO_TAG = N_TO_TAG + 1;
            IX_TO_TAG(N_TO_TAG) = IX;
            
        end
        
        % -----------------Spotting during Residence Time-----------------%
        if (ENABLE_SPOTTING) 
            FUEL_INDEX = max(C(I).IFBFM,1);FUEL_INDEX = min(FUEL_INDEX,256);
            FMT=FUEL_MODEL_TABLE_2D(FUEL_INDEX,30);
            FMT=cell2mat(FMT);
            if FORCE_RESIDENCE_TIME
                RES_TIME=FMT.TAU; % forced residence time, s
            else
                RES_TIME = C(I).RESIDENCE_TIME_INCELL; % residence time, s
            end
            
            BURN_TIME=T-TIME_OF_ARRIVAL(IX);

            % Criteria: emitting delay is added for structural fires
            SPOTTING_PASS = (PHIP(IX)<=0 && BURN_TIME<=RES_TIME);
            
            if(SPOTTING_PASS)
               
                CALL_SPOTTING = false;
                if PHYSICAL_EMBER_NUMBER
%                     N_EMBER = EMBER_NUMBER_PER_CELL(FUEL_INDEX, FMT, FOLIAR_MOISTURE_CONTENT, U_wind(IX), C(I).AF, delX);
%                     N_NUMER_EMBER = N_EMBER/N_PER_NUMER_EMBER;
%                     TRUE_GR = N_NUMER_EMBER/RES_TIME*DT;
                    N_EMBER = EMBER_NUMBER_PER_CELL(FUEL_INDEX,C(I), delX, a_0, GR_PER_MW_UB, GR_PER_MW_WL)/N_PER_NUMER_EMBER;
                else
                    N_EMBER = N_PER_NUMER_EMBER; % User-define numerical particle generation rate, pcs/s
                end
                TRUE_GR = N_EMBER*DT;
                SPOT_FREQ = min(1,TRUE_GR);
                if (C(I).FLIN_SURFACE >= CRITICAL_SPOTTING_FIRELINE_INTENSITY)
                    R0=rand(1);
                    FUEL_INDEX = max(FuelMap(C(I).IX),1);FUEL_INDEX = min(FUEL_INDEX,256);
                    if (R0 < 0.01*SURFACE_FIRE_SPOTTING_PERCENT(FUEL_INDEX)*SPOT_FREQ) 
                        CALL_SPOTTING = true;
                    end
                end

                if (CALL_SPOTTING)
                    ACTIVE_CELLS(IX)=1;
                    % Ember ignition time correction
                    if(TRUE_GR>=1)
                        RESIDUAL = mod(TRUE_GR,1);
                        EMBER_RES = 0;R0=rand(1);
                        if (R0 < RESIDUAL) 
                            EMBER_RES = 1;
                        end
                        NEMBERS_CURRENT=floor(TRUE_GR)+EMBER_RES; % embers/cell/torch
                    else
                        NEMBERS_CURRENT=1; % embers/cell/torch
                    end
                    
                    [N_SPOT_FIRES, IX_SPOT_FIRE, TIME_OF_ARRIVAL_FIREBRANDS, PARTICLE, EMBER_ACCUMULATION_RATE]=....
                        SPOTTING_LARANGIAN(T, DT_SPOTTING_TABLE, DT_WIND,IX,U_wind,C(I).FLIN_SURFACE,N_SPOT_FIRES, ...
                           SPOTTING_DISTRIBUTION_TYPE, NEMBERS_CURRENT,NX,0, delX,SimuTime, PIGN(IX), PHIP, ...
                           MIN_SPOTTING_DISTANCE, MAX_SPOTTING_DISTANCE,IX_SPOT_FIRE, TIME_OF_ARRIVAL_FIREBRANDS, ...
                           EPS_MAX, PARTICLE, SPOTTING_TIME_TABLE_LENGTH, N_PER_NUMER_EMBER, EMBER_ACCUMULATION_RATE,...
                           PHYSICAL_EMBER_NUMBER);
                end
            end 
        end
        % -----------------End of Spotting during Residence Time-----------------%
    end
    LIST_TAGGED=C;
    
    for I = 1: N_TO_TAG
        IXLOC=IX_TO_TAG(I);
        
        [LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX] =...
        TAG_BAND(NX, IXLOC, T, LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX, BANDTHICKNESS, ...
                FuelMap, FOLIAR_MOISTURE_CONTENT, M1, M10, M100, MLH, MLW, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND);
    end

    if(~EMBER_TRAVEL_BY_WIND)
%--------------------------ELMFIRE_MAT1D_0.1.7, Non-flying time-----------------------------%
        PHIP(SPOT_IGNITION==1)     = -1.0;
        PHIP_OLD(SPOT_IGNITION==1) = -1.0;
        for I = 1:N_SPOT_FIRES
            IX = IX_SPOT_FIRE(I);

            if (IX)
                if (SURFACE_FIRE(IX) <= 0)
                    IXLOC = IX;
                    [LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX] =...
                        TAG_BAND(NX, IXLOC, T, LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX, BANDTHICKNESS, ...
                                FuelMap, FOLIAR_MOISTURE_CONTENT, M1, M10, M100, MLH, MLW, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND);
                    SPOT_IGNITION(IX)   = 1;
                    if(PHIP_OLD(IX)>0 )
                        PHIP(IX)            = -1;
                        PHIP_OLD(IX)        = -1;
                    end
                end
            end
        end

%--------------------------END OF ELMFIRE_MAT1D_0.1.7-----------------------------%
    else
%--------------------------BEGIN OF SPOTTING IGNITION - Flytime Counted---------------------------%

        if(ENABLE_SPOTTING)
            IND_IGNITED=find(SPOT_FIRE == 1);
            IND_UNIGNITED = find(PHIP>=0);
            PHIP(IND_IGNITED)     = -1.0;
            PHIP_OLD(IND_IGNITED) = -1.0;
            
            for IX = IND_UNIGNITED
                % Ignition by accumulating firebrands
                if(PIGN(IX)~=1)
                    EMBER_ACCUMULATED = EMBER_ACCUMULATION_RATE(:,IX);

                    if ~USE_SIMPLE_IGNITION
                        T_IGN_LOCAL = 42;
                        if FuelMap(IX) == 91
                            T_GROW = 300;
                        else
                            T_GROW = 150;
                        end
                    end
                    FUEL_INDEX = max(FuelMap(IX),1);FUEL_INDEX = min(FUEL_INDEX,256);
                    FMT=FUEL_MODEL_TABLE_2D(FUEL_INDEX,30);
                    FMT=cell2mat(FMT);
                    FUEL_BED_HEIGHT=FMT.DELTA;
                    [T_LOCAL_IGNITION,LOCAL_IGNITION] = SPOTTING_IGNITION_CONDITION(T+DT, T_IGN_LOCAL, IX, delX, EMBER_ACCUMULATED(IX), U_wind, ...
                                      T_LOCAL_IGNITION,LOCAL_IGNITION, DT, DT_WIND, USE_SIMPLE_IGNITION, PIGN(IX),CC, CH, FUEL_BED_HEIGHT, a_0);  
                                            
                    if T + DT - T_LOCAL_IGNITION(IX)>=T_GROW
                        PASS = true;
                    else
                        PASS = false;
                    end
                else
                    % Ignition by arrival
                    if T + DT - TIME_OF_ARRIVAL_FIREBRANDS(IX)>=0
                        PASS = true;
                    else
                        PASS = false;
                    end
                end
                
                if PASS
                    [LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX] =...
                    TAG_BAND(NX, IX, T, LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX, BANDTHICKNESS, ...
                        FuelMap, FOLIAR_MOISTURE_CONTENT, M1, M10, M100, MLH, MLW, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND);
                    PHIP(IX)      = -1;
                    PHIP_OLD(IX)  = -1;
                    SPOT_FIRE(IX) = 1;
                else % Ignition the whole structure simultaneously
                    if FuelMap(IX)==91
                        if FuelMap(IX-1) == 91 && PHIP(IX-1)<0
                            [LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX] =...
                            TAG_BAND(NX, IX, T, LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX, BANDTHICKNESS, ...
                                FuelMap, FOLIAR_MOISTURE_CONTENT, M1, M10, M100, MLH, MLW, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND);
                            PHIP(IX)      = -1;
                            PHIP_OLD(IX)  = -1;
                            SPOT_FIRE(IX) = 1;
                        end
                        if FuelMap(IX+1) == 91 && PHIP(IX+1)<0
                            [LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX] =...
                            TAG_BAND(NX, IX, T, LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX, BANDTHICKNESS, ...
                                FuelMap, FOLIAR_MOISTURE_CONTENT, M1, M10, M100, MLH, MLW, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND);
                            PHIP(IX)      = -1;
                            PHIP_OLD(IX)  = -1;
                            SPOT_FIRE(IX) = 1;
                        end
                    end % Ignition the whole structure simultaneously
                end
            end
        end
%--------------------------END OF SPOTTING IGNITION - Flytime Counted-------------------------------%     
    end
%  
%     if(mod(ITIMESTEP,UNTAG_CELLS_TIMESTEP_INTERVAL) == 0 && length(LIST_TAGGED) > 100)
%         UNTAG_CELLS(NX,NY,TIME_OF_ARRIVAL,T,SURFACE_FIRE,DT)
%     end
    
    % if(max(PHIP)<0)
    %     fprintf('Simu No. %d, Time: %.2f s, %.1f %% Finished! \n',I_SIMU,T,100);
    %     break
    % end
    if((T-T_OLD)/SimuTime*100>=10)
        fprintf('Simu No. %d, Time: %.2f s, %.1f %% Finished! \n',I_SIMU,T,T/SimuTime*100);
        T_OLD = T;
    end
end
fprintf('Done! \n');
fclose(FileID1);
if WRITE_ACTIVE_EMITTING_CELLS
    fclose(FileID2);
end

end
