% fuelmap is defined outside
function [LIST_TAGGED,PHIP,TIME_OF_ARRIVAL_FIREBRANDS, EMBER_ACCUMULATION_RATE, TIME_OF_ARRIVAL]=ELMFIRE_1D_FUN_EULERIAN(...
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
        SURFACE_FIRE_SPOTTING_PERCENT           ,...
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
        DT_SPOTTING_TABLE                       ,...
        WRITE_ACTIVE_EMITTING_CELLS             ,...
        RES_DIR                                 ,...
        USE_SIMPLE_IGNITION                     ,...
        RESTART                                 ,...
        DT_RESTART)

% Solver for 1-D fire propagation test, coupling with Rothermel model, 
% Hamada model and  various firebrand model
%% Model Initializing
% profile on
SimuMap = [0,0,SimuRegion(1):delX:SimuRegion(2),0,0];
NX      = length(SimuMap);

if isscalar(U_wind)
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

IX_IGN = ceil(Ignition/delX)+2;IX_IGN = max(3,IX_IGN);IX_IGN=min(NX-2,IX_IGN);
IX_IGN = unique(IX_IGN);
T_IGN = zeros(size(IX_IGN));

PHIP = ones(size(SimuMap));
PHIP = PHIP+(0.5-rand(size(PHIP)))*1e-4;
PHIP([1,2,end-1,end]) = -1;
PHIP(IX_IGN) = -1; 
PHIP_OLD = PHIP;
ACTIVE_CELLS   = zeros(size(SimuMap));
HRRPUL_TRANSIENT = zeros(size(SimuMap)); % 
SURFACE_FIRE   = zeros(size(SimuMap));
SPOT_FIRE      = zeros(size(SimuMap));
TIME_OF_ARRIVAL= zeros(size(SimuMap))-1;
BLDG_ID = zeros(size(SimuMap));

T = 0;

NUM_EVERTAGGED = 0;
TAGGED         = zeros(size(SimuMap));
EVERTAGGED     = zeros(size(SimuMap));

EVERTAGGED_IX   = zeros([1 10000]);
ALREADY_IGNITED = zeros([1 10000]);
IX_TO_TAG       = zeros([1 10000]);

RCELLSIZE       = 1. / delX;
HALFRCELLSIZE   = 1./(2*delX);
NUM_IGNITIONS = length(IX_IGN);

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

SPOTTING_TIME_TABLE_LENGTH = length(T:DT_SPOTTING_TABLE:SimuTime);
EMBER_ACCUMULATION_RATE = zeros(SPOTTING_TIME_TABLE_LENGTH, length(PHIP));
LAST_SPOTTING=zeros(size(SimuMap));

% Generate Corrected Wind Profile
WS = zeros(size(U_wind));
for I_WINDTIME = 1:size(U_wind,1)
    for I_CELL=1:length(CC)
        CC_LOCAL=CC(I_CELL);
        CH_LOCAL=CH(I_CELL);

        if (CC_LOCAL > 1E-4 && CH_LOCAL > 1E-4)  %Canopy is present
            HFT = CH_LOCAL / 0.3048 ;
            F = CC_LOCAL / 3. ;%Same as BEHAVE
        else %Canopy is not present
            FUEL_INDEX = max(FuelMap(I_CELL),1);FUEL_INDEX = min(FUEL_INDEX,256);
            FMT=FUEL_MODEL_TABLE_2D(FUEL_INDEX,30);
            % FMT=cell2mat(FMT);
            FUEL_BED_HEIGHT=FMT{1}.DELTA;
            HFT = FUEL_BED_HEIGHT;
            F = 1;%Same as BEHAVE
        end
        NUMER = 20. + 0.36*HFT;
        DENOM = 0.13 * HFT;
        UHOU20PH = 1. / log(NUMER/DENOM);
        UCOUH = 0.555 / sqrt(F * HFT);
        COEF_WIND = UHOU20PH * UCOUH;
        WS(I_WINDTIME,I_CELL) = abs(U_wind(I_WINDTIME,I_CELL))*0.447*COEF_WIND; % m/s
    end
end

% if(delX<=a_0)
%     DY=a_0;
% else
%     DY=delX;
% end
DY=delX;
%%
% Generate new folder, containing all outputs, free from covering previous
% results.

PROP_LOG_DIR=strcat(RES_DIR,'/prop_log');
if(~exist(PROP_LOG_DIR,'dir'))
    mkdir(PROP_LOG_DIR)
end

T_OLD=T;
T_OLD_RESTART = T;
if(RESTART)
    if exist([RES_DIR,sprintf('/restart_%03d.mat',I_SIMU)],'file')
        load([RES_DIR,sprintf('/restart_%03d.mat',I_SIMU)]);
    else
        fprintf('Restart file missing! \n');
        return
    end
end

log_bin=[PROP_LOG_DIR,sprintf('/prop_log_%03d.bin',I_SIMU)];
active_bin=[PROP_LOG_DIR,sprintf('/active_log_%03d.bin',I_SIMU)];
hrrpul_bin=[PROP_LOG_DIR,sprintf('/hrrpul_log_%03d.bin',I_SIMU)];

if(~exist(log_bin,'file'))
    FileID1=fopen(log_bin,'w');
else
    FileID1=fopen(log_bin,'a');
end

if WRITE_ACTIVE_EMITTING_CELLS
    if(~exist(active_bin,'file'))
        FileID2=fopen(active_bin,'w');
    else
        FileID2=fopen(active_bin,'a');
    end

    if(~exist(hrrpul_bin,'file'))
        FileID3=fopen(hrrpul_bin,'w');
    else
        FileID3=fopen(hrrpul_bin,'a');
    end
end
T_LAST_CALL=0;
while(T < SimuTime)

    VAR_TO_WRITE1=double([T,PHIP]);
    fwrite(FileID1,VAR_TO_WRITE1,'double');
    
    if WRITE_ACTIVE_EMITTING_CELLS
        VAR_TO_WRITE2=double([T,ACTIVE_CELLS]);
        fwrite(FileID2,VAR_TO_WRITE2,'double');

        VAR_TO_WRITE3=double([T,HRRPUL_TRANSIENT]);
        fwrite(FileID3,VAR_TO_WRITE3,'double');
    end
    
    ACTIVE_CELLS=zeros(size(SimuMap));
    HRRPUL_TRANSIENT= zeros(size(SimuMap));
    T = T + DT;
    if (NUM_IGNITIONS > 0) 
        for I = 1:NUM_IGNITIONS
            if (ALREADY_IGNITED(I)) 
                PHIP    (IX_IGN(I)) = -1.0;
                PHIP_OLD(IX_IGN(I)) = -1.0;
                continue
            end
            if (T >= T_IGN(I)) 
                ALREADY_IGNITED(I) = true;
                IXLOC  = IX_IGN(I);
                [LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX] =...
                    TAG_BAND(NX, IXLOC, T, LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX, BANDTHICKNESS, ...
                    FuelMap, FOLIAR_MOISTURE_CONTENT, M1, M10, M100, MLH, MLW, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND);
                PHIP    (IXLOC) = -1.0;
                PHIP_OLD(IXLOC) = -1.0;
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
            
            % if FuelMap(IX)==91
            %     NCELL_PER_BLDG=a_0/delX;
            % else
            %     NCELL_PER_BLDG=1;
            % end
            % C(I).NCELL_PER_BLDG = NCELL_PER_BLDG;
            N_TO_TAG = N_TO_TAG + 1;
            IX_TO_TAG(N_TO_TAG) = IX;
            
        end
        
        % -----------------Spotting during Residence Time-----------------%
        if (ENABLE_SPOTTING) 
            FUEL_INDEX = max(C(I).IFBFM,1);FUEL_INDEX = min(FUEL_INDEX,256);
            FMT=FUEL_MODEL_TABLE_2D(FUEL_INDEX,30);
            % FMT=cell2mat(FMT);
            if FORCE_RESIDENCE_TIME
                RES_TIME= FMT{1}.TAU; % forced residence time, s
            else
                RES_TIME = C(I).RESIDENCE_TIME_INCELL; % residence time, s
            end
            BURN_TIME=T+DT-TIME_OF_ARRIVAL(IX);

            % Criteria: emitting delay is added for structural fires
            SPOTTING_PASS = (PHIP(IX)<=0 && BURN_TIME<=RES_TIME);
            if BURN_TIME>RES_TIME && abs(BURN_TIME-RES_TIME)>1e-3
                if (BURN_TIME-RES_TIME)<DT
                    SPOTTING_PASS = (PHIP(IX)<=0);
                    T_LAST_SPOTTING = RES_TIME-(BURN_TIME-DT);
                    LAST_SPOTTING(IX)=true;
                end
            end
            if RES_TIME<DT
                if (BURN_TIME-RES_TIME)<=DT && abs(BURN_TIME-RES_TIME)>1e-3
                    SPOTTING_PASS = (PHIP(IX)<=0);
                    T_LAST_SPOTTING = RES_TIME;
                    LAST_SPOTTING(IX)=true;
                end
            end
        
            if(SPOTTING_PASS)
               
                CALL_SPOTTING = false;
                if PHYSICAL_EMBER_NUMBER
%                     IT_H = ceil(T/DT_WIND);% note_October-2023, interpolate wind velocity
%                     IT_H = min(size(U_wind,1),IT_H);
%                     IT_L = max(IT_H-1,1);
%                     ws = U_wind(IT_L,IX)+(U_wind(IT_H,IX)-U_wind(IT_L,IX))/DT_WIND*(T-IT_L*DT_WIND);
%                     N_EMBER = EMBER_NUMBER_PER_CELL(FUEL_INDEX, FMT, FOLIAR_MOISTURE_CONTENT, ws, C(I).AF, delX);
                    N_EMBER = EMBER_NUMBER_PER_CELL(FUEL_INDEX,C(I), delX, a_0, GR_PER_MW_UB, GR_PER_MW_WL);
                else
                    N_EMBER = N_PER_NUMER_EMBER;
                end
                if LAST_SPOTTING(IX)
                    TRUE_GR = N_EMBER*T_LAST_SPOTTING;
                    LAST_SPOTTING(IX)=false;
                else
                    TRUE_GR = N_EMBER*DT;
                end
                if (C(I).FLIN_SURFACE >= CRITICAL_SPOTTING_FIRELINE_INTENSITY && TRUE_GR>1)
                    R0=rand(1);
                    FUEL_INDEX = max(FuelMap(C(I).IX),1);FUEL_INDEX = min(FUEL_INDEX,256);
                    if (R0 < 0.01*SURFACE_FIRE_SPOTTING_PERCENT(FUEL_INDEX)) 
                        CALL_SPOTTING = true;
                    end
                end

                if (CALL_SPOTTING)
                    ACTIVE_CELLS(IX)=1;
                    NEMBERS_CURRENT=TRUE_GR;
                    X0 = (max(1,(IX-2))-0.5) * delX; % There is a 2-cell buffle region
                    if(FuelMap(IX)==91) % if structure turn distrib type to 3, if widland turn to 2 ( may necessary for widland urban interface)
                        HRR = C(I).FLIN_SURFACE*delX;  %%  total hrr structure 
                    else
                        HRR = C(I).FLIN_SURFACE; %% widland fuel, but seems not correct,, check!!
                    end
                    HRRPUL_TRANSIENT(IX) = HRR; %hrr at each time step for each pixel 

                    [MU_DIST,SIGMA_DIST]=MODELPARAMETER(SPOTTING_DISTRIBUTION_TYPE, HRR, U_wind(IX)); %% distribution parameter attention widlan distib parameter with Fline
                    
                    [TIME_OF_ARRIVAL_FIREBRANDS, EMBER_ACCUMULATION_RATE]=....
                    PARTICLE_DRIVER_ELMFIRE_EULERIAN(T, ...
                                                     DT_SPOTTING_TABLE, ...
                                                     NX, ...
                                                     0, ...
                                                     delX, ...
                                                     X0, ...
                                                     SimuTime, ...
                                                     SIGMA_DIST, ...
                                                     MU_DIST, ...
                                                     SPOTTING_DISTRIBUTION_TYPE, ...
                                                     NEMBERS_CURRENT, ...
                                                     TIME_OF_ARRIVAL_FIREBRANDS, ...
                                                     SPOTTING_TIME_TABLE_LENGTH, ...
                                                     EMBER_ACCUMULATION_RATE,...
                                                     U_wind, ...
                                                     DT_WIND, ...
                                                     EPS_MAX, ...
                                                     BLDG_ID);
                end
            end
        end
        % -----------------End of Spotting during Residence Time-----------------%
    end % for I = 1:LIST_LENGTH, iteration over ignited cells
    

    LIST_TAGGED=C;
    
    IT_H = ceil(T/DT_SPOTTING_TABLE);% note_October-2023, interpolate wind velocity
    IT_H = min(size(EMBER_ACCUMULATION_RATE,1),IT_H);
    IT_L = max(IT_H-1,1);
    EMBER_LOAD_END = EMBER_ACCUMULATION_RATE(IT_L,:)+ ...
                    (EMBER_ACCUMULATION_RATE(IT_H,:) - EMBER_ACCUMULATION_RATE(IT_L,:))/...
                     DT_SPOTTING_TABLE*(T-IT_L*DT_SPOTTING_TABLE);
    EMBER_ACCUMULATED = EMBER_LOAD_END+sum(EMBER_ACCUMULATION_RATE(1:IT_L,:),1);
    % 
    % IT = round(T/DT_WIND);% note_October-2023, round wind velocity  
    % IT = min(size(U_wind,1),max(IT,1));
    % WS = WS(IT,:); % m/s
    
    % Control the total number of accumulated firebrands
    % EMBER_ACCUMULATED_AG=EMBER_ACCUMULATED*AG_OPERATOR+EMBER_ACCUMULATED.*(FuelMap~=91);
    % EMBER_ACCUMULATION_RATE(IT_L,:) = EMBER_ACCUMULATION_RATE(IT_L,:)*AG_OPERATOR + ...
    %     EMBER_ACCUMULATION_RATE(IT_L,:).*(FuelMap~=91) - ...
    %     DT * FIREBRAND_CONSUMING_RATE(WS,EMBER_ACCUMULATED, delX);

    % DELTA_N = FIREBRAND_CONSUMING_RATE(WS,EMBER_ACCUMULATED, delX, CC, CH, FuelMap, FUEL_MODEL_TABLE_2D);
    % EMBER_ACCUMULATED = EMBER_ACCUMULATED-DT * DELTA_N;
    % EMBER_ACCUMULATION_RATE(IT_L,:) = EMBER_ACCUMULATION_RATE(IT_L,:) - DT * DELTA_N;

    for I = 1: N_TO_TAG
        IXLOC=IX_TO_TAG(I);
        [LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX] =...
        TAG_BAND(NX, IXLOC, T, LIST_TAGGED, TAGGED, EVERTAGGED, NUM_EVERTAGGED, EVERTAGGED_IX, BANDTHICKNESS, ...
                FuelMap, FOLIAR_MOISTURE_CONTENT, M1, M10, M100, MLH, MLW, U_wind, WAF, STRUCT_OCCUPANCY, DT_WIND);
    end

    if(~EMBER_TRAVEL_BY_WIND)
        fprintf('Error: Set EMBER_TRAVEL_BY_WIND to true for Eulerian Spotting Scheme! \n ')
    else
%--------------------------BEGIN OF SPOTTING IGNITION - Flytime Counted---------------------------%
        if(ENABLE_SPOTTING)
            IND_IGNITED=find(SPOT_FIRE == 1);
            IND_UNIGNITED = find(PHIP>=0);
            PHIP(IND_IGNITED)     = -1.0;
            PHIP_OLD(IND_IGNITED) = -1.0;
            
            for IX = IND_UNIGNITED
                if FuelMap(IX) == 93 || FuelMap(IX) == 256
                    continue
                end
                % Ignition by accumulating firebrands
                if(PIGN(IX)~=1)
                    if ~USE_SIMPLE_IGNITION
                        T_IGN_LOCAL = 42;
                        if FuelMap(IX) == 91
                            T_GROW = 300;
                        else
                            T_GROW = 75;
                        end
                    end
                    FUEL_INDEX = max(FuelMap(IX),1);FUEL_INDEX = min(FUEL_INDEX,256);
                    FMT=FUEL_MODEL_TABLE_2D(FUEL_INDEX,30);
                    FUEL_BED_HEIGHT=FMT{1}.DELTA;
                    [T_LOCAL_IGNITION,LOCAL_IGNITION] = SPOTTING_IGNITION_CONDITION(T+DT, T_IGN_LOCAL, IX, delX, EMBER_ACCUMULATED(IX), U_wind, ...
                                      T_LOCAL_IGNITION,LOCAL_IGNITION, DT, DT_WIND, USE_SIMPLE_IGNITION, PIGN(IX),CC, CH, FUEL_BED_HEIGHT, a_0);  
                    
                    if T + DT - T_LOCAL_IGNITION(IX)>=T_GROW
                        PASS = true;
                    else
                        PASS = false;
                    end
                else
                    % Ignition by arrival
                    if abs(T + DT - TIME_OF_ARRIVAL_FIREBRANDS(IX))<DT/2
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
    if((T-T_OLD_RESTART)>=DT_RESTART)
        save([RES_DIR,sprintf('/restart_%03d.mat',I_SIMU)]);
        T_OLD_RESTART = T;
    end
end
% profile off
% p = profile('info'); % Get profile data
% profsave(p, 'profile_results'); % Save results to a folder
% profview
fprintf('Simu No. %d Done! Time: %.2f s \n', I_SIMU, T);
fclose(FileID1);
% fclose(FileID0);
if WRITE_ACTIVE_EMITTING_CELLS
    fclose(FileID2);
end

end
