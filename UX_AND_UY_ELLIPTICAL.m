function C = UX_AND_UY_ELLIPTICAL(L,ISTEP,SURFACE_FIRE, FUEL_MODEL_TABLE_2D, ...
                                  PHIW_ADJ, LOW_FROM_WSMFEFF, BOH_FROM_LOW,...
                                  U_wind, a_0, d, f_b, SURFACE_SPREAD_ON, ...
                                  T_ELMFIRE, DX, DT_WIND)

KWPM2_TO_BTUPFT2MIN = 60. * 0.3048 * 0.3048 / 1.055;
FTPMIN_TO_MPS = 0.3048 / 60.;

C = L;

if (ISTEP == 1) 
    for I = 1: length(C)

        IX = C(I).IX;

        if (SURFACE_FIRE(IX) == 0) 
            C(I).PHISX = 0.0;
            if (C(I).FLIN_SURFACE >= C(I).CRITICAL_FLIN) 
                APHIW = PHIW_ADJ * max(C(I).PHIW_SURFACE, C(I).PHIW_CROWN);
            else
                APHIW = PHIW_ADJ * C(I).PHIW_SURFACE;
            end

            if(C(I).IFBFM == 91) 
                % CONSIDER SLOPE HAS NO EFFET IN THE URBAN REGION
                APHIW = 1.0;
                
            end
            % Hit lookup table for trig functions
            PHIWX = APHIW;
            PHIX  = C(I).PHISX + PHIWX;

            PHIMAG = max(abs(PHIX),1E-20);
            RPHIMAG = 1. / PHIMAG;

            C(I).NORMVECTORX_DMS = RPHIMAG * PHIX;
            C(I).VELOCITY_DMS = C(I).VS0 * (1+PHIMAG);
            
            FUEL_INDEX = max(C(I).IFBFM,1);FUEL_INDEX = min(FUEL_INDEX,256);
            FMT=FUEL_MODEL_TABLE_2D(FUEL_INDEX,30);
            % FMT=cell2mat(FMT);
            
            WSMFEFF = FMT{1}.WSMFEFF_COEFF * PHIMAG ^ FMT{1}.B_COEFF_INVERSE;

            if (C(I).FLIN_SURFACE < C(I).CRITICAL_FLIN) 
                WSMFEFF = min(WSMFEFF, 0.9*KWPM2_TO_BTUPFT2MIN*C(I).IR);
            end

            IWSMFEFF = min( max ( round(10.0*WSMFEFF)+1, 1), 100001);
            C(I).LOW = LOW_FROM_WSMFEFF(IWSMFEFF);

            ILOW = min(max(round(1000. * C(I).LOW)+1,1),20001);
            BOH = BOH_FROM_LOW (ILOW);
            C(I).VBACK = BOH * C(I).VELOCITY_DMS;
            % CALL HAMADA MODEL
            if (C(I).IFBFM == 91)
                IT_H = ceil(T_ELMFIRE/DT_WIND);% note_October-2023, interpolate wind velocity
                IT_H = min(size(U_wind,1),IT_H);
                IT_L = max(IT_H-1,1);
                ws = U_wind(IT_L,IX)+(U_wind(IT_H,IX)-U_wind(IT_L,IX))/DT_WIND*(T_ELMFIRE-IT_L*DT_WIND);
                C(I) = HAMADA(C(I), ws, a_0, d, f_b); % GET C%VELOCITY_DMS, C%VBACK & C%LOW
            end

            SIGN = C(I).NORMVECTORX * C(I).NORMVECTORX_DMS;
            A        = max(0.5 * (C(I).VELOCITY_DMS + C(I).VBACK), 1E-10);
            DXDT     = A*SIGN + 0.5 * (C(I).VELOCITY_DMS - C(I).VBACK);
            if (abs(SIGN)<0.05)
                DXDT = C(I).VELOCITY_DMS + C(I).VBACK;
            end
            C(I).UX = DXDT * FTPMIN_TO_MPS; %Convert ft/min to m/s
            % C(I).UX = 0.71; %Convert ft/min to m/s
            if ~SURFACE_SPREAD_ON
                C(I).UX = 1e-4; %Un-comment this line to mute surface fire models
            end
        end

    end

else %ISTEP == 2

    for I = 1: length(C)

        IX = C(I).IX;

        if (SURFACE_FIRE(IX) == 0) 
            SIGN = C(I).NORMVECTORX * C(I).NORMVECTORX_DMS;
            A        = max(0.5 * (C(I).VELOCITY_DMS + C(I).VBACK), 1E-10);
            DXDT     = A * SIGN + 0.5 * (C(I).VELOCITY_DMS - C(I).VBACK);
            if (abs(SIGN)<0.05)
                DXDT = C(I).VELOCITY_DMS + C(I).VBACK;
            end
            C(I).UX = DXDT * FTPMIN_TO_MPS; %Convert ft/min to m/s
            
            if ~SURFACE_SPREAD_ON
                C(I).UX = 1e-4; %Un-comment this line to mute surface fire models
            end
            
            ILH = max(min(round(100.*C(I).MLH),120),30);
            C(I).VELOCITY = sqrt(DXDT*DXDT); % ft/min
            
            FUEL_INDEX = max(C(I).IFBFM,1);FUEL_INDEX = min(FUEL_INDEX,256);
            FMT=FUEL_MODEL_TABLE_2D(FUEL_INDEX,ILH);
            % FMT=cell2mat(FMT);
            
            C(I).FLIN_SURFACE = FMT{1}.TR * C(I).IR * C(I).VELOCITY_DMS* 0.3048; % kW/m
            C(I).TR = FMT{1}.TR*60; % resdence time, s
            C(I).RESIDENCE_TIME_INCELL = DX/(C(I).VELOCITY_DMS* 0.3048)*60; % Fireline residence time in a pixel, s
        end
        if(C(I).IFBFM == 91)
            [C(I).FLIN_SURFACE, C(I).RESIDENCE_TIME_INCELL] = ...
                STRUCTURE_DESIGN_FIRE(a_0, T_ELMFIRE, C(I).TIME_OF_ARRIVAL, 0, DX);
%             fprintf('%d, %.2f, %.2f \n', IX, C(I).FLIN_SURFACE, C(I).RESIDENCE_TIME_INCELL);
%             C(I).FLIN_SURFACE=4000;
%             C(I).RESIDENCE_TIME_INCELL = 1800;
        end
   end
end %ISTEP == 1