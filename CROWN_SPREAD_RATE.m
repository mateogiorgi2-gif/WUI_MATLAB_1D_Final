
function C=CROWN_SPREAD_RATE(L, CBD, CC, CH, CBH, CROWN_FIRE_SPREAD_RATE_LIMIT, CRITICAL_CANOPY_COVER)
PERTURB_CBH = 0;
PERTURB_CBD = 0;
% CROWN_FIRE_SPREAD_RATE_LIMIT         = 250.0; % ELMFIRE Default
% CRITICAL_CANOPY_COVER                = 0.39; % ELMFIRE Default
MPH_20FT_TO_KMPH_10M = 1.609 / 0.87; % 1.609 km/h per mi/h; divide by 0.87 to go from 20 ft to 10 m
C=L;


% if (ASSOCIATED (DUMMY_NODE) ) THEN
%    NUM_NODES = 1
%    C => DUMMY_NODE
% else
%    NUM_NODES = L%NUM_NODES
%    C => L%HEAD
% end

for I = 1: length(L)
    IX=C(I).IX;
    if (C(I).VS0 > 0. && C(I).FLIN_SURFACE > 0. && CBD(IX) > 1e-3 && CC(IX) > 1E-3)

        if (C(I).CRITICAL_FLIN > 1e9)
            C(I).HPUA_CANOPY = CBD(IX) * max(CH(IX) - CBH(IX),0.) * 18000.; %kJ/m2
            if (CBH(IX) >= 0.)
                FMCTERM = 460. + 26. * C(I).FMC; % Find Definition
                CBH_EFF = max(CBH(IX) + PERTURB_CBH, 0.1);
                C(I).CRITICAL_FLIN = (0.01 * CBH_EFF * FMCTERM) .^ 1.5;
            else
                C(I).CRITICAL_FLIN = 9E9;
            end
        end

        if (C(I).FLIN_SURFACE > C(I).CRITICAL_FLIN)
            CBD_EFF = max(CBD(IX) + PERTURB_CBD, 0.01);

            WS10KMPH = C(I).WS20_NOW * MPH_20FT_TO_KMPH_10M ;
%             WS10KMPH = WS * MPH_20FT_TO_KMPH_10M ;
            CROSA    = min(11.02 * WS10KMPH.^0.9 * CBD_EFF.^0.19 * exp(-0.17*100.0*C(I).M1) / 0.3048, CROWN_FIRE_SPREAD_RATE_LIMIT); % ft /min
            R0       = (3.0 / CBD_EFF) / 0.3048; %ft/min
            CAC      = CROSA / R0;

            if (CAC > 1) %Active crown fire
                if (CC(IX) >= CRITICAL_CANOPY_COVER) 
                    C(I).CROWN_FIRE = 2;
                    C(I).PHIW_CROWN = min(max(CROSA / max(C(I).VS0, 0.001) - 1.0, 0.0), 200.0);
                else
                    C(I).CROWN_FIRE = 1;
                end
            else % Passive crown fire
                C(I).CROWN_FIRE = 1; 
                if (CC(IX) >= CRITICAL_CANOPY_COVER)
                    C(I).PHIW_CROWN = min(max(CROSA * exp(-CAC) / max(C(I).VS0,1E-6) - 1.0, 0.0), 200.0);
                end
            end

        end % C%FLIN_SURFACE .GT. C%CRITICAL_FLIN

    end % CBD .GT. 1E-3 && CC .GT. 1E-3
end

end