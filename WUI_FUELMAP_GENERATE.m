%% Generate uniformly distributed WUI topography
% DX = 10;
% I_VEG = 102;
% SEPERATION_DISTANCE = 40;
% FOOTPRINT_X = 20;
% X_WUI_START = 0;
% X_WUI_END = 3000;

function FuelMap = WUI_FUELMAP_GENERATE(DX, SEPERATION_DISTANCE, FOOTPRINT_X, SimuRegion, X_WUI_START, X_WUI_END, I_VEG)
% SimuRegion        = [0 1000]; % Simulation region, m

SimuMap_fine = SimuRegion(1):0.01:SimuRegion(2);
FuelMap_fine = zeros(size(SimuMap_fine))+I_VEG;

X_WUI_END = min(X_WUI_END, SimuRegion(2));
X_WUI_END = max(X_WUI_END, SimuRegion(1));

X_WUI_START = min(X_WUI_START, SimuRegion(2));
X_WUI_START = max(X_WUI_START, SimuRegion(1));

x_bldg_up = X_WUI_START:(FOOTPRINT_X+SEPERATION_DISTANCE):(X_WUI_END-FOOTPRINT_X);
x_bldg_lo = (X_WUI_START+FOOTPRINT_X):(FOOTPRINT_X+SEPERATION_DISTANCE):(X_WUI_END);

%%%%%%%%%%%%%%%%
ix_bldg_start = round(x_bldg_up(1)/0.01)+1;
ix_bldg_end =   round(x_bldg_lo(end)/0.01);

for I_MAP = ix_bldg_start:ix_bldg_end
    x_center_i = max(I_MAP,1)*0.01 - 0.01/2; 
    for i_bldg = 1:length(x_bldg_lo)
        if(x_center_i>=x_bldg_up(i_bldg) && x_center_i<x_bldg_lo(i_bldg))
            FuelMap_fine(I_MAP)=91;
            continue
        end
    end
end

SimuMap = SimuRegion(1):DX:SimuRegion(2);
FuelMap  = downsampe_modebased(SimuMap, SimuMap_fine, FuelMap_fine);
% FuelMap  = interp1(SimuMap_fine, FuelMap_fine, SimuMap, 'nearest');

FuelMap = [0,0,FuelMap,0,0];
%%%%%%%%%%%%%%%%
% I_WUI_START = round(X_WUI_START/DX)+2;I_WUI_START = max(I_WUI_START, 3);
% I_WUI_END = round(X_WUI_END/DX)+2;
% 
% N_GAP = ceil(SEPERATION_DISTANCE/DX);
% N_FOOTPRINT = ceil(FOOTPRINT_X/DX);
% 
% for i = 1:N_FOOTPRINT
% FuelMap([I_WUI_START:(N_GAP+N_FOOTPRINT):I_WUI_END]+i-1) = 91;
% end
% figure
% bar(SimuMap(3:end-2),FuelMap(3:end-2), 0.9)
% xlim([-10 100])
% ylim([90 110])
function x_coarse = downsampe_modebased(t_coarse, t_fine, x_fine)
    % Choose the number of coarse samples (bins)
    N_coarse = length(t_coarse);
    % Determine bin edges so that we have N_coarse bins over the fine array indices
    x_coarse = zeros(size(t_coarse));  % preallocate the coarse resampled array
    
    for i = 1:N_coarse
        % Compute the mode of the integer values in the bin
        edge1=t_coarse(i);
        if i<N_coarse
            edge2=t_coarse(i+1);
        else
            edge2=2*t_coarse(i)-t_coarse(i-1);
        end
        
        x_coarse(i) = mode(x_fine(t_fine>=edge1 & t_fine<=edge2));
    end
end
end