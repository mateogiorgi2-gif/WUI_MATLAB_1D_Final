%% ===================================================================
%  PLOT 5 — Ember accumulation heatmap
%  Source: result_XXX.mat (EMBER_ACCUMULATION variable)
%  Shows the spatio-temporal distribution of accumulated firebrands.
% ===================================================================
clear

% --- Parameters ---
RES_FILE_PATH = 'DX10.0_DT0.56_N100.0_TAU10.0_DS0.6_PIGN0.900_SD10_Eulerian\';
I_SIMU        = 1;
DX            = 10;
SIMU_REGION   = [0 300];
BAND_WIDTH    = 2;

% --- Cell area [m²] ---
CELL_AREA = DX^2;   % 10×10 = 100 m²

% ------------------
X_GRID = SIMU_REGION(1):DX:SIMU_REGION(2);

mat_file = fullfile(RES_FILE_PATH, sprintf('result_%03d.mat', I_SIMU));
S = load(mat_file);
if ~isfield(S, 'EMBER_ACCUMULATION')
    error('EMBER_ACCUMULATION not found in %s', mat_file);
end
EMBER_ACCUMULATION = S.EMBER_ACCUMULATION;

N_accum = sum(EMBER_ACCUMULATION(:, 3:end-2), 1);
N_int   = length(N_accum);
x_cells = ((0:N_int-1) * DX) + DX/2;   % centres : 5, 15, 25, ... m
x_bars  = x_cells - DX/2;              % bords gauches pour bar() : 0, 10, 20, ... m

figure('Position', [50, 550, 400, 250])
bar((0:10:300)+5,sum(EMBER_ACCUMULATION(:,3:end-2),1)/100,'BarWidth',0.98,'DisplayName','Simulation')