function DNPP_FIREBRAND_DT=FIREBRAND_CONSUMING_RATE(WS,N, CELLSIZE, CC, CH, FuelMap, FUEL_MODEL_TABLE_2D)
COEF_WIND = zeros(size(WS));
for IX = 1:length(WS)
    FUEL_INDEX = max(FuelMap(IX),1);
    FUEL_INDEX = min(FUEL_INDEX,256);
    FMT=FUEL_MODEL_TABLE_2D(FUEL_INDEX,30);
    FUEL_BED_HEIGHT=FMT{1}.DELTA;
    CC_LOCAL=CC(IX);
    CH_LOCAL=CH(IX);
    if (CC_LOCAL > 1E-4 && CH_LOCAL > 1E-4)  %Canopy is present
        HFT = CH_LOCAL / 0.3048 ;
        F = CC_LOCAL / 3. ;%Same as BEHAVE
    else %Canopy is not present
        HFT = FUEL_BED_HEIGHT;
        F = 1;%Same as BEHAVE
    end
    NUMER = 20. + 0.36*HFT;
    DENOM = 0.13 * HFT;
    UHOU20PH = 1. / log(NUMER/DENOM);
    UCOUH = 0.555 / sqrt(F * HFT);
    COEF_WIND(IX) = UHOU20PH * UCOUH;
end

v_air = WS.*COEF_WIND*0.447;

m_firebrand=0.2; %g, firebrand particle mass
min_lifetime=12; %s, minimum firebrand life time
psi = N*m_firebrand/(CELLSIZE*10)/1e4; % g/cm2

t_rise = max(-1.02*v_air.^2+9.08*v_air+35,0);%s
HF_Rise = max(-0.32*v_air.^2+1.59*v_air+0.1,0).*tanh(12*psi);
HF_Decay = min(0,-0.05*v_air.^2 + 0.02*v_air-0.01).*tanh(12*psi);

HF_Rise = (0.13*2.4+0.65)*HF_Rise;
HF_t0 = HF_Rise*12; % kW/m2
HF_max = HF_t0+HF_Rise.*t_rise;
HF_Crit=10;

t_halfmax_1=max((HF_Crit-HF_t0)./HF_Rise,0);
t_halfmax_2=(t_rise+(HF_Crit-HF_max)./HF_Decay);
t_lifetime=max(t_halfmax_2-t_halfmax_1,0);
% t_lifetime=min_lifetime;

DNPP_FIREBRAND_DT=N./max(t_lifetime,min_lifetime); %pcs/s