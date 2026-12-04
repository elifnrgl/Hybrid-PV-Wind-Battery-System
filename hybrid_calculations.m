%% EEM22476E - Renewable Energy Systems | Student-specific calculations
% Elif Nur Gul | 2221241026 | m=2, n=6
% Read and verify each section against the course handout and cited sources.
% No toolbox beyond base MATLAB is required for these calculations.
% Cost inputs are literature benchmarks in published USD, not Turkish quotes.
% Economic reference keys [E1]...[E6] match the English report.

%% 1. Assigned parameters and Jinko module
m = 2; n = 6;
N = 80+4*m; Pwind_rated = 12+m; Ppeak = 40+2*m;
pf = 0.78+0.01*n; Emax = 80+4*m; E0 = Emax/2;
route_km = 1+0.2*n; eta_ch = 0.90; eta_dis = 0.90;
Vll = 400; Vphase_assignment = 230; f = 50; dt = 3;
Vmp = 35.88; Imp = 13.24; Voc = 43.45; Isc = 13.77;
area = 1.906*1.134; gamma = -0.0029; eta_mppt = 0.97;
Pmp = Vmp*Imp; FF = Pmp/(Voc*Isc); eff_stc = Pmp/(1000*area);
Ns = max(1,floor(480/Vmp)); Np = ceil(N/Ns); N_inst = Ns*Np;
PV_STC_kW = N_inst*Pmp/1000; Vin = Ns*Vmp; Vdc = 500;
fs = 20000; Ts = 1/fs; D = 1-Vin/Vdc; Ton = D*Ts;
assert(D>0 && D<1 && N_inst>=N);
fprintf('\n--- STUDENT AND PV PARAMETERS ---\n');
fprintf('m=%d, n=%d, N=%d, Ns=%d, Np=%d, N_inst=%d, extra=%d\n',m,n,N,Ns,Np,N_inst,N_inst-N);
fprintf('Pmp=%.4f W; FF=%.6f; efficiency=%.4f %%; PV STC=%.6f kW\n',Pmp,FF,100*eff_stc,PV_STC_kW);
fprintf('String MPP=%.2f V; D=%.6f; Ton=%.3f us\n',Vin,D,Ton*1e6);

%% 2. Eight prescribed three-hour intervals (hand calculation model)
interval = ["00-03";"03-06";"06-09";"09-12";"12-15";"15-18";"18-21";"21-24"];
G = [0;0;400;850;750;300;0;0];
T = [18;17;22;28;30;24;20;18];
v = [6;5;4;7;9;8;6;5];
LF = [.35;.30;.55;.70;.80;.90;1;.60];
Ppv = PV_STC_kW.*(G/1000).*(1+gamma*(T-25))*eta_mppt;
rho = 1.225; rotor_area = pi*8^2; Cp = .40;
Pw = min(Pwind_rated,0.5*rho*rotor_area*Cp*v.^3/1000);
Pw(v<3 | v>=20) = 0;
PL = Ppeak*LF;
Enet = dt*(Ppv+Pw-PL);
E = zeros(9,1); E(1)=E0;
Eimp=zeros(8,1); Eexp=zeros(8,1); loss=zeros(8,1);
for k=1:8
    if Enet(k)>=0
        c = min(Emax-E(k),eta_ch*Enet(k));
        E(k+1)=E(k)+c;
        Eexp(k)=max(0,Enet(k)-c/eta_ch);
        loss(k)=c/eta_ch-c;
    else
        d = min(-Enet(k),eta_dis*E(k));
        E(k+1)=max(0,E(k)-d/eta_dis);
        Eimp(k)=max(0,-Enet(k)-d);
        loss(k)=d/eta_dis-d;
    end
end
EnergyTable = table(interval,G,T,v,LF,Ppv,Pw,PL,Enet,E(2:end),Eimp,Eexp,loss, ...
 'VariableNames',{'Interval','G_Wm2','T_C','Wind_ms','LoadFactor','PV_kW','Wind_kW','Load_kW','Net_kWh','BatteryEnd_kWh','Import_kWh','Export_kWh','BatteryLoss_kWh'});
disp(EnergyTable);
Eday=[sum(Ppv)*dt;sum(Pw)*dt;sum(PL)*dt;sum(Eimp);sum(Eexp)];
Eyear=365*Eday;
EnergyTotals=table(["PV";"Wind";"Load";"Import";"Export"],Eday,Eyear,'VariableNames',{'Quantity','Daily_kWh','Annual_kWh'});
disp(EnergyTotals);
SC=100*(sum(Eday(1:2))-Eday(5))/sum(Eday(1:2));
residual=sum(Eday(1:2))+Eday(4)+E0-Eday(3)-Eday(5)-E(end)-sum(loss);
assert(abs(residual)<1e-8,'Daily energy balance error');
fprintf('Battery end=%.6f kWh; losses=%.6f kWh; self-consumption=%.2f %%\n',E(end),sum(loss),SC);
fprintf('Energy balance residual=%.3g kWh\n',residual);

%% 3. Feeder sizing and compensation
S=Ppeak/pf; Q=Ppeak*tan(acos(pf)); I=Ppeak*1000/(sqrt(3)*Vll*pf);
sections=[25;35;50;70;95;120;150;185;240];
Rkm=[.727;.524;.387;.268;.193;.153;.124;.099;.075];
Xkm=[.080;.078;.076;.074;.072;.071;.070;.069;.068];
drop1=100*I*route_km*hypot(Rkm,Xkm)/Vphase_assignment; drop2=drop1/2;
CableTable=table(sections,Rkm,Xkm,drop1,drop2); disp(CableTable);
limit=5; j=find(drop1<=limit,1); Npar=1;
if isempty(j), j=find(drop2<=limit,1); Npar=2; end
if isempty(j) && route_km>=2
    limit=8; j1=find(drop1<=limit,1); j2=find(drop2<=limit,1);
    if ~isempty(j1) && (isempty(j2)||j1<=j2), j=j1; Npar=1;
    else, j=j2; Npar=2; end
end
assert(~isempty(j),'No legal feeder section');
Rf=Rkm(j)*route_km/Npar; Xf=Xkm(j)*route_km/Npar; Lf=Xf/(2*pi*f);
Qc=Q-Ppeak*tan(acos(.98)); Ccomp=Qc*1000/(2*pi*f*Vll^2);
Rload=Vll^2/(1000*Ppeak); Lload=Vll^2/(2*pi*f*1000*Q);
fprintf('S=%.6f kVA; Q=%.6f kvar; I=%.6f A\n',S,Q,I);
fprintf('Feeder %d x 3-core %d mm2, R=%.6f ohm, X=%.6f ohm, L=%.8f H, drop=%.4f %%\n',Npar,sections(j),Rf,Xf,Lf,100*I*hypot(Rf,Xf)/Vphase_assignment);
fprintf('Parallel RL: R=%.6f ohm, L=%.6f H; Qc=%.6f kvar, C=%.3f uF/phase\n',Rload,Lload,Qc,Ccomp*1e6);

%% 4. One-string boost design
L_boost=1e-3; C_out=470e-6; R_load=Vdc^2/(Ns*Pmp);
Vstring=Vin; L=L_boost; C=C_out; R=R_load; Ts_solver=1e-7;
Iin_ideal=Imp; Io=Vdc/R_load;
dIL=Vin*D/(L_boost*fs); dVo=Io*D/(C_out*fs);
fprintf('Boost R=%.6f ohm; ideal input=%.4f A; output=%.4f A; ripple I=%.4f A, V=%.4f V\n',R_load,Iin_ideal,Io,dIL,dVo);

%% 5. Literature-based economic scenario (USD; not site-specific quotations)
% E1: Edoo & Ah King (2021), Table 3; module, fixed-axis BOS equipment,
%     LFP battery DC capacity. BOS is a proxy for mounting and DC cabling.
% E2: Akinyele & Olabode (2025), Tables 2 and 3; turbine hardware,
%     installation labor ratio derived from initial-case PV equipment costs.
% E3: Nurunnabi et al. (2018), Section 4.3; inverter cost incl. shipment.
% E4: Shenghua Cable 2026, LV 3-core 185 mm2 Cu/XLPE/SWA/PVC price list.
%     Midpoint of published FOB USD/m range, not a binding quote.
% E5: Anastasopoulou et al. (2016), Section 2.4/Table 2; O&M benchmark.
% E6: Abdelhady et al. (2026), Section 2.3.5; Egypt study tariffs.
unitPV=380; unitBOS=200; unitWT=2781; unitBattery=440.6; unitConv=214;
cable_range=[39,50.20]; unitCable=mean(cable_range);
install_frac=4737.46/(47374.60+3112.20+9474.92);
opex_frac=.02; c_import=.078; c_export=.014;
converter_kW=PV_STC_kW+Pwind_rated; cable_m=1000*route_km*Npar;
item=["PV modules";"PV structure/DC BOS";"Wind turbine";"Battery capacity";"Converter";"Feeder cable"];
unit=["USD/kW";"USD/kW";"USD/kW";"USD/kWh";"USD/kW";"USD/m"];
qty=[PV_STC_kW;PV_STC_kW;Pwind_rated;Emax;converter_kW;cable_m];
rate=[unitPV;unitBOS;unitWT;unitBattery;unitConv;unitCable];
key=["E1";"E1";"E2";"E1";"E3";"E4"];
cost=qty.*rate; equipment=sum(cost); installation=install_frac*equipment;
CAPEX=equipment+installation; OPEX=opex_frac*CAPEX;
CostTable=table(item,qty,unit,rate,cost,key,'VariableNames',{'Item','Quantity','RateUnit','UnitCost','Cost_USD','RefKey'});
disp(CostTable);
fprintf('Equipment=%.2f USD [E1-E4]\n',equipment);
fprintf('Installation ratio=%.6f %% [E2]; installation=%.2f USD\n',100*install_frac,installation);
fprintf('CAPEX=%.2f USD [E1-E4]\n',CAPEX);
fprintf('OPEX=%.2f USD/year [E5 and E1-E4]; rate=%.2f %%/year\n',OPEX,100*opex_frac);
fprintf('Import=%.3f USD/kWh; export=%.3f USD/kWh [E6]\n',c_import,c_export);

%% 6. Assignment economic formulas and lifecycle comparison
life=20; i=.08; CRF=i*(1+i)^life/((1+i)^life-1);
annual_bill=Eyear(4)*c_import-Eyear(5)*c_export;
baseline=Eyear(3)*c_import; annual_savings=baseline-annual_bill;
if annual_savings>0, payback=CAPEX/annual_savings; else, payback=NaN; end
net_savings=annual_savings-OPEX;
if net_savings>0, net_payback=CAPEX/net_savings; else, net_payback=NaN; end
LCOE=(CRF*CAPEX+OPEX)/sum(Eyear(1:2));
NPC_hybrid=CAPEX+(annual_bill+OPEX)/CRF; NPC_grid=baseline/CRF;
fprintf('\n--- ECONOMIC OUTPUTS (USD) ---\n');
fprintf('Annual bill=%.2f; grid-only baseline=%.2f; gross savings=%.2f [E6]\n',annual_bill,baseline,annual_savings);
if isnan(payback), fprintf('Assignment simple payback: undefined\n'); else, fprintf('Assignment simple payback=%.4f years\n',payback); end
if isnan(net_payback), fprintf('OPEX-adjusted payback: undefined\n'); else, fprintf('OPEX-adjusted payback=%.4f years\n',net_payback); end
fprintf('CRF=%.9f; LCOE=%.6f USD/kWh [E1-E5]\n',CRF,LCOE);
fprintf('20-year hybrid NPC=%.2f; grid-only NPC=%.2f [E1-E6]\n',NPC_hybrid,NPC_grid);
fprintf('Feeder share=%.2f %% of CAPEX\n',100*cost(6)/CAPEX);
fprintf('NOTE: 365 identical days repeat E0=44 kWh despite empty end SOC.\n');
fprintf('NOTE: no replacement, degradation, taxes or tariff escalation; no feeder losses in daily balance.\n');
fprintf('\n--- REFERENCE KEYS ---\n');
fprintf('[E1] https://doi.org/10.3390/en14238145\n');
fprintf('[E2] https://doi.org/10.3390/pr13093028\n');
fprintf('[E3] https://doi.org/10.1049/iet-rpg.2017.0751\n');
fprintf('[E4] https://www.shengcable.com/share/SWA-Armoured-Cable-Price-Guide.html\n');
fprintf('[E5] https://doi.org/10.3390/pr4040054\n');
fprintf('[E6] https://doi.org/10.3390/electricity7030088\n');
fprintf('Jinko datasheet: https://www.jinkosolar.com/uploads/JKM475-500N-60HL4-(V)-F8-EN.pdf\n');
