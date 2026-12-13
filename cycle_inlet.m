function st = cycle_inlet(op, eng)
%CYCLE_INLET  Intake, fan, booster and HPC -> combustor inlet (station 3).
%   Part-power behaviour uses simple schedules on corrected fan flow m:
%     m = tau^0.45, (PR-1) ~ m^2 for fan/booster, OPR-1 ~ tau^0.6,
%   and core flow from the choked HPT nozzle: W_core ~ P3/sqrt(T3).
[T0, p0] = isa_atm(op.alt);
a0 = sqrt(eng.gc*eng.R*T0);
st.T0 = T0; st.p0 = p0; st.V0 = op.M*a0;
st.T2 = T0*(1 + 0.2*op.M^2);
st.P2 = p0*(1 + 0.2*op.M^2)^3.5*eng.ram_rec;

if isempty(op.mcorr), m = op.tau^0.45; else, m = op.mcorr; end
if isempty(op.OPR),  OPR = 1 + (eng.OPR-1)*op.tau^0.6; else, OPR = op.OPR; end
FPR  = 1 + (eng.FPR -1)*m^2;
PRfc = 1 + (eng.PR_fc-1)*m^2;
PRb  = 1 + (eng.PR_b -1)*m^2;
PRh  = OPR/(PRfc*PRb);
k = (eng.gc-1)/eng.gc;
comp = @(T,PR,eta) T*(1 + (PR^k - 1)/eta);

st.P13 = st.P2*FPR;  st.T13 = comp(st.T2, FPR,  eng.eta_fan);
st.P21 = st.P2*PRfc; st.T21 = comp(st.T2, PRfc, eng.eta_fan);
st.P25 = st.P21*PRb; st.T25 = comp(st.T21, PRb, eng.eta_b);
st.P3  = st.P25*PRh; st.T3  = comp(st.T25, PRh, eng.eta_hpc);
st.OPR = OPR; st.FPR = FPR; st.m = m;

theta = st.T2/288.15; delta = st.P2/101325;
st.W_fan = eng.W_TO*m*delta/sqrt(theta);           % total engine airflow
if isfield(eng,'P3_TO')
    st.W_core = eng.Wc_TO*(st.P3/eng.P3_TO)*sqrt(eng.T3_TO/st.T3);
else
    st.W_core = st.W_fan/(1+eng.BPR);
end
st.W_bp    = max(st.W_fan - st.W_core, 0);
st.BPR     = st.W_bp/st.W_core;
st.W_bleed = eng.bleed*st.W_core;
st.W_comb  = st.W_core - st.W_bleed;               % air entering the liner
end
