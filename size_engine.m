function eng = size_engine(eng)
%SIZE_ENGINE  Size total airflow so the engine gives F_TO at T4_des (SLS ISA)
%   with a reference (ideal) combustor. Thrust is linear in airflow at a
%   fixed cycle, so one evaluation per unit airflow is enough.
op = struct('name','TO','tau',1,'tmin',0,'alt',0,'M',0,'F',eng.F_TO,'mcorr',[],'OPR',[]);
eng.W_TO = 1;
st = cycle_inlet(op, eng);
comb = struct('eta_c', 0.999, 'dP0', 0.05);
th = eng.th;
dh = h_of_T(eng.T4_des, th) - h_of_T(st.T3, th);
q  = dh/(comb.eta_c*th.LHV);           % = FAR/(1+FAR)
FAR = q/(1-q);
pf = cycle_thrust(st, FAR*st.W_comb, comb, eng);
eng.W_TO  = eng.F_TO/pf.F;
eng.P3_TO = st.P3;  eng.T3_TO = st.T3;
eng.Wc_TO = eng.W_TO/(1+eng.BPR);
end
