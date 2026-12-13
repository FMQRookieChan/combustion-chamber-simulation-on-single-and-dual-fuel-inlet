function ref = icao_reference()
%ICAO_REFERENCE  Certified emissions of the real SAC and DAC engines.
%
%   Source: ICAO Aircraft Engine Emissions Databank (EASA-hosted), as
%   redistributed in the OpenAP engine database (openap/data/engine/
%   engines.csv, v2.6). Same engine, same 27,000 lbf rating, two combustors:
%     CFM56-5B4/P   UID 3CM026  single annular combustor (SAC)
%     CFM56-5B4/2P  UID 3CM021  dual   annular combustor (DAC)
%   Mode order: [Idle 7 %, Approach 30 %, Climb 85 %, Take-off 100 %]
%   EI in g pollutant / kg fuel (NOx as NO2), fuel flow in kg/s.
%
%   The CFM56-7B27 (SAC) / -7B27/2 (DAC) pair on the 737NG is included as a
%   second, independent reference for the same technology step.
%
%   NOx limits (ICAO Annex 16 Vol. II; US 40 CFR 1031.60), rated output
%   > 89 kN, rated pressure ratio PR <= 30:
%     CAEP/6 : Dp/Foo = 16.72 + 1.4080*PR   [g/kN]
%     CAEP/8 : Dp/Foo =  7.88 + 1.4080*PR   [g/kN]
%   CO limit 118 g/kN, HC limit 19.6 g/kN.

ref.modes = {'Idle','Approach','Climb','Take-off'};
ref.tmin  = [26 4 2.2 0.7];                 % ICAO LTO time in mode [min]

ref.SAC = mk('CFM56-5B4/P (SAC)',  120.11, 27.69, 5.9, ...
             [0.104 0.312 0.935 1.132], [4.3 10.0 23.2 28.0], ...
             [23.4 2.3 0.9 0.9], [4.6 0.5 0.2 0.2]);
ref.DAC = mk('CFM56-5B4/2P (DAC)', 120.10, 27.70, 5.9, ...
             [0.120 0.340 0.950 1.140], [3.9 6.5 13.6 18.4], ...
             [40.1 29.1 3.6 1.4], [3.6 5.3 0.2 0.1]);
ref.SAC7 = mk('CFM56-7B27 (SAC)',   121.44, 28.63, 5.0, ...
             [0.116 0.349 1.043 1.284], [4.8 11.0 23.7 30.9], ...
             [17.9 1.4 0.5 0.2], [1.7 0.1 0.1 0.1]);
ref.DAC7 = mk('CFM56-7B27/2 (DAC)', 121.44, 28.84, 5.0, ...
             [0.115 0.351 1.033 1.265], [4.36 7.53 15.59 20.81], ...
             [38.73 24.28 1.97 0.54], [5.56 4.21 0.06 0.05]);

ref.PR    = ref.SAC.PR;                  % rated pressure ratio, -5B4/P
ref.CAEP6 = 16.72 + 1.4080*ref.PR;        % NOx limits at that PR [g/kN]
ref.CAEP8 =  7.88 + 1.4080*ref.PR;
ref.CO_limit = 118;  ref.HC_limit = 19.6;

for f = {'SAC','DAC','SAC7','DAC7'}
    e = ref.(f{1});
    t = ref.tmin*60;
    e.fuel_LTO   = sum(e.ff.*t);                          % kg
    e.DpFoo_NOx  = sum(e.EI_NOx.*e.ff.*t)/e.F00;          % g/kN
    e.DpFoo_CO   = sum(e.EI_CO .*e.ff.*t)/e.F00;
    e.DpFoo_HC   = sum(e.EI_HC .*e.ff.*t)/e.F00;
    % combustion efficiency implied by CO and HC (LHV 43.2, CO 10.1 MJ/kg)
    e.eta_c = 1 - (e.EI_CO*10.10 + e.EI_HC*43.2)/(1000*43.2);
    ref.(f{1}) = e;
end
end

function e = mk(name, F00, PR, BPR, ff, nox, co, hc)
e = struct('name',name,'F00',F00,'PR',PR,'BPR',BPR,'ff',ff, ...
           'EI_NOx',nox,'EI_CO',co,'EI_HC',hc);
end
