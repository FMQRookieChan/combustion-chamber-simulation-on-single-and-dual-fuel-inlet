function ops = operating_points(eng)
%OPERATING_POINTS  ICAO LTO cycle (Annex 16 Vol. II) plus a cruise point.
%   tau  : fraction of rated take-off thrust (LTO modes, SLS ISA)
%   tmin : ICAO time in mode [min]
%   F    : required net thrust [N]
ops = [ op('Idle (7%)',       0.07, 26.0, 0, 0,    eng.F_TO), ...
        op('Approach (30%)',  0.30,  4.0, 0, 0,    eng.F_TO), ...
        op('Climb (85%)',     0.85,  2.2, 0, 0,    eng.F_TO), ...
        op('Take-off (100%)', 1.00,  0.7, 0, 0,    eng.F_TO) ];
% cruise: FL350, M0.78, ~21 kN per engine for an A320 at mid-cruise weight.
% The engine runs near max-climb corrected speed, so the schedule is set
% directly (corrected fan flow 0.95, OPR 27) instead of from tau.
c = op('Cruise FL350', 1.00, 0, 10668, 0.78, eng.F_TO);
c.F = 21.0e3; c.mcorr = 0.95; c.OPR = 27.0; c.tau_stage = 1.0;
ops = [ops c];
end

function s = op(name, tau, tmin, alt, M, FTO)
s = struct('name',name,'tau',tau,'tmin',tmin,'alt',alt,'M',M, ...
           'F',tau*FTO,'mcorr',[],'OPR',[],'tau_stage',tau);
end
