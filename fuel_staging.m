function frac = fuel_staging(cfg, thrust_frac)
%FUEL_STAGING  Fraction of total fuel sent to each fuel stage.
%   SAC: all fuel through the single dome injector.
%   DAC: pilot dome only at low power (idle, approach); above ~50 % thrust
%        the main (lean) dome is lit and takes most of the fuel. This follows
%        the staging in US 4,194,358 and in the CFM56-5B/-7B DAC: pilot only
%        for starting and idle, pilot kept lit at high power while the main
%        stage "consumes the majority of the fuel and the air".
%   cfg.pilot_fuel (optional) overrides the 0.30 pilot share above 50 %
%   thrust (fuel-split study, run_fuel_split_study.m).
switch cfg.type(1:3)
    case 'SAC'
        frac = struct('dome', 1);
    case 'DAC'
        if thrust_frac < 0.5
            frac = struct('pilot', 1.00, 'main', 0.00);
        else
            fp = 0.30;                           % pilot share of the fuel, staged modes
            if isfield(cfg, 'pilot_fuel'), fp = cfg.pilot_fuel; end
            frac = struct('pilot', fp, 'main', 1 - fp);
        end
end
end
