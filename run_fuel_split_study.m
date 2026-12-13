function S = run_fuel_split_study(fp, dx)
%RUN_FUEL_SPLIT_STUDY  DAC parameter study: share of the FUEL sent to the
%   upper (outer, pilot) and lower (inner, main) inlet in the staged modes.
%
%   S = run_fuel_split_study()          runs the default settings
%   S = run_fuel_split_study(fp, dx)    fp = pilot share of the total fuel
%
%   The geometry and air split are the baseline DAC (pilot dome 16 %, main
%   dome 44 % of the flame-tube air), so one cold-flow solution serves all
%   cases. Below 50 % thrust (idle, approach) the DAC burns on the pilot
%   only and those points do not depend on fp; they are run once. Climb,
%   take-off and cruise are run for every fp. For each case the script
%   records, per inlet: fuel flow [kg/s] and % of total, the inlet
%   equivalence ratio, zone peak and primary-zone temperature; and for the
%   combustor/engine: T4, P4, pressure loss, efficiency, required fuel at the
%   rated thrust, the thrust obtained with the baseline fuel flow, and the
%   pollutants (EI NOx/CO/HC, g/s, LTO Dp/Foo). Saved to
%   results/fuelsplit_<fp>.mat; fuel_split_report tabulates and plots them.
if nargin < 1 || isempty(fp), fp = [1.00 0.70 0.50 0.40 0.30 0.20 0.10]; end
if nargin < 2, dx = 1.25e-3; end
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
outdir = fullfile(here, 'results');  if ~exist(outdir, 'dir'), mkdir(outdir); end
eng = size_engine(engine_data());  ops = operating_points(eng);
cal = model_calibration();
opts.npass = 2;
opts.react = struct('verbose', false, 'Cpdf', cal.Cpdf, 'Cnox', cal.Cnox, 'Ceps', cal.Ceps);

cfg0 = combustor_config('DAC', dx);
flow = coldflow_ns2d(cfg0, struct('verbose', false));

% low-power points (pilot only, independent of fp)
lowfile = fullfile(outdir, 'fuelsplit_low.mat');
if exist(lowfile, 'file')
    s = load(lowfile);  Plow = s.Plow;
else
    for k = 1:2, Plow(k) = combustor_point(cfg0, flow, eng, ops(k), opts); end %#ok<AGROW>
    save(lowfile, 'Plow', '-v7');
end

for q = 1:numel(fp)
    cfg = cfg0;  cfg.pilot_fuel = fp(q);
    cfg.name = sprintf('DAC, pilot:main fuel %.0f:%.0f', 100*fp(q), 100*(1 - fp(q)));
    clear P
    P(1:2) = Plow;
    for k = 3:numel(ops)
        P(k) = combustor_point(cfg, flow, eng, ops(k), opts);
    end
    c.fp = fp(q);  c.name = cfg.name;  c.P = P;
    c.lto = lto_summary(P(1:4), eng);
    S(q) = c; %#ok<AGROW>
    save(fullfile(outdir, sprintf('fuelsplit_%03d.mat', round(100*fp(q)))), 'c', '-v7');
    fprintf('pilot fuel %3.0f %%: TO Wf %.4f kg/s (pilot %.4f / main %.4f), T4 %.0f K, P4 %.3f MPa, EI NOx %.2f, EI CO %.2f g/kg\n', ...
            100*fp(q), P(4).Wf, fp(q)*P(4).Wf, (1 - fp(q))*P(4).Wf, P(4).T4, P(4).P4/1e6, P(4).EI_NOx, P(4).EI_CO);
end
end
