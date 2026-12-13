function run_fuel_split_fields(fp, dx)
%RUN_FUEL_SPLIT_FIELDS  Take-off (max power) reacting fields of the DAC for
%   several pilot/main fuel splits, for the diagrams of plot_fuel_split_fields.
%   Saves results/fuelfield_<fp>.mat with the fields T, phi, Z, NO, CO and
%   the take-off result P (per-inlet fuel flow, T4, P4, thrust, emissions).
if nargin < 1 || isempty(fp), fp = [1.00 0.70 0.50 0.40 0.30 0.20 0.10]; end
if nargin < 2, dx = 1.25e-3; end
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
outdir = fullfile(here, 'results');
eng = size_engine(engine_data());  ops = operating_points(eng);
cal = model_calibration();
opts.npass = 2;
opts.react = struct('verbose', false, 'Cpdf', cal.Cpdf, 'Cnox', cal.Cnox, 'Ceps', cal.Ceps);
cfg0 = combustor_config('DAC', dx);
flow = coldflow_ns2d(cfg0, struct('verbose', false));
for q = 1:numel(fp)
    cfg = cfg0;  cfg.pilot_fuel = fp(q);
    [P, R] = combustor_point(cfg, flow, eng, ops(4), opts);
    F.fp = fp(q);  F.P = P;
    F.T = R.T;  F.phi = R.phi;  F.Z = R.Z;  F.NO = R.Yno;  F.CO = R.Yco;  F.Tprofile = R.Tprofile;
    save(fullfile(outdir, sprintf('fuelfield_%03d.mat', round(100*fp(q)))), 'F', '-v7');
    fprintf('fields pilot fuel %3.0f %%: EI NOx %.2f, Tmax %.0f K\n', 100*fp(q), P.EI_NOx, P.Tmax);
end
end
