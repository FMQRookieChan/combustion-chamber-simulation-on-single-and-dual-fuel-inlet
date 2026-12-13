function run_air_split_fields(fracs, dx)
%RUN_AIR_SPLIT_FIELDS  Take-off (max power) cold-flow and reacting fields of
%   the DAC for several upper (pilot) / lower (main) dome AIR splits, for the
%   flow diagrams of plot_air_split_fields.
%   fracs = pilot share of the dome air (total dome air 60 % of liner air).
%   Saves results/airfield_<f>.mat with the air flow (stream function,
%   velocity), the reacting fields (T, phi, NO) and the take-off result P.
if nargin < 1 || isempty(fracs), fracs = [0.15 16/60 0.40 0.50 0.65 0.80]; end
if nargin < 2, dx = 1.25e-3; end
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
outdir = fullfile(here, 'results');
eng = size_engine(engine_data());  ops = operating_points(eng);
cal = model_calibration();
opts.npass = 2;
opts.react = struct('verbose', false, 'Cpdf', cal.Cpdf, 'Cnox', cal.Cnox, 'Ceps', cal.Ceps);
for q = 1:numel(fracs)
    cfg  = combustor_config('DAC', dx, struct('pilot_frac', fracs(q)));
    flow = coldflow_ns2d(cfg, struct('verbose', false));
    [P, R] = combustor_point(cfg, flow, eng, ops(4), opts);
    F.frac = fracs(q);  F.name = cfg.name;  F.P = P;
    F.psi = flow.psi;  F.uc = flow.uc;  F.vc = flow.vc;  F.Vj = R.Vj;
    F.hole_split = flow.hole_split;  F.hole_stage = cfg.hole_stage;  F.hole_names = cfg.hole_names;
    F.T = R.T;  F.phi = R.phi;  F.NO = R.Yno;
    save(fullfile(outdir, sprintf('airfield_%03d.mat', round(1000*fracs(q)))), 'F', '-v7');
    fprintf('air fields pilot share %.3f: EI NOx %.2f, Tmax %.0f K\n', fracs(q), P.EI_NOx, P.Tmax);
end
end
