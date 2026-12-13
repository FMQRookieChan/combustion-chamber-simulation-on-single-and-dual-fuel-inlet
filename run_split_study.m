function S = run_split_study(fracs, dx)
%RUN_SPLIT_STUDY  DAC parameter study: share of the dome air between the
%   upper (outer, pilot) and lower (inner, main) inlet.
%
%   S = run_split_study()            runs the default settings
%   S = run_split_study(fracs, dx)   fracs = pilot share of the dome air
%
%   The total dome air stays at 60 % of the flame-tube air (film 16 % and
%   dilution 24 % unchanged), the fuel staging is unchanged (pilot only below
%   50 % thrust, 30/70 pilot/main above) and the main stage stays premixed,
%   so only the upper/lower air ratio changes. Baseline: pilot 16 %, main
%   44 % -> f = 0.267, upper/lower = 0.36. Each case runs the five operating
%   points of run_comparison with the SAC-calibrated constants and is saved
%   to results/split_<f>.mat; split_study_report tabulates and plots them.
if nargin < 1 || isempty(fracs), fracs = [0.15 16/60 0.40 0.50 0.65 0.80]; end
if nargin < 2, dx = 1.25e-3; end
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
outdir = fullfile(here, 'results');  if ~exist(outdir, 'dir'), mkdir(outdir); end
eng = size_engine(engine_data());  ops = operating_points(eng);
cal = model_calibration();
opts.npass = 2;
opts.react = struct('verbose', false, 'Cpdf', cal.Cpdf, 'Cnox', cal.Cnox, 'Ceps', cal.Ceps);
for q = 1:numel(fracs)
    f = fracs(q);
    cfg  = combustor_config('DAC', dx, struct('pilot_frac', f));
    flow = coldflow_ns2d(cfg, struct('verbose', false));
    clear P
    for k = 1:numel(ops)
        P(k) = combustor_point(cfg, flow, eng, ops(k), opts); %#ok<AGROW>
    end
    c.frac = f;  c.ratio = f/(1 - f);  c.cfg = cfg;  c.P = P;
    c.lto = lto_summary(P(1:4), eng);  c.Kmix = flow.Kmix;
    S(q) = c; %#ok<AGROW>
    save(fullfile(outdir, sprintf('split_%03d.mat', round(1000*f))), 'c', '-v7');
    fprintf('pilot share %.3f (upper/lower %.2f): LTO NOx %.1f g/kN, TO EI NOx %.2f, idle EI CO %.1f, TO dP0 %.2f %%\n', ...
            f, c.ratio, c.lto.DpFoo_NOx, P(4).EI_NOx, P(1).EI_CO, 100*P(4).dP0);
end
end
