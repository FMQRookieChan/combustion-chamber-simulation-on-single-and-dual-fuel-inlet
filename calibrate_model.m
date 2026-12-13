function cal = calibrate_model(cfg, eng, ops, ref, opts)
%CALIBRATE_MODEL  Fit the three model constants on the SAC (baseline) only.
%
%   Ceps : floor of the turbulence frequency eps/k (units Vj/Hexit), which
%          sets fuel burn-out in low-strain gas; fitted so the SAC take-off
%          EI HC equals the ICAO value of the CFM56-5B4/P (0.2 g/kg).
%   Cpdf : weight of the PDF-averaged CO-oxidation rate, fitted so the SAC
%          idle EI CO equals ICAO (23.4 g/kg).
%   Cnox : NOx multiplier, fitted so the SAC take-off EI NOx equals ICAO
%          (28.0 g/kg). The NO equation is linear, so one evaluation fixes it.
%   Fitted in this order (each mostly controls its own quantity). The DAC
%   is never used here, so the DAC results and the DAC-vs-SAC differences
%   are predictions. Must be called with cfg = combustor_config('SAC', dx).

assert(strcmp(cfg.type, 'SAC'), 'calibrate on the SAC only');
fprintf('\n[calibration on SAC] targets: take-off EI HC %.1f, idle EI CO %.1f, take-off EI NOx %.1f g/kg\n', ...
        ref.SAC.EI_HC(4), ref.SAC.EI_CO(1), ref.SAC.EI_NOx(4));
flow = coldflow_ns2d(cfg, struct('verbose', false));
o = opts;

% --- Ceps: secant on log(Ceps) vs log(take-off EI HC)
f = @(lx) logei(cfg, flow, eng, ops(4), setc(o, 'Ceps', exp(lx)), 'EI_HC');
x = secant(f, log([0.60 0.90]), log(ref.SAC.EI_HC(4)), 'Ceps', 'take-off EI HC');
cal.Ceps = exp(x);  o = setc(o, 'Ceps', cal.Ceps);

% --- Cpdf: secant on log(Cpdf) vs log(idle EI CO)
f = @(lx) logei(cfg, flow, eng, ops(1), setc(o, 'Cpdf', exp(lx)), 'EI_CO');
x = secant(f, log([0.15 0.25]), log(ref.SAC.EI_CO(1)), 'Cpdf', 'idle EI CO');
cal.Cpdf = exp(x);  o = setc(o, 'Cpdf', cal.Cpdf);

% --- Cnox: linear
P = combustor_point(cfg, flow, eng, ops(4), setc(o, 'Cnox', 1));
cal.Cnox = ref.SAC.EI_NOx(4)/P.EI_NOx;
fprintf('   take-off EI NOx (thermal only) %.2f g/kg -> Cnox = %.3f\n', P.EI_NOx, cal.Cnox);
end

function x = secant(f, x, target, name, what)
y = [f(x(1)) f(x(2))];
for it = 1:10
    if abs(y(2) - y(1)) < 1e-9, break; end
    xn = x(2) + (target - y(2))*(x(2) - x(1))/(y(2) - y(1));
    xn = min(max(xn, x(2) - 1.5), x(2) + 1.5);
    x = [x(2) xn];  y = [y(2) f(xn)];
    fprintf('   %s %.4f -> %s %.3f g/kg\n', name, exp(xn), what, exp(y(2)));
    if abs(y(2) - target) < 0.03, break; end
end
x = x(2);
end

function o = setc(o, name, v)
o.react.(name) = v;
end

function v = logei(cfg, flow, eng, op, o, field)
% log of an emission index at one operating point
P = combustor_point(cfg, flow, eng, op, o);
v = log(max(P.(field), 1e-4));
end
