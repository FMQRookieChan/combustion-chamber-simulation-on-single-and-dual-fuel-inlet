function sens = run_sensitivity(res, eng, ops, opts, dx, logf)
%RUN_SENSITIVITY  DAC with the main-stage fuel sprayed from the nozzle tip
%   (DAC-SPRAY) instead of premixed into the main swirler air (DAC). The two
%   cases bracket the main-stage fuel/air mixing of a real lean DAC main
%   swirl cup. Appends a short table to the report.
cfg  = combustor_config('DAC-SPRAY', dx);
flow = coldflow_ns2d(cfg, struct('verbose', false));
for k = 1:numel(ops)
    P(k) = combustor_point(cfg, flow, eng, ops(k), opts);  %#ok<AGROW>
end
sens.cfg = cfg;  sens.P = P;  sens.lto = lto_summary(P(1:4), eng);
S = res.SAC;  D = res.DAC;  r = res.ref;  pc = @(a, b) 100*(a - b)/b;
fid = fopen(logf, 'a');
for f = [1 fid]
    fprintf(f, '\n SENSITIVITY: DAC main-stage fuel mixing (model)        SAC   DAC premixed   DAC spray  | ICAO DAC\n');
    fprintf(f, '   LTO NOx Dp/Foo [g/kN]                          %7.1f %8.1f (%+4.0f%%) %7.1f (%+4.0f%%) | %5.1f (%+4.0f%%)\n', ...
        S.lto.DpFoo_NOx, D.lto.DpFoo_NOx, pc(D.lto.DpFoo_NOx, S.lto.DpFoo_NOx), ...
        sens.lto.DpFoo_NOx, pc(sens.lto.DpFoo_NOx, S.lto.DpFoo_NOx), r.DAC.DpFoo_NOx, pc(r.DAC.DpFoo_NOx, r.SAC.DpFoo_NOx));
    fprintf(f, '   Take-off EI NOx [g/kg]                         %7.1f %8.1f (%+4.0f%%) %7.1f (%+4.0f%%) | %5.1f (%+4.0f%%)\n', ...
        S.P(4).EI_NOx, D.P(4).EI_NOx, pc(D.P(4).EI_NOx, S.P(4).EI_NOx), ...
        P(4).EI_NOx, pc(P(4).EI_NOx, S.P(4).EI_NOx), r.DAC.EI_NOx(4), pc(r.DAC.EI_NOx(4), r.SAC.EI_NOx(4)));
    fprintf(f, '   Climb EI NOx [g/kg]                            %7.1f %8.1f (%+4.0f%%) %7.1f (%+4.0f%%) | %5.1f (%+4.0f%%)\n', ...
        S.P(3).EI_NOx, D.P(3).EI_NOx, pc(D.P(3).EI_NOx, S.P(3).EI_NOx), ...
        P(3).EI_NOx, pc(P(3).EI_NOx, S.P(3).EI_NOx), r.DAC.EI_NOx(3), pc(r.DAC.EI_NOx(3), r.SAC.EI_NOx(3)));
    fprintf(f, '   Take-off fuel flow [kg/s]                      %7.4f %8.4f        %7.4f\n', S.P(4).Wf, D.P(4).Wf, P(4).Wf);
end
fclose(fid);
end
