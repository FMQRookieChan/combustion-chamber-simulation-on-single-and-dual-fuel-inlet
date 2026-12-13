function write_csv(fn, res, types)
%WRITE_CSV  One row per combustor and operating point (portable, no toolbox).
f = {'T3','P3','W_comb','Wf','FAR','eta_c','dP0','P4','p4s','T4','PF','Tmax', ...
     'tres','F','TSFC','eta_th','eta_o','EI_NOx','EI_CO','EI_HC','NOx_gs', ...
     'Fg_core','Fg_bp','Vjet_core','Vjet_bp','P5','T5'};
fid = fopen(fn, 'w');
fprintf(fid, 'combustor,point');  fprintf(fid, ',%s', f{:});  fprintf(fid, '\n');
for t = 1:numel(types)
    P = res.(types{t}).P;
    for k = 1:numel(P)
        fprintf(fid, '%s,%s', types{t}, P(k).name);
        for q = 1:numel(f), fprintf(fid, ',%.6g', P(k).(f{q})); end
        fprintf(fid, '\n');
    end
end
fclose(fid);
end
