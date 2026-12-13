function cal = model_calibration()
%MODEL_CALIBRATION  The three model constants, fitted on the SAC baseline only
%   (see calibrate_model.m; set RECALIBRATE = true in run_comparison to redo).
%   Ceps : floor of eps/k in units of Vj/Hexit (SAC take-off EI HC = ICAO)
%   Cpdf : weight of the PDF-averaged CO oxidation (SAC idle EI CO = ICAO)
%   Cnox : NOx multiplier for routes beyond Zeldovich (SAC take-off EI NOx = ICAO)
%   Values are for the full-module geometry (casing_geometry.m) on the
%   default grid dx = 1.25 mm.
cal.Ceps = 0.5204;     % -> SAC take-off EI HC 0.20 g/kg (ICAO 0.2)
cal.Cpdf = 0.2141;     % -> SAC idle EI CO 23.2 g/kg (ICAO 23.4)
cal.Cnox = 2.560;      % -> SAC take-off EI NOx 28.0 g/kg (ICAO 28.0)
end
