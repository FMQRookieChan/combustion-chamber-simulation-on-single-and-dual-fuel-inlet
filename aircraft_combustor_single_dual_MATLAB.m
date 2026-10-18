%% AIRCRAFT COMBUSTOR: SINGLE VS DOUBLE FUEL INLET
% Inspried by:
% Agarwal, Kalenga & Ilunga, Processes 2025, 13, 124.
% DOI: https://doi.org/10.3390/pr13010124

clear; clc; close all;

%% 1. ARTICLE-BASED INPUTS (edit these values)
P.air_in       = 101300;       % Pa, article Table 6
P.Tair_single  = 445;          % K, article Table 6
P.Tair_double  = 458;          % K, article Table 6
P.Tfuel_single = 301;          % K, article Table 6
P.Tfuel_double = 305;          % K, article Table 6
P.FAR_single   = 0.026;        % fuel-air ratio, article Table 6
P.FAR_double   = 0.027;        % fuel-air ratio, article Table 6
P.air_speed    = 0.25;         % m/s, article Table 3
P.fuel_speed   = 0.18;         % m/s, article Table 4
P.turb_int     = 0.05;         % turbulence intensity = 5%
P.L            = 0.15719;      % m, liner length, article Table 1
P.L_primary    = 0.03020;      % m, primary zone length
P.L_dilution   = 0.06933;      % m, dilution zone length
P.area         = 0.05423;      % m^2, combustor sectional area
P.nx           = 180;          % axial grid points
P.nr           = 70;           % radial grid points
P.TmaxRise     = 950;          % K, adjustable effective heat-release scale
P.mdot_air     = 1.0;          % kg/s, illustrative normalization (not specified)
P.cp           = 1150;         % J/(kg K), effective hot-gas cp
P.Dax          = 0.0025;       % m^2/s, effective axial mixing coefficient
P.Drad         = 0.0010;       % m^2/s, effective radial mixing coefficient
P.referenceCal = true;         % display article results beside model estimates

%% 2. RUN BOTH CONFIGURATIONS
single = runCombustor(P, 1);
dual   = runCombustor(P, 2);

%% 3. PRINT SUMMARY
fprintf('\n===============================================================\n');
fprintf(' REDUCED-ORDER AIRCRAFT COMBUSTOR: SINGLE VS DOUBLE FUEL INLET\n');
fprintf('===============================================================\n');
fprintf('%-30s %14s %14s\n','Parameter','Single inlet','Double inlet');
fprintf('%-30s %14.4f %14.4f\n','Fuel-air ratio',single.FAR,dual.FAR);
fprintf('%-30s %14.2f %14.2f\n','Air inlet temperature (K)',single.Tair,dual.Tair);
fprintf('%-30s %14.2f %14.2f\n','Peak model temperature (K)',max(single.T(:)),max(dual.T(:)));
fprintf('%-30s %14.4f %14.4f\n','Mean outlet O2 fraction*', ...
    mean(single.YO2(:,end)),mean(dual.YO2(:,end)));
fprintf('%-30s %14.2f %14.2f\n','Model exit velocity (m/s)', ...
    mean(single.U(:,end)),mean(dual.U(:,end)));
fprintf('\n*O2 is a normalized illustrative scalar, not a validated species solution.\n');

if P.referenceCal
    fprintf('\nARTICLE REPORTED REFERENCE VALUES (Table 8 / Sections 3-4):\n');
    fprintf('Outlet pressure: single = 196.191 Pa; double = 292.509 Pa\n');
    fprintf('Thrust:          single = 0.261 N;     double = 0.390 N\n');
    fprintf('Reported changes: outlet pressure +49.04%%; thrust +48.3%%\n');
    fprintf(['Caution: these reported outlet pressures are reproduced as published; ', ...
             'the article does not make the pressure reference convention clear enough ', ...
             'to use them as absolute combustor static pressures.\n']);
end

%% 4. PLOTS: TEMPERATURE, PRESSURE, FUEL SCALAR, OXYGEN SCALAR
x = single.x; r = single.r;
figure('Name','Single vs double inlet: temperature','Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
nexttile;
contourf(x,r,single.T,24,'LineColor','none'); colorbar;
xlabel('Axial position x (m)'); ylabel('Normalized radius r/R');
title('Single fuel inlet: temperature (K)');
nexttile;
contourf(x,r,dual.T,24,'LineColor','none'); colorbar;
xlabel('Axial position x (m)'); ylabel('Normalized radius r/R');
title('Double fuel inlet: temperature (K)');

figure('Name','Pressure surrogate','Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
nexttile;
contourf(x,r,single.p/1000,24,'LineColor','none'); colorbar;
xlabel('Axial position x (m)'); ylabel('Normalized radius r/R');
title('Single inlet: relative pressure surrogate (kPa)');
nexttile;
contourf(x,r,dual.p/1000,24,'LineColor','none'); colorbar;
xlabel('Axial position x (m)'); ylabel('Normalized radius r/R');
title('Double inlet: relative pressure surrogate (kPa)');

figure('Name','Fuel scalar and oxygen scalar','Color','w');
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
nexttile; contourf(x,r,single.Yfuel,24,'LineColor','none'); colorbar;
title('Single inlet: fuel scalar'); xlabel('x (m)'); ylabel('r/R');
nexttile; contourf(x,r,dual.Yfuel,24,'LineColor','none'); colorbar;
title('Double inlet: fuel scalar'); xlabel('x (m)'); ylabel('r/R');
nexttile; contourf(x,r,single.YO2,24,'LineColor','none'); colorbar;
title('Single inlet: normalized O_2 scalar'); xlabel('x (m)'); ylabel('r/R');
nexttile; contourf(x,r,dual.YO2,24,'LineColor','none'); colorbar;
title('Double inlet: normalized O_2 scalar'); xlabel('x (m)'); ylabel('r/R');

figure('Name','Axial profiles','Color','w');
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
nexttile;
plot(x,mean(single.T,1),'LineWidth',1.8); hold on;
plot(x,mean(dual.T,1),'LineWidth',1.8); grid on;
xlabel('x (m)'); ylabel('Radial-mean T (K)');
title('Temperature'); legend('Single','Double','Location','best');
nexttile;
plot(x,mean(single.p,1)/1000,'LineWidth',1.8); hold on;
plot(x,mean(dual.p,1)/1000,'LineWidth',1.8); grid on;
xlabel('x (m)'); ylabel('Relative pressure (kPa)');
title('Pressure surrogate'); legend('Single','Double','Location','best');
nexttile;
plot(x,mean(single.U,1),'LineWidth',1.8); hold on;
plot(x,mean(dual.U,1),'LineWidth',1.8); grid on;
xlabel('x (m)'); ylabel('Axial velocity (m/s)');
title('Velocity surrogate'); legend('Single','Double','Location','best');

%% 5. OPTIONAL PARAMETER SWEEP: FUEL-AIR RATIO
FARs = linspace(0.021,0.042,9);
peakT1 = zeros(size(FARs)); peakT2 = peakT1;
for k = 1:numel(FARs)
    Pk = P;
    Pk.FAR_single = FARs(k);
    Pk.FAR_double = FARs(k);
    a = runCombustor(Pk,1);
    b = runCombustor(Pk,2);
    peakT1(k) = max(a.T(:));
    peakT2(k) = max(b.T(:));
end
figure('Name','Fuel-air ratio sweep','Color','w');
plot(FARs,peakT1,'o-','LineWidth',1.8); hold on;
plot(FARs,peakT2,'s-','LineWidth',1.8); grid on;
xlabel('Fuel-air ratio (FAR)'); ylabel('Peak surrogate temperature (K)');
title('Sensitivity to fuel-air ratio');
legend('Single inlet','Double inlet','Location','best');

%% ---------------- LOCAL FUNCTION ----------------
function S = runCombustor(P,nFuel)
% A steady 2-D reduced-order advection-diffusion-reaction model.
% x is axial position; r is normalized radius. Fuel injection is represented
% by Gaussian source terms. A smooth reaction sink consumes fuel and oxygen;
% heat release raises temperature. Pressure is a qualitative loss/heat-release
% surrogate, not a solution of compressible Navier-Stokes equations.

nx = P.nx; nr = P.nr; L = P.L;
x = linspace(0,L,nx);
r = linspace(0,1,nr);
[X,R] = meshgrid(x,r);
dx = x(2)-x(1); dr = r(2)-r(1);

if nFuel == 1
    FAR = P.FAR_single; Tair = P.Tair_single; Tfuel = P.Tfuel_single;
    injectionXs = 0.17*L;
    injectionRs = 0.50;
    spreadX = 0.055*L; spreadR = 0.20;
else
    FAR = P.FAR_double; Tair = P.Tair_double; Tfuel = P.Tfuel_double;
    injectionXs = [0.16*L, 0.36*L];
    injectionRs = [0.34, 0.68];
    spreadX = 0.065*L; spreadR = 0.22;
end

% Fuel distribution source(s), normalized to unit maximum.
source = zeros(nr,nx);
for j = 1:numel(injectionXs)
    source = source + exp(-((X-injectionXs(j))/spreadX).^2 ...
        -((R-injectionRs(j))/spreadR).^2);
end
source = source ./ max(source(:));
% The double-inlet case distributes fuel across two locations, rather than
% doubling the total fuel flow; total FAR remains the article's listed FAR.

% Initialize normalized fuel scalar and oxygen scalar.
Yfuel = zeros(nr,nx);
YO2 = 0.8*ones(nr,nx);
Yfuel(:,1) = 0.015;
% Smooth forward march: axial advection plus axial/radial mixing and reaction.
% This is numerically stable for these small, dimensionless mixing steps.
mixAx = min(0.18, P.Dax/(max(P.air_speed,0.25)*dx));
mixRad = min(0.12, P.Drad/(max(P.air_speed,0.25)*dr^2)*1e-3);
reactionRate = 2.0 + 8.0*(FAR/0.03);
for i = 2:nx
    prevF = Yfuel(:,i-1);
    prevO = YO2(:,i-1);
    d2F = [prevF(2)-prevF(1); prevF(1:end-2)-2*prevF(2:end-1)+prevF(3:end); prevF(end-1)-prevF(end)];
    d2O = [prevO(2)-prevO(1); prevO(1:end-2)-2*prevO(2:end-1)+prevO(3:end); prevO(end-1)-prevO(end)];
    inj = source(:,i);
    rate = reactionRate .* max(prevF,0) .* max(prevO,0);
    nextF = prevF + mixRad*d2F + 0.08*inj - 0.045*rate;
    nextO = prevO + mixRad*d2O - 0.025*rate;
    Yfuel(:,i) = max(0,min(1,nextF));
    YO2(:,i) = max(0,min(0.8,nextO));
end
% Mild axial smoothing emulates turbulent dispersion.
Yfuel = smooth2D(Yfuel, max(1,round(mixAx*4)));
YO2 = smooth2D(YO2, max(1,round(mixAx*4)));

% Heat release surrogate: reaction intensity from fuel, oxygen and injection.
reactionField = (Yfuel .* YO2) + 0.20*source;
reactionField = reactionField ./ max(reactionField(:)+eps);
% Distributed heat release mainly near the primary zone and fades downstream.
primaryWeight = exp(-max(X-P.L_primary,0)/(0.45*L));
heatField = reactionField .* (0.35 + 0.65*primaryWeight);
if nFuel == 2
    % Two injection points broaden the region of effective fuel-air interaction.
    heatField = 0.92*heatField + 0.08*source;
end
T = Tair + P.TmaxRise*(FAR/0.03)*heatField;
% Blend toward inlet temperature at the exit to mimic dilution air.
dilutionStart = min(0.72*L, P.L_primary+P.L_dilution);
dilutionFactor = 0.22*max(0,(X-dilutionStart)/(L-dilutionStart));
T = T.*(1-dilutionFactor) + Tair*dilutionFactor;

% Qualitative pressure field: axial pressure loss + local heat-release contribution.
% It is intentionally relative and must not be interpreted as absolute CFD pressure.
baseDrop = 9000*(X/L);
p = P.air_in - baseDrop + 900*heatField;
% The extra injector creates a slightly more even local pressure field.
if nFuel == 2
    p = p + 180*(source - mean(source(:)));
end

% Velocity surrogate from thermal expansion and the article's reported exit speeds.
% This scales the inlet field smoothly; it is not obtained from momentum equations.
if nFuel == 1
    uInRef = 103.6; uOutRef = 310.6; % article reported values
else
    uInRef = 114.4; uOutRef = 343.1; % article reported values
end
Umean = uInRef + (uOutRef-uInRef)*(X/L).^0.85;
U = Umean .* (0.94 + 0.12*(1-R).^2 + 0.03*source);
U = max(0,U);

S.x = x; S.r = r; S.T = T; S.p = p; S.U = U;
S.Yfuel = Yfuel; S.YO2 = YO2; S.FAR = FAR; S.Tair = Tair; S.Tfuel = Tfuel;
end

function A = smooth2D(A,nPass)
% Toolbox-free conservative-ish local averaging for display stability.
for n = 1:nPass
    B = A;
    B(2:end-1,:) = 0.25*A(1:end-2,:) + 0.50*A(2:end-1,:) + 0.25*A(3:end,:);
    A = B;
end
end
