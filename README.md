# Single (SAC) vs dual (DAC) fuel-inlet aircraft combustor — 2-D CFD in MATLAB

This model compares a single-annular and a double-annular combustor installed in the same CFM56-5B4 engine (A320, 27,000 lbf / 120.1 kN). Each combustor is modelled as a **complete combustor module**: compressor-exit diffuser, dump and plenum, outer and inner annuli, flame tube with dome, swirlers, fuel nozzles, film and dilution holes, converging exit to the turbine, and annulus bleeds.

| | Layout | Fuel inlets | Flame tube |
|---|---|---|---|
| **SAC** | the aero-engine combustor of von der Bank et al., CEAS-2007-135, Figs. 15–16 | 1 dome, spray nozzle (dome runs rich) | 190 mm long; film, primary and dilution holes |
| **DAC** | same casing; flame tube with stacked domes as in the CFM56 DAC sections | outer **pilot** dome (spray), inner **main** dome (lean, premixed) with splitter | 155 mm long (shorter); film and dilution holes |

Both combustors share the same diffuser, casing, bleed and 56 mm turbine-nozzle exit, and run in the **same engine cycle**. Every difference in emissions, fuel burn, thrust and pressure therefore comes from the flame tube. Emissions are compared with the ICAO Emissions Databank for the CFM56-5B4/P (SAC) and CFM56-5B4/2P (DAC).

## How to run

```matlab
>> run_comparison          % MATLAB R2016b+ or GNU Octave 7+
```

* Default grid: Δx = 1.25 mm, 216 × 100 cells per module. It takes **~40 min in Octave** with the stored constants, including the spray-main sensitivity run (`SENSITIVITY = true`), less in MATLAB.
* `QUICK = true` (top of `run_comparison.m`) runs a 2.5 mm grid in about 8 min, for a first look.
* `RECALIBRATE = true` re-fits the three model constants on the SAC (adds about 30 min). Do this after editing the SAC geometry, the grid or the chemistry.
* Output goes to `results/`: `report.txt` (all tables), `operating_points.csv`, `results.mat` and nine figures `fig1…fig9.png`.
* To redraw the figures only: `load results/results.mat; plot_results(res, 'results')`.
* Earlier flame-tube-only models are still available for comparison: `combustor_config('SAC-LINER')`, `('DAC-PATENT')` (US 4,194,358, inner pilot) and `('DAC-CFM')`.

## Files

| File | Role |
|---|---|
| `run_comparison.m` | Driver: runs every case, writes the report, tables and figures |
| `casing_geometry.m` | **Full-module geometry** (SAC and DAC): walls, domes, nozzles, swirlers, holes, air split, bleeds. Dimensions are documented in the header |
| `combustor_config.m` | Selects the geometry; also holds the earlier flame-tube-only slot models |
| `fuel_staging.m` | Fuel split: SAC 100 % dome; DAC pilot-only below 50 % thrust, 30/70 pilot/main above |
| `coldflow_ns2d.m` | 2-D incompressible Navier–Stokes (staggered MAC grid, projection method, Cholesky pressure solve). Internal walls are handled by face classification, with prescribed suction/injection at openings, annulus bleeds and a separate pressure level per connected region |
| `reacting_flow2d.m` | Reacting flow: mixture fraction, fuel, CO, NO transport; two-step Westbrook–Dryer kerosene chemistry; eddy-dissipation model; presumed β-PDF for NO and CO |
| `thermo.m`, `h_of_T.m`, `T_of_h.m` | Jet-A (C₁₂H₂₃) properties, kinetics constants, enthalpy table |
| `engine_data.m`, `size_engine.m` | CFM56-5B4 cycle data; airflow sized to the take-off thrust |
| `cycle_inlet.m`, `cycle_thrust.m`, `solve_fuel.m`, `isa_atm.m` | Two-spool turbofan cycle: fan/booster/HPC → combustor → HPT/LPT → nozzles |
| `operating_points.m` | ICAO LTO modes (idle 7 %, approach 30 %, climb 85 %, take-off 100 %) + cruise FL350, M0.78 |
| `combustor_point.m` | Couples the CFD and the cycle at one operating point (fuel ↔ thrust ↔ η_c ↔ ΔP) |
| `icao_reference.m` | ICAO Emissions Databank values for the real SAC and DAC engines, plus CAEP NOx limits |
| `calibrate_model.m`, `model_calibration.m` | The three model constants, fitted on the SAC only |
| `run_sensitivity.m` | DAC with a spray main stage (`DAC-SPRAY`), bracketing main-stage mixing |
| `run_split_study.m`, `split_study_report.m` | DAC upper (pilot) / lower (main) dome air-split study → `results/split_study.csv`, `fig10_split_study.png` |
| `lto_summary.m`, `write_csv.m`, `plot_results.m` | LTO totals, CSV table, figures |
| `report/SAC_vs_DAC_theory.tex`, `.pdf` | Theory report: every equation with its derivation and the code that implements it; full source in the appendix (compile with `pdflatex` from `report/`) |

## Geometry

The module follows the combustor computed with LES (AVBP) and RANS (N3S-Natur) in **CEAS-2007-135, Figs. 15–16**:
* compressor-exit flow enters a pre-diffuser from the left;
* it dumps into the plenum ahead of the dome;
* part of the air passes the swirler(s) around the fuel nozzle; the rest flows round the flame tube in the outer and inner annuli;
* the annuli feed the film, primary and dilution holes;
* the flame tube converges towards the turbine-nozzle exit;
* the remaining annulus air leaves as bleed (the article imposes an inner air-bleed boundary).

All dimensions are per unit circumference (2-D) and scaled to the CFM56-5B4 cycle airflow.

| | SAC | DAC |
|---|---|---|
| Compressor-exit channel / pre-diffuser | 20 mm → 36 mm over 55 mm (area ratio 1.8); ~135 m/s, Mach 0.24 at take-off | same |
| Dome face position / flame-tube length | x = 80 mm / 190 mm | x = 115 mm / 155 mm |
| Dome height | 80 mm | 102 mm |
| Turbine-nozzle (exit) height | 56 mm | 56 mm |
| Swirl cups | 1, at mid-height; nozzle body 6 mm; swirler passages 8 mm at ±45° | pilot (outer) 5 mm body, 6 mm passages; main (inner) 7 mm body, 9 mm passages; 30 mm splitter between |
| Liner holes | film (dome corners), primary at x = 125 mm, dilution at 195 mm, on both liners | film (dome corners), dilution at 185 mm, on both liners |
| Design air split (flame-tube air) | dome 28 %, film 18 %, primary 24 %, dilution 30 % | pilot 16 %, main 44 %, film 16 %, dilution 24 % |
| Fuel injection | dome spray nozzle; the dome runs rich (φ ≈ 1.1 at take-off) | pilot: spray nozzle; main: fuel mixed into the main swirler air (lean, φ ≈ 0.5) |
| Bleed | 12 % of compressor flow leaves the annuli (HPT cooling air, as in the cycle) | same |

**Layout sources:**
* **SAC:** the article's Figs. 15–16, and the generic SAC schematic you supplied.
* **DAC:** your figures (b) and (d) (pilot stage outer, main stage inner, splitter between them, shorter liner) and (c) (SAC "rich burning", DAC "lean burning").

**Not represented in 2-D:** the fuel-nozzle stem crossing the outer annulus (a discrete 3-D object), effusion cooling (also left out of the article's LES), and shingle tiles.

## What the model does

**1. Geometry.** Each module is a 2-D axial-radial plane on a Cartesian grid. Wall cells (casing, diffuser, liners, dome, nozzle bodies, splitter) are marked solid.

**2. Air through the openings.** Each swirler, film slot and hole carries its design share of the air, as in a 1-D liner flow-network model (CEAS-2007-135, Fig. 3). Each opening **removes** its air from the annulus or plenum side of the wall (suction faces) and **injects** it into the flame tube on the other side. Liner holes inject at the liner jet velocity V_j; swirlers inject at ±45° over the passage height. A pressure-driven split was tried first, with holes cut through the walls. In 2-D with a constant eddy viscosity the few-cell holes were dominated by viscous losses, and the split could not be controlled.

**3. Cold flow.** The 2-D incompressible Navier–Stokes equations are solved on a staggered grid by the projection method:
* faces are classified as open, wall-normal (zero or prescribed suction/injection) or ghost (no-slip mirror);
* the annulus bleed is a prescribed outflow, and the flame-tube exit is a zero-gradient outflow;
* the plenum/annulus region and the flame tube are connected only through the openings, so each region gets its own pressure level;
* eddy viscosity is ν_t = 0.003·U_in·H_exit in the flame tube and 0.2× that in the narrow diffuser and annulus passages.

The solution is non-dimensional (velocity / compressor-exit velocity U_in), so it is computed once per geometry.

**4. Reacting flow.** It uses the cold-flow mass flux. Transport equations are solved for mixture fraction and its variance, unburnt fuel (eddy-dissipation model with ε/k = max(0.3·|S|, C_eps·U_in/H_exit)), CO (Westbrook–Dryer oxidation relaxing to equilibrium, averaged over a β-PDF), and thermal NO (Zeldovich, β-PDF). Temperature follows from energy conservation.

**5. Pressure.** Total-pressure loss from the compressor exit to the turbine inlet is the sum of four parts:
* compressor exit → annulus static at the openings (diffuser, dump, annulus; CFD);
* the liner orifice drop, 0.5·ρ·V_j², with V_j from the 20 mm total effective open area;
* flame tube → turbine inlet (CFD);
* the heat-addition (Rayleigh) loss.

The model reports P₄ (total) and p₄ (static) at the turbine inlet.

**6. Engine coupling.** The cycle gives T₃, P₃ and the core airflow. A fuel flow is found for the required thrust; the CFD returns η_c and ΔP₀; the loop repeats until they agree. Less efficient or lossier combustors therefore show up as **higher fuel flow and TSFC at the same thrust**. The run also reports **thrust at equal fuel flow**.

## Calibration and validation

The engine cycle is matched to the ICAO certified fuel flows of the CFM56-5B4/P. On the final full-module run the SAC is within 2–3 % at approach, climb and take-off, and 13 % low at idle; cruise TSFC is 0.60 lb/lbf·h. Three combustion-model constants are fitted on the **SAC only**:
* `Ceps` (minimum turbulence frequency, which controls fuel burn-out) is fitted to the SAC take-off EI HC of 0.2 g/kg.
* `Cpdf` (CO quench) is fitted to the SAC idle EI CO of 23.4 g/kg.
* `Cnox` (NO formed by routes other than Zeldovich) is fitted to the SAC take-off EI NOx of 28.0 g/kg.

The DAC never enters the calibration, so **every DAC result, and every DAC-vs-SAC difference, is a prediction**.

## Results (default grid, `results/report.txt`)

### Air split and pressure loss (take-off)

| Total-pressure loss, % of P₃ | SAC | DAC |
|---|---|---|
| Diffuser + dump + annulus (CFD) | 4.15 | 3.41 |
| Liner orifice (0.5ρV_j², V_j ≈ 117 m/s) | 2.85 | 2.85 |
| Flame tube → turbine inlet (CFD) | −0.45 | −0.18 |
| Heat release (Rayleigh) | 0.65 | 0.66 |
| **Total ΔP₀/P₃** | **7.19** | **6.75** |
| Exit total pressure P₄ | 2.592 MPa | **2.604 MPa** (+0.5 %) |
| Exit static pressure p₄ | 2.572 MPa | 2.584 MPa |

The DAC dome sits further downstream, so the dump and plenum are longer and the flow enters the annuli more gently. Its diffuser-plus-dump loss is therefore 0.7 percentage points lower, and P₄ is about 0.5 % higher at every operating point.

### Emissions

| ICAO LTO cycle, Dp/Foo [g/kN] | Model SAC | Model DAC | Model Δ | ICAO SAC | ICAO DAC | ICAO Δ |
|---|---|---|---|---|---|---|
| **NOx** | 36.4 | **10.5** | **−71 %** | 47.0 | 32.0 | −32 % |
| CO | 27.5 | 9.9 | −64 % | 34.3 | 86.6 | +152 % |
| HC | 0.2 | 0.1 | – | 6.8 | 9.5 | +39 % |
| Fuel per LTO [kg] | 392.1 | 389.5 | −0.7 % | 408.1 | 442.1 | +8.3 % |
| Margin to CAEP/8 NOx (46.9 g/kN) | +22 % | **+78 %** | | 0 % | +32 % | |

| EI NOx [g/kg] | SAC | DAC (main premixed) | DAC (main spray, sensitivity) | ICAO SAC → DAC |
|---|---|---|---|---|
| Take-off | 28.0 (calibrated) | 6.4 (−77 %) | 25.8 (−8 %) | 28.0 → 18.4 (−34 %) |
| Climb | 21.1 | 3.8 (−82 %) | 17.9 (−15 %) | 23.2 → 13.6 (−41 %) |
| LTO Dp/Foo | 36.4 | 10.5 (−71 %) | 33.1 (−9 %) | 47.0 → 32.0 (−32 %) |

**Why NOx falls.** The SAC dome runs rich (φ ≈ 1.1). The flame reaches 2,514 K where the primary jets mix the rich gas through stoichiometric. The DAC's main stage (44 % of the air, 70 % of the fuel at high power) burns lean at φ ≈ 0.5. Its peak temperature is only 1,861 K and its residence time is 16 % shorter (2.8 vs 3.3 ms). Thermal NO depends exponentially on temperature, so NOx collapses. This is the "rich burning" SAC versus "lean burning" DAC distinction in the CFM56 comparison.

**How much it falls depends on main-stage mixing.**
* **Fully premixed main (the default):** the idealised lean limit, −71 % over the LTO cycle.
* **Main fuel sprayed from the nozzle tip:** the main burns as a diffusion flame through stoichiometric pockets, giving only −9 %.
* **The certificated DAC (−32 %)** lies between the two, as expected for a real lean swirl cup. The two runs bracket the result. **Read −71 % as an upper bound**, not a prediction of the production engine.

**Low-power CO.** DAC idle CO is 8.5 g/kg against the SAC's 23.2. In the model the pilot zone, with 16 % of the air, runs richer and hotter (φ ≈ 0.5) than the SAC dome (φ ≈ 0.3), so CO burns out. ICAO shows the opposite for the production DAC (40 vs 23 g/kg): its pilot gas is quenched by the cold air of the unfuelled main dome, and its liner has more cooling area. The model does not capture that.

### Fuel consumption, efficiency and thrust

| | Idle | Approach | Climb | Take-off | Cruise |
|---|---|---|---|---|---|
| Fuel flow SAC → DAC [kg/s] | 0.0901 → 0.0889 | 0.3202 → 0.3185 | 0.9539 → 0.9513 | 1.1630 → 1.1600 | 0.3606 → 0.3599 |
| TSFC change | −1.3 % | −0.5 % | −0.3 % | −0.3 % | −0.2 % |
| Combustion efficiency SAC / DAC | 0.9946 / 0.9980 | 0.9999 / 0.9999 | 0.9999 / 1.0000 | 0.9998 / 1.0000 | 0.9998 / 0.9998 |
| DAC thrust at SAC fuel flow | (+2.5 %)* | (+5.4 %)* | +0.3 % | +0.2 % | +0.2 % |

\*At idle and approach the core nozzle runs near or below ambient pressure in this simple cycle model, so thrust there is over-sensitive to fuel flow. Treat these two values as qualitative.

With combustion efficiency near 100 % for both, fuel and thrust differences come from **pressure loss**. The DAC's 0.45-point lower ΔP₀ gives a higher P₄, more turbine expansion, and 0.2–0.3 % less fuel at climb, take-off and cruise: 1,296 vs 1,298 kg/h at cruise. At idle the DAC's better pilot burn-out adds a further 1 %.

### Exit temperature
* **Pattern factor at high power:** 0.26 for the DAC against 0.40 for the SAC. The DAC's lean main stage spreads the heat release over the whole dome height, while the SAC concentrates it in a hot core.
* **Pilot-only operation:** the DAC exit is skewed to the outer side (pattern factor about 1.0, at low T₄ of 720–1,020 K). This is why the DAC needs staging logic.

**Grid check.** The `QUICK` run (2.5 mm cells, twice the default size) gives the same conclusions. LTO NOx changes by −70 % (premixed main) and −9 % (spray main), against −71 % and −9 % on the default grid. DAC take-off fuel flow is 0.3 % (default grid) and 0.1 % (coarse grid) below the SAC's.

**Bottom line.** In the full combustor module the dual-inlet DAC cuts NOx substantially. The bracket is −9 % to −71 % over the LTO cycle depending on how well the main stage mixes; the production engine shows −32 %. It does this without a fuel-burn penalty: its lower pressure loss gives a slightly higher P₄ and 0.2–0.3 % lower fuel flow at high power. It also flattens the high-power exit temperature profile. The cost is a very uneven exit profile when the pilot runs alone, and a design whose NOx depends strongly on main-stage fuel/air mixing.

## DAC upper/lower inlet air-split study

`run_split_study; split_study_report` varies the share of the dome air between the upper (outer, pilot) and lower (inner, main) inlet. Total dome air stays 60 % of the flame-tube air, and fuel staging is unchanged (pilot only below 50 % thrust, 30/70 above).

| Pilot : main air [%] | 9:51 | **16:44 (baseline)** | 24:36 | 30:30 | 39:21 | 48:12 |
|---|---|---|---|---|---|---|
| Main φ at take-off | 0.45 | 0.52 | 0.64 | 0.77 | 1.10 | 1.93 |
| Pilot φ at idle | 0.96 | 0.54 | 0.36 | 0.29 | 0.23 | 0.19 |
| LTO NOx [g/kN] (SAC 36.4) | 17.0 | **10.5** | 10.6 | 24.2 | 124.7 | 63.9 |
| Take-off EI NOx [g/kg] (SAC 28.0) | 10.8 | **6.4** | 8.8 | 30.7 | 65.2 | 48.3 |
| Idle EI CO [g/kg] (SAC 23.2) | 3.2 | **8.5** | 13.9 | 15.9 | 23.4 | 48.7 |
| Take-off ΔP₀/P₃ [%] (SAC 7.19) | 6.64 | **6.75** | 6.87 | 6.98 | 7.18 | 7.40 |
| Take-off fuel [kg/s] (SAC 1.1630) | 1.1594 | **1.1600** | 1.1608 | 1.1615 | 1.1627 | 1.1642 |
| Take-off pattern factor (SAC 0.40) | 0.24 | **0.26** | 0.31 | 0.36 | 0.45 | 0.56 |

NOx is set by the main stage's equivalence ratio at high power. It is lowest when the main burns lean (φ ≈ 0.5–0.65, splits 16:44 to 24:36). It peaks when the main reaches stoichiometric (39:21). It falls again once the main runs rich (48:12), where oxygen limits thermal NO, but CO and pattern factor are then poor. Moving air to the upper inlet also makes the idle pilot leaner, so idle CO rises steadily. The baseline 16:44 sits at the NOx minimum with idle CO well below the SAC's.

### Air-split flow diagrams

`run_air_split_fields; plot_air_split_fields` reruns take-off for each air split and draws `results/fig14_air_split_flow.png`, with one row per air split. The columns are:
- air speed and streamlines, with the air entering each dome in kg/s;
- the fuel–air field;
- the temperature.

The report (Section 10.2) also describes the air path through the model and gives the take-off air budget per opening.

## DAC fuel-split study (fuel per inlet)

`run_fuel_split_study; fuel_split_report` varies the share of the FUEL sent to the upper (pilot) and lower (main) inlet in the staged modes (climb, take-off, cruise). The geometry and air split stay at the baseline (16:44). Idle and approach always run on the pilot only. Outputs: `results/fuel_split_study.csv`, `results/fuel_split_modes.csv` (fuel per inlet in every mode, baseline) and `results/fig11_fuel_split.png`. `combustor_point` now also returns `P.zone.<stage>.Tmax/Tprim` (peak and primary-zone temperature above/below the dome splitter).

| Pilot : main fuel [%] (take-off) | 100:0 | 70:30 | 50:50 | 40:60 | **30:70 (baseline)** | 20:80 | 10:90 |
|---|---|---|---|---|---|---|---|
| Upper / lower inlet fuel [kg/s] | 1.159 / 0 | 0.814 / 0.349 | 0.580 / 0.580 | 0.464 / 0.696 | **0.348 / 0.812** | 0.232 / 0.928 | 0.116 / 1.044 |
| φ pilot / main | 2.06 / 0 | 1.45 / 0.23 | 1.03 / 0.37 | 0.82 / 0.45 | **0.62 / 0.52** | 0.41 / 0.60 | 0.21 / 0.67 |
| Peak T pilot / main zone [K] | 2552 / 1740 | 2537 / 1909 | 2259 / 1864 | 2035 / 1840 | **1807 / 1861** | 1779 / 1990 | 1796 / 2113 |
| T4 [K] / pattern factor | 1502 / 0.96 | 1503 / 0.55 | 1503 / 0.33 | 1503 / 0.27 | **1503 / 0.26** | 1503 / 0.31 | 1503 / 0.38 |
| P4 [MPa] / ΔP₀/P₃ [%] | 2.612 / 6.48 | 2.606 / 6.69 | 2.605 / 6.74 | 2.604 / 6.75 | **2.604 / 6.75** | 2.605 / 6.74 | 2.605 / 6.72 |
| Thrust at baseline fuel [kN] | 120.20 | 119.90 | 120.11 | 120.10 | **120.10** | 120.10 | 120.11 |
| EI NOx / CO / HC [g/kg] | 32.7 / 0.37 / 0.42 | 26.2 / 9.8 / 0.15 | 17.8 / 0.06 / 0.03 | 11.9 / 0.03 / 0.02 | **6.4 / 0.03 / 0.03** | 4.2 / 0.05 / 0.05 | 10.0 / 0.28 / 0.07 |
| LTO NOx [g/kN] | 43.9 | 35.1 | 23.7 | 16.8 | **10.5** | 7.4 | 10.3 |
| Cruise EI CO [g/kg] | 0.3 | 164.6 | 41.1 | 5.2 | **0.9** | 0.9 | 7.4 |

NOx falls as fuel moves to the lower (main) inlet, to a minimum at 20:80, where both domes burn lean (φ ≈ 0.4–0.6). At 10:90 the main becomes the hottest zone and NOx rises again. Splits with little main fuel (70:30, 50:50) leave the main below its lean limit (φ 0.23–0.37), so CO rises sharply, worst at cruise. The model has no blow-out criterion, so the real engine would not run there. Thrust, fuel, T4 and P4 barely change (≤ 0.2 %), because fuel is set for the rated thrust and the loss changes only through heat-release distribution.

### Take-off field diagrams

`run_fuel_split_fields; plot_fuel_split_fields` reruns take-off for each fuel split and draws two figures. `results/fig12_fuel_split_fields.png` shows, for each split, the local equivalence ratio (where the fuel goes), the temperature and the NO. `results/fig13_fuel_flow_diagram.png` is the baseline 30:70 module, showing streamlines, the fuel and air entering each inlet, and compressor-to-turbine flow, temperature and pressure.

## Limitations: read before quoting numbers

* **2-D plane.** The real flow is 3-D and swirling. Discrete holes become slots, the fuel-nozzle stem and effusion cooling are omitted, and the eddy viscosity is a simple constant (reduced in the narrow passages). Treat the results as trends and comparisons, not certification values.
* **Openings carry their design air split.** This is the 1-D network approach, not a CFD prediction of the split. The orifice loss uses the 20 mm effective open area.
* **DAC NOx depends strongly on main-stage mixing.** The two limits are bracketed above. The default (premixed) overstates the NOx benefit of the production DAC.
* **DAC low-power CO and HC are not reproduced.** ICAO shows the production DAC with much higher idle and approach CO and HC (pilot quench by main-dome air); the model gives lower CO than the SAC. SAC idle HC (ICAO 4.6 g/kg) is also under-predicted, because spray evaporation and wall quench are not modelled.
* **Fuel per LTO.** The ICAO +8 % reflects the production DAC's higher certified idle and approach fuel flows (its CO and HC inefficiency and its idle schedule), which this model does not reproduce.
* **Cycle model.** The cycle uses fixed component efficiencies and simple part-power schedules. At idle and approach the core nozzle runs near or below ambient pressure, so core gross thrust is small and thrust there is over-sensitive to fuel flow.

## References
* R. von der Bank, N. Savary, M. Aldèn, M. Zedda, J. McGuirk, G. Cinque, *On the development of combustion systems and their design methodologies for the reduction of pollutant emissions from aero-engines – the European project INTELLECT D.M.*, 1st CEAS European Air and Space Conference, CEAS-2007-135: combustor module layout (Figs. 15–16), 1-D network modelling (Fig. 3), lean-burn air distribution.
* R. E. Stenger, *Double annular combustor configuration*, US Patent 4,194,358 (General Electric, 1980): alternative inner-pilot DAC layout (`combustor_config('DAC-PATENT')`).
* ICAO Aircraft Engine Emissions Databank (EASA), entries CFM56-5B4/P (3CM026), CFM56-5B4/2P (3CM021), CFM56-7B27 and -7B27/2, via the OpenAP engine database v2.6.
* CFM International, *CFM International's Double Annular Combustor Technology* (press release, 1999): DAC cuts NOx by an additional 35 % versus the SAC; pilot-only operation at low power.
* ICAO Annex 16 Vol. II / US 40 CFR 1031.60: CAEP/6 and CAEP/8 NOx standards.
* Westbrook & Dryer (1981), *Combust. Sci. Technol.* 27: two-step hydrocarbon oxidation.
* Magnussen & Hjertager (1976): eddy-dissipation combustion model.
* Turns, *An Introduction to Combustion*: Zeldovich thermal-NO kinetics.
* Griebel, Dornseifer & Neunhoeffer, *Numerical Simulation in Fluid Dynamics* (SIAM 1998): staggered-grid projection method.
* Lefebvre & Ballal, *Gas Turbine Combustion*, 3rd ed.: liner aerodynamics, pressure loss, pattern factor.
