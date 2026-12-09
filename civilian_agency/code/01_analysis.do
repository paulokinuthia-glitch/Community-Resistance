/*==============================================================================
Project:   Civilian Protection (Macharia) - November 2026 pipeline
Script:    code/01_analysis.do
Author:    Paul Macharia
Created:   November 2026
Purpose:   Re-runs the analysis of final_analysis_revised.do (March 2026) and
           writes every table as an RTF file (opens and pastes into Word).
Input:     data/merged/analysis_data_extended.dta (fallback analysis_data.dta)
Output:    Civilian_Protection_November_2026/output/tables_rtf (one .rtf per table)
           Civilian_Protection_November_2026/output/figures (.png files)
Changes from the March version:
  1. Tables are .rtf in the layout of table2_h4a_results.rtf, not .csv.
  2. Granger chi2, df and p are exported; they were "See_log" before.
  3. H4b joint F-test is computed and reported (the old note was garbled).
  4. areg R2 is labelled R-squared; it includes the absorbed location dummies,
     so it is not a within-R2 (the old h2 header said R2_within).
  5. Time-varying hotspot: definition kept as before, but the share of
     observations coded as hotspots is reported next to the result.
  6. Graph colours are colourblind-safe.
==============================================================================*/

* --- Setup ---
set more off
set varabbrev off
version 16
set seed 20260301

if `"$PROJECT_ROOT"' == "" {
    global PROJECT_ROOT "C:/Users/paulo/ConferenceProject"
}
global PIPE_DIR    "$PROJECT_ROOT/Civilian_Protection_November_2026"
global DATA_MERGED "$PROJECT_ROOT/data/merged"
global OUT_DIR     "$PIPE_DIR/output"
global RTF_DIR     "$OUT_DIR/tables_rtf"
global FIG_DIR     "$OUT_DIR/figures"
global LOG_DIR     "$OUT_DIR/logs"

capture mkdir "$PIPE_DIR"
capture mkdir "$OUT_DIR"
capture mkdir "$RTF_DIR"
capture mkdir "$FIG_DIR"
capture mkdir "$LOG_DIR"

capture log close _all
log using "$LOG_DIR/01_analysis_nov2026.log", replace text

do "$PIPE_DIR/code/00_programs.do"

* Colourblind-safe palette (Okabe-Ito)
local cb_blue   "0 114 178"
local cb_orange "213 94 0"
local cb_green  "0 158 115"
local cb_gold   "230 159 0"
capture set scheme plotplainblind
if _rc != 0 {
    set scheme s2color
}

* ASCII "x" for interaction labels, as in table2_h4a_results.rtf
local times "x"

timer clear
timer on 1

/*------------------------------------------------------------------------------
  S0: LOAD DATA AND CONFIRM VARIABLES
------------------------------------------------------------------------------*/
display _newline "S0: Loading data"
capture use "$DATA_MERGED/analysis_data_extended.dta", clear
if _rc != 0 {
    display "Fallback: loading analysis_data.dta"
    use "$DATA_MERGED/analysis_data.dta", clear
}

confirm variable panel_id ym hotspot

* Remove duplicate panel_id-ym rows before xtset
bysort panel_id ym: generate byte _dup = _n
quietly count if _dup > 1
if r(N) > 0 {
    display "Dropping " r(N) " duplicate panel_id-ym observations"
    keep if _dup == 1
}
drop _dup
xtset panel_id ym

* Core variables: create only if missing
capture confirm variable violence_t
if _rc != 0 {
    generate violence_t = violence_deaths
    label variable violence_t "Violence deaths at time t"
}
capture confirm variable violence_lead1
if _rc != 0 {
    sort panel_id ym
    by panel_id: generate violence_lead1 = violence_deaths[_n+1]
    label variable violence_lead1 "Violence deaths at time t+1"
}
capture confirm variable violence_lag1_alt
if _rc != 0 {
    sort panel_id ym
    by panel_id: generate violence_lag1_alt = violence_deaths[_n-1]
    label variable violence_lag1_alt "Violence deaths at time t-1"
}
capture confirm variable protest_lag1
if _rc != 0 {
    sort panel_id ym
    by panel_id: generate protest_lag1 = protest_count[_n-1]
    label variable protest_lag1 "Protest count at time t-1"
}
capture confirm variable year
if _rc != 0 {
    generate year = year(dofm(ym))
    label variable year "Calendar year"
}

* Burstiness: compute from scratch only if absent (location level)
capture confirm variable burstiness_violence
if _rc != 0 {
    display "Calculating burstiness_violence"
    preserve
        collapse (mean) mean_viol=violence_t (sd) sd_viol=violence_t, by(panel_id)
        generate burstiness_violence = (sd_viol - mean_viol) / (sd_viol + mean_viol)
        replace burstiness_violence = . if (sd_viol == 0 & mean_viol == 0)
        keep panel_id burstiness_violence
        tempfile bv_file
        save `bv_file'
    restore
    merge m:1 panel_id using `bv_file', nogenerate update
}
capture confirm variable burstiness_protest
if _rc != 0 {
    display "Calculating burstiness_protest"
    preserve
        collapse (mean) mean_prot=protest_count (sd) sd_prot=protest_count, by(panel_id)
        generate burstiness_protest = (sd_prot - mean_prot) / (sd_prot + mean_prot)
        replace burstiness_protest = . if (sd_prot == 0 & mean_prot == 0)
        keep panel_id burstiness_protest
        tempfile bp_file
        save `bp_file'
    restore
    merge m:1 panel_id using `bp_file', nogenerate update
}

* SCDi classification: compute only if absent
capture confirm variable scdi_type
if _rc != 0 {
    display "Computing SCDi classification"
    bysort panel_id: egen mean_viol_loc = mean(violence_t)
    quietly summarize mean_viol_loc
    generate conflict_intensity = (mean_viol_loc - r(mean)) / r(sd)
    generate high_intensity = (conflict_intensity > 0) if !missing(conflict_intensity)

    bysort panel_id: egen sd_viol_loc = sd(violence_t)
    generate cv_viol = sd_viol_loc / mean_viol_loc if mean_viol_loc > 0
    quietly summarize cv_viol
    generate conflict_concentration = (cv_viol - r(mean)) / r(sd)
    generate clustered = (conflict_concentration > 0) if !missing(conflict_concentration)

    generate scdi_type = 1 if high_intensity == 1 & clustered == 1
    replace scdi_type = 2 if high_intensity == 1 & clustered == 0
    replace scdi_type = 3 if high_intensity == 0 & clustered == 1
    replace scdi_type = 4 if high_intensity == 0 & clustered == 0
    label define scdi_lbl 1 "Hot Spot" 2 "Widespread" 3 "Localized" 4 "Diffuse"
    label values scdi_type scdi_lbl
}

* Fail fast if anything the models need is missing
confirm variable violence_t violence_lead1 violence_lag1_alt protest_lag1 ///
    protest_count hotspot panel_id ym year burstiness_violence ///
    burstiness_protest scdi_type

quietly count
local n_total = r(N)
display "Total observations: " %12.0fc `n_total'
quietly count if !missing(violence_t, protest_lag1, violence_lag1_alt, hotspot)
display "Complete cases (main spec): " %12.0fc r(N)

/*------------------------------------------------------------------------------
  S1: DESCRIPTIVE STATISTICS -> descriptives.rtf
------------------------------------------------------------------------------*/
display _newline "S1: Descriptive statistics"

local desc_vars violence_t protest_count protest_lag1 hotspot ///
                burstiness_violence burstiness_protest
local desc_labs `""Violence (deaths), t" "Protest count, t" "Protest count, t-1" "Hotspot (1 = yes)" "Violence burstiness (B)" "Protest burstiness (B)""'

local cells `""Variable" "N" "Mean" "SD" "Min" "Max" "% zeros" "Var/Mean""'
tokenize `"`desc_labs'"'
local k = 0
foreach v of local desc_vars {
    local ++k
    local lab "``k''"
    quietly summarize `v'
    local n  = r(N)
    local mn = r(mean)
    local sd = r(sd)
    local lo = r(min)
    local hi = r(max)
    local vr = r(Var)
    local pz "-"
    local vm "-"
    if inlist("`v'", "violence_t", "protest_count") {
        quietly count if `v' == 0
        local pz = string(100 * r(N) / `n', "%5.1f")
        local vm = string(`vr' / `mn', "%9.2f")
    }
    local cells `"`cells' "`lab'" "`=string(`n', "%12.0fc")'" "`=string(`mn', "%9.4f")'" "`=string(`sd', "%9.4f")'" "`=string(`lo', "%9.2f")'" "`=string(`hi', "%12.2fc")'" "`pz'" "`vm'""'
}

pd_texttable, file("$RTF_DIR/descriptives.rtf") ncols(8) nheader(1) ///
    widths(2700 1300 1100 1100 1100 1400 1000 1000) ///
    cells(`cells') title("Descriptive statistics") ///
    notes("Statistics are computed over location-months." ///
    "Hotspot and burstiness are location-level attributes repeated across months." ///
    "Var/Mean is the variance-to-mean ratio, reported for the two count variables.")

/*------------------------------------------------------------------------------
  S2: H1 + H2 -> hotspot_summary.rtf, h2_persistence.rtf
------------------------------------------------------------------------------*/
display _newline "S2: Hotspot concentration and persistence"

quietly count if hotspot == 1
local n_hotspot = r(N)
local pct_hotspot = 100 * `n_hotspot' / `n_total'

bysort panel_id: generate byte _first_obs = (_n == 1)
quietly count if _first_obs
local n_total_locs = r(N)
quietly count if _first_obs & hotspot == 1
local n_hotspot_locs = r(N)
local pct_hotspot_locs = 100 * `n_hotspot_locs' / `n_total_locs'
drop _first_obs

quietly summarize violence_t
local viol_total = r(mean) * r(N)
quietly summarize violence_t if hotspot == 1
local viol_hotspot_total = r(mean) * r(N)
local viol_hotspot_share = 100 * `viol_hotspot_total' / `viol_total'

local cells `""Metric" "Value""'
local cells `"`cells' "Total location-months" "`=string(`n_total', "%12.0fc")'""'
local cells `"`cells' "Hotspot location-months" "`=string(`n_hotspot', "%12.0fc")'""'
local cells `"`cells' "Share of location-months in hotspots (%)" "`=string(`pct_hotspot', "%5.2f")'""'
local cells `"`cells' "Total locations" "`=string(`n_total_locs', "%12.0fc")'""'
local cells `"`cells' "Hotspot locations" "`=string(`n_hotspot_locs', "%12.0fc")'""'
local cells `"`cells' "Share of locations that are hotspots (%)" "`=string(`pct_hotspot_locs', "%5.2f")'""'
local cells `"`cells' "Share of violence (deaths) in hotspots (%)" "`=string(`viol_hotspot_share', "%5.2f")'""'

pd_texttable, file("$RTF_DIR/hotspot_summary.rtf") ncols(2) nheader(1) ///
    widths(5400 1800) ///
    cells(`cells') title("Spatial concentration of violence: hotspot summary") ///
    notes("Hotspot is the location-level classification in the analysis data.")

* H2: persistence with and without location fixed effects
quietly regress violence_t violence_lag1_alt, vce(cluster panel_id)
estimates store h2_ols
local h2_ols_b  = _b[violence_lag1_alt]
local h2_ols_se = _se[violence_lag1_alt]
local h2_ols_t  = `h2_ols_b' / `h2_ols_se'
local h2_ols_p  = 2 * ttail(e(df_r), abs(`h2_ols_t'))
local h2_ols_N  = e(N)
local h2_ols_r2 = e(r2)

areg violence_t violence_lag1_alt, absorb(panel_id) vce(cluster panel_id)
estimates store h2_locfe
local h2_b  = _b[violence_lag1_alt]
local h2_se = _se[violence_lag1_alt]
local h2_t  = `h2_b' / `h2_se'
local h2_p  = 2 * ttail(e(df_r), abs(`h2_t'))
local h2_N  = e(N)
local h2_r2 = e(r2)

pd_pfmt `h2_ols_p'
local h2_ols_pstr "`r(str)'"
pd_pfmt `h2_p'
local h2_pstr "`r(str)'"

local cells `""Model" "Violence (t-1)" "SE" "t" "p" "N" "R-squared""'
local cells `"`cells' "OLS (no FE)" "`=string(`h2_ols_b', "%7.4f")'" "`=string(`h2_ols_se', "%7.4f")'" "`=string(`h2_ols_t', "%7.3f")'" "`h2_ols_pstr'" "`=string(`h2_ols_N', "%12.0fc")'" "`=string(`h2_ols_r2', "%6.4f")'""'
local cells `"`cells' "Location FE (areg)" "`=string(`h2_b', "%7.4f")'" "`=string(`h2_se', "%7.4f")'" "`=string(`h2_t', "%7.3f")'" "`h2_pstr'" "`=string(`h2_N', "%12.0fc")'" "`=string(`h2_r2', "%6.4f")'""'

pd_texttable, file("$RTF_DIR/h2_persistence.rtf") ncols(7) nheader(1) ///
    widths(2200 1600 1000 1000 900 1400 1200) ///
    cells(`cells') title("H2: Temporal persistence of violence") ///
    notes("Dependent variable: violence at t. Standard errors clustered at the location level." ///
    "The areg R-squared includes the variance absorbed by the location dummies; it is not a within R-squared.")

/*------------------------------------------------------------------------------
  S3: H3 BURSTINESS -> h3_burstiness_ttest.rtf
------------------------------------------------------------------------------*/
display _newline "S3: Burstiness tests"

preserve
    collapse (first) burstiness_violence burstiness_protest hotspot, by(panel_id)
    drop if missing(burstiness_violence) | missing(burstiness_protest)

    ttest burstiness_protest == burstiness_violence
    local h3_mean_prot = r(mu_1)
    local h3_mean_viol = r(mu_2)
    local h3_diff      = r(mu_1) - r(mu_2)
    local h3_t         = r(t)
    local h3_p         = r(p)
    local h3_N         = r(N_1)

    * ttest, by() reports mu_1 - mu_2 with group 1 = non-hotspot.
    * The difference is hotspot minus non-hotspot, so the t sign is flipped.
    ttest burstiness_violence, by(hotspot)
    local bv_nonhs = r(mu_1)
    local bv_hs    = r(mu_2)
    local bv_diff  = r(mu_2) - r(mu_1)
    local bv_t     = -r(t)
    local bv_p     = r(p)

    ttest burstiness_protest, by(hotspot)
    local bp_nonhs = r(mu_1)
    local bp_hs    = r(mu_2)
    local bp_diff  = r(mu_2) - r(mu_1)
    local bp_t     = -r(t)
    local bp_p     = r(p)

    * Burstiness distribution figure
    twoway (kdensity burstiness_violence if hotspot == 0, lcolor("`cb_blue'") lwidth(medium) lpattern(solid)) ///
           (kdensity burstiness_violence if hotspot == 1, lcolor("`cb_orange'") lwidth(medium) lpattern(dash)) ///
           (kdensity burstiness_protest if hotspot == 0, lcolor("`cb_green'") lwidth(medium) lpattern(longdash)) ///
           (kdensity burstiness_protest if hotspot == 1, lcolor("`cb_gold'") lwidth(medium) lpattern(shortdash)), ///
        title("Burstiness distributions by hotspot status", size(medium)) ///
        xtitle("Burstiness parameter (B)") ytitle("Density") ///
        legend(order(1 "Violence (non-hotspot)" 2 "Violence (hotspot)" ///
                     3 "Protest (non-hotspot)" 4 "Protest (hotspot)") rows(2) pos(6)) ///
        xline(0, lcolor(black) lpattern(dot))
    graph export "$FIG_DIR/burstiness_distribution_nov2026.png", replace width(1400)
restore

pd_pfmt `h3_p'
local h3_pstr "`r(str)'"
pd_pfmt `bv_p'
local bv_pstr "`r(str)'"
pd_pfmt `bp_p'
local bp_pstr "`r(str)'"

local cells `""Test" "t" "Non-hotspot mean" "Hotspot mean" "Difference" "p" "N locations""'
local cells `"`cells' "Paired: protest vs violence burstiness" "`=string(`h3_t', "%7.3f")'" "@" "@" "`=string(`h3_diff', "%7.4f")'" "`h3_pstr'" "`=string(`h3_N', "%12.0fc")'""'
local cells `"`cells' "Violence burstiness by hotspot" "`=string(`bv_t', "%7.3f")'" "`=string(`bv_nonhs', "%7.4f")'" "`=string(`bv_hs', "%7.4f")'" "`=string(`bv_diff', "%7.4f")'" "`bv_pstr'" "`=string(`h3_N', "%12.0fc")'""'
local cells `"`cells' "Protest burstiness by hotspot" "`=string(`bp_t', "%7.3f")'" "`=string(`bp_nonhs', "%7.4f")'" "`=string(`bp_hs', "%7.4f")'" "`=string(`bp_diff', "%7.4f")'" "`bp_pstr'" "`=string(`h3_N', "%12.0fc")'""'
local cells `"`cells' "Mean violence burstiness (all)" "@" "@" "`=string(`h3_mean_viol', "%7.4f")'" "@" "@" "@""'
local cells `"`cells' "Mean protest burstiness (all)" "@" "@" "`=string(`h3_mean_prot', "%7.4f")'" "@" "@" "@""'

pd_texttable, file("$RTF_DIR/h3_burstiness_ttest.rtf") ncols(7) nheader(1) ///
    widths(3300 900 1500 1300 1200 900 1400) ///
    cells(`cells') title("H3: Burstiness of protest and violence") ///
    notes("Unit of analysis: locations. Paired difference = protest minus violence burstiness." ///
    "Hotspot rows: difference = hotspot minus non-hotspot; t is signed to match the difference." ///
    "Means in the last two rows are shown in the Hotspot mean column but are pooled over all locations.")

/*------------------------------------------------------------------------------
  S4: H4a PRIMARY MODELS -> h4a_main_results.rtf
------------------------------------------------------------------------------*/
display _newline "S4: H4a differential effects"

quietly regress violence_t c.protest_lag1##i.hotspot violence_lag1_alt, vce(cluster panel_id)
estimates store m1_nfe

areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt, absorb(panel_id) vce(cluster panel_id)
estimates store m2_locfe

areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt i.year, absorb(panel_id) vce(cluster panel_id)
estimates store m3_twofe

areg violence_lead1 c.protest_lag1##i.hotspot violence_lag1_alt, absorb(panel_id) vce(cluster panel_id)
estimates store m4_forward

local t_main `""protest_lag1" "1.hotspot" "1.hotspot#c.protest_lag1" "violence_lag1_alt" "_cons""'
local l_main `""Protest (t-1)" "Hotspot" "Hotspot `times' Protest (t-1)" "Violence (t-1)" "Constant""'

pd_regtable, file("$RTF_DIR/h4a_main_results.rtf") ///
    models(m1_nfe m2_locfe m3_twofe m4_forward) ///
    terms(`t_main') labels(`l_main') ///
    mtitles("No FE" "Location FE" "Two-way FE" "Forward DV") ///
    stats(N r2 r2_a) stlabels("Observations" "R-squared" "Adj. R-squared") ///
    stfmt(0 4 4) ///
    title("H4a: Protest, hotspot status and violence") ///
    notes("Dependent variable: violence at t (Model 4: violence at t+1)." ///
    "Standard errors clustered at the location level." ///
    "Models 2-4 absorb location fixed effects via areg; Model 3 adds year fixed effects.")

* Marginal effects figure.
* margins after areg returns missing predictions (the absorbed location
* effects are not estimated), which left the earlier figure blank. The model
* is linear in protest, so the effect of protest (t-1) relative to zero
* protest is x times the slope; slopes and CIs come from lincom.
estimates restore m2_locfe
lincom protest_lag1
local me_nh    = r(estimate)
local me_nh_se = r(se)
local me_df    = r(df)
lincom protest_lag1 + 1.hotspot#c.protest_lag1
local me_hs    = r(estimate)
local me_hs_se = r(se)
if missing(`me_df') {
    local me_df = e(df_r)
}
local tcrit = invttail(`me_df', 0.025)
display "Slope, non-hotspot: " %8.4f `me_nh' " (SE " %7.4f `me_nh_se' ")"
display "Slope, hotspot:     " %8.4f `me_hs' " (SE " %7.4f `me_hs_se' ")"
assert !missing(`me_nh', `me_nh_se', `me_hs', `me_hs_se', `tcrit')

preserve
    clear
    set obs 11
    generate protest_x = _n - 1
    generate eff_nh = `me_nh' * protest_x
    generate lo_nh  = (`me_nh' - `tcrit' * `me_nh_se') * protest_x
    generate hi_nh  = (`me_nh' + `tcrit' * `me_nh_se') * protest_x
    generate eff_hs = `me_hs' * protest_x
    generate lo_hs  = (`me_hs' - `tcrit' * `me_hs_se') * protest_x
    generate hi_hs  = (`me_hs' + `tcrit' * `me_hs_se') * protest_x
    summarize eff_nh eff_hs hi_hs lo_hs

    twoway (rarea lo_hs hi_hs protest_x, color("`cb_orange'%25") lcolor("`cb_orange'%0")) ///
           (rarea lo_nh hi_nh protest_x, color("`cb_blue'%25") lcolor("`cb_blue'%0")) ///
           (line eff_hs protest_x, lcolor("`cb_orange'") lwidth(medthick) lpattern(dash)) ///
           (line eff_nh protest_x, lcolor("`cb_blue'") lwidth(medthick) lpattern(solid)), ///
        title("Association of prior-month protest with violence", size(medium)) ///
        subtitle("Location FE model, change relative to zero protest at t-1", size(small)) ///
        xtitle("Protest count at t-1") ///
        ytitle("Change in violence deaths at t") ///
        xlabel(0(1)10) yline(0, lcolor(black) lpattern(dot)) ///
        legend(order(4 "Non-hotspot" 3 "Hotspot" 2 "95% CI (non-hotspot)" 1 "95% CI (hotspot)") rows(2) pos(6))
    graph export "$FIG_DIR/marginal_effects_fe_nov2026.png", replace width(1400)
restore

/*------------------------------------------------------------------------------
  S5: H4b SCDi GRADIENT -> h4b_scdi_gradient.rtf
------------------------------------------------------------------------------*/
display _newline "S5: H4b SCDi gradient"
tabulate scdi_type, missing

quietly regress violence_t c.protest_lag1##i.scdi_type violence_lag1_alt, vce(cluster panel_id)
estimates store m_scdi_ols

areg violence_t c.protest_lag1##i.scdi_type violence_lag1_alt, absorb(panel_id) vce(cluster panel_id)
estimates store m_scdi_fe

* Joint test must run directly after the areg model is active
testparm i.scdi_type#c.protest_lag1
local scdi_F    = r(F)
local scdi_df   = r(df)
local scdi_dfr  = r(df_r)
local scdi_jp    = r(p)
pd_pfmt `scdi_jp'
local scdi_jpstr "`r(str)'"
local scdi_note "Joint F-test that the SCDi type x protest interactions are zero (Model 2): F(`scdi_df', `scdi_dfr') = `=string(`scdi_F', "%7.3f")', p = `scdi_jpstr'."

local t_scdi `""protest_lag1" "1.scdi_type" "2.scdi_type" "3.scdi_type" "4.scdi_type" "1.scdi_type#c.protest_lag1" "2.scdi_type#c.protest_lag1" "3.scdi_type#c.protest_lag1" "4.scdi_type#c.protest_lag1" "violence_lag1_alt""'
local l_scdi `""Protest (t-1)" "Type 1: Hot Spot (reference)" "Type 2: Widespread" "Type 3: Localized" "Type 4: Diffuse" "Type 1 `times' Protest (t-1)" "Type 2 `times' Protest (t-1)" "Type 3 `times' Protest (t-1)" "Type 4 `times' Protest (t-1)" "Violence (t-1)""'

pd_regtable, file("$RTF_DIR/h4b_scdi_gradient.rtf") ///
    models(m_scdi_ols m_scdi_fe) ///
    terms(`t_scdi') labels(`l_scdi') ///
    keep(protest_lag1 *.scdi_type *.scdi_type#c.protest_lag1 violence_lag1_alt) ///
    mtitles("OLS baseline" "Location FE") ///
    stats(N r2) stlabels("Observations" "R-squared") stfmt(0 4) ///
    title("H4b: SCDi type and the protest-violence association") ///
    notes("Dependent variable: violence at t. Reference category: SCDi Type 1 (Hot Spot)." ///
    "Type 2 = Widespread; Type 3 = Localized; Type 4 = Diffuse." ///
    "Standard errors clustered at the location level." ///
    "`scdi_note'")

/*------------------------------------------------------------------------------
  S6: GRANGER CAUSALITY -> granger_causality_main.rtf
------------------------------------------------------------------------------*/
display _newline "S6: Granger causality on period-level burstiness"

preserve
    sort panel_id ym
    generate period = floor((ym - ym(1997,1)) / 6)

    bysort panel_id period: egen period_mean_viol = mean(violence_t)
    bysort panel_id period: egen period_sd_viol   = sd(violence_t)
    bysort panel_id period: egen period_mean_prot = mean(protest_count)
    bysort panel_id period: egen period_sd_prot   = sd(protest_count)
    bysort panel_id period: generate period_n = _N

    generate period_burst_viol = (period_sd_viol - period_mean_viol) / ///
        (period_sd_viol + period_mean_viol) if period_n >= 3
    generate period_burst_prot = (period_sd_prot - period_mean_prot) / ///
        (period_sd_prot + period_mean_prot) if period_n >= 3

    collapse (mean) burst_viol=period_burst_viol burst_prot=period_burst_prot, by(period)
    drop if missing(burst_viol) | missing(burst_prot)
    tsset period

    local n_periods = _N
    display "Period-level observations: `n_periods'"

    varsoc burst_viol burst_prot, maxlag(6)

    var burst_viol burst_prot, lags(1/2)
    vargranger
    * Printed for comparison with the Wald tests below
    capture matrix list r(gstats)

    * Wald tests of joint exclusion of both lags (equal to vargranger)
    quietly var burst_viol burst_prot, lags(1/2)
    quietly test [burst_viol]L1.burst_prot [burst_viol]L2.burst_prot
    local g1_chi = r(chi2)
    local g1_df  = r(df)
    local g1_p   = r(p)

    quietly test [burst_prot]L1.burst_viol [burst_prot]L2.burst_viol
    local g2_chi = r(chi2)
    local g2_df  = r(df)
    local g2_p   = r(p)

    display "Protest to violence: chi2 = " %8.3f `g1_chi' " df = " `g1_df' " p = " %6.4f `g1_p'
    display "Violence to protest: chi2 = " %8.3f `g2_chi' " df = " `g2_df' " p = " %6.4f `g2_p'

    quietly var burst_viol burst_prot, lags(1/2)
    irf create granger_irf, set("$OUT_DIR/irf_results_nov2026") replace

    irf graph oirf, impulse(burst_prot) response(burst_viol) ///
        title("Response of violence burstiness to a protest burstiness shock") ///
        xtitle("Periods (6-month intervals)") ytitle("Response of violence burstiness")
    graph export "$FIG_DIR/irf_protest_to_violence_nov2026.png", replace width(1400)

    irf graph oirf, impulse(burst_viol) response(burst_prot) ///
        title("Response of protest burstiness to a violence burstiness shock") ///
        xtitle("Periods (6-month intervals)") ytitle("Response of protest burstiness")
    graph export "$FIG_DIR/irf_violence_to_protest_nov2026.png", replace width(1400)
restore

pd_pfmt `g1_p'
local g1_pstr "`r(str)'"
pd_pfmt `g2_p'
local g2_pstr "`r(str)'"
local g1_dec "Fail to reject"
if `g1_p' < 0.05 {
    local g1_dec "Reject"
}
local g2_dec "Fail to reject"
if `g2_p' < 0.05 {
    local g2_dec "Reject"
}

local cells `""Direction" "Null hypothesis" "Wald chi2" "df" "p" "Decision (5% level)""'
local cells `"`cells' "Protest to violence" "Protest burstiness does not Granger-cause violence burstiness" "`=string(`g1_chi', "%7.3f")'" "`g1_df'" "`g1_pstr'" "`g1_dec' H0""'
local cells `"`cells' "Violence to protest" "Violence burstiness does not Granger-cause protest burstiness" "`=string(`g2_chi', "%7.3f")'" "`g2_df'" "`g2_pstr'" "`g2_dec' H0""'

pd_texttable, file("$RTF_DIR/granger_causality_main.rtf") ncols(6) nheader(1) ///
    widths(1900 4200 1200 600 900 1800) ///
    cells(`cells') title("Asymmetric Granger causality between protest and violence burstiness") ///
    notes("VAR(2) on period-mean burstiness in 6-month periods (`n_periods' periods); Wald tests of the joint exclusion of both lags." ///
    "Granger causality denotes temporal precedence (predictive content), not structural causation." ///
    "The lag order is a specification choice; varsoc output is in the log.")

/*------------------------------------------------------------------------------
  S7: EXTENSIVE VS INTENSIVE MARGIN -> extensive_intensive_margin.rtf
------------------------------------------------------------------------------*/
display _newline "S7: Extensive and intensive margin"

capture drop violence_any
generate byte violence_any = (violence_t > 0) if !missing(violence_t)
label variable violence_any "Any violence (1 if violence_t > 0)"

* Probit on 5.9M zero-inflated rows can fail to converge: cap iterations and
* fall back to a linear probability model.
capture noisily probit violence_any c.protest_lag1##i.hotspot violence_lag1_alt, ///
    vce(cluster panel_id) iterate(10)
local rc_probit = _rc
if `rc_probit' == 0 {
    estimates store probit_main
    local m1type "Probit"
}
else {
    display "WARNING: probit did not converge (rc = `rc_probit'); using LPM"
    regress violence_any c.protest_lag1##i.hotspot violence_lag1_alt, vce(cluster panel_id)
    estimates store probit_main
    local m1type "Linear probability model (OLS)"
}

regress violence_t c.protest_lag1##i.hotspot violence_lag1_alt ///
    if violence_t > 0, vce(cluster panel_id)
estimates store ols_intensive

pd_regtable, file("$RTF_DIR/extensive_intensive_margin.rtf") ///
    models(probit_main ols_intensive) ///
    terms(`t_main') labels(`l_main') ///
    mtitles("Any violence (`m1type')" "Violence, conditional on > 0 (OLS)") ///
    stats(N) stlabels("Observations") stfmt(0) ///
    title("Extensive and intensive margins of violence") ///
    notes("Model 1: `m1type' for Pr(violence > 0); coefficients are on the index scale if probit." ///
    "Model 2: OLS restricted to location-months with positive violence." ///
    "Standard errors clustered at the location level.")

/*------------------------------------------------------------------------------
  S8: POST-2010 ROBUSTNESS -> post2010_robustness.rtf
------------------------------------------------------------------------------*/
display _newline "S8: Post-2010 robustness"

areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt, absorb(panel_id) vce(cluster panel_id)
estimates store m_full_sample

areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt if year >= 2010, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store m_post2010

areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt if year < 2010, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store m_pre2010

local t_core `""protest_lag1" "1.hotspot" "1.hotspot#c.protest_lag1" "violence_lag1_alt""'
local l_core `""Protest (t-1)" "Hotspot" "Hotspot `times' Protest (t-1)" "Violence (t-1)""'

pd_regtable, file("$RTF_DIR/post2010_robustness.rtf") ///
    models(m_full_sample m_post2010 m_pre2010) ///
    terms(`t_core') labels(`l_core') ///
    mtitles("Full sample" "Post-2010" "Pre-2010") ///
    stats(N r2) stlabels("Observations" "R-squared") stfmt(0 4) ///
    title("Robustness: ACLED coverage before and after 2010") ///
    notes("Dependent variable: violence at t. All models: areg with location fixed effects." ///
    "Standard errors clustered at the location level." ///
    "ACLED coverage expanded to the full Sub-Saharan Africa sample from 2010.")

/*------------------------------------------------------------------------------
  S9: TIME-VARYING HOTSPOT (extra) -> timevarying_hotspot.rtf
  Corrected definition. The March version used mean(violence at t, t-12, t-24)
  and the 75th percentile of ALL location-months. Violence is 99.3% zeros, so
  that percentile was 0 and 92.9% of location-months were coded as hotspots.
  The window also included violence at t, the dependent variable.
  Now: trailing 36-month mean violence over months t-36 to t-1, and a
  location-month is a hotspot when that mean is at or above the year-specific
  75th percentile among location-months with POSITIVE trailing violence.
------------------------------------------------------------------------------*/
display _newline "S9: Time-varying hotspot (corrected definition)"

capture drop cum_viol roll36_viol p75_pos p75_year hotspot_tv tv_min tv_max
quietly xtset panel_id ym
local bal "`r(balanced)'"
display "Panel balance: `bal'"
if "`bal'" != "strongly balanced" {
    display as error "WARNING: panel is not strongly balanced; L37 is a calendar lag, so some windows may be missing."
}

sort panel_id ym
by panel_id: generate double cum_viol = sum(violence_t)
generate double roll36_viol = (L1.cum_viol - L37.cum_viol) / 36
label variable roll36_viol "Mean violence, months t-36 to t-1"

quietly count if !missing(roll36_viol)
display "Location-months with a full 36-month window: " %12.0fc r(N)
quietly count if roll36_viol > 0 & !missing(roll36_viol)
display "  of which positive trailing violence:       " %12.0fc r(N)

bysort year: egen double p75_pos = pctile(roll36_viol) if roll36_viol > 0 & !missing(roll36_viol), p(75)
bysort year: egen double p75_year = max(p75_pos)
generate byte hotspot_tv = (roll36_viol >= p75_year) if !missing(roll36_viol) & !missing(p75_year)
label variable hotspot_tv "Time-varying hotspot (trailing 36-month, top quartile among positive)"
sort panel_id ym

quietly count if !missing(hotspot_tv)
local n_tv_all = r(N)
quietly count if hotspot_tv == 1
local share_tv = 100 * r(N) / `n_tv_all'
quietly correlate hotspot hotspot_tv
local rho_tv = r(rho)

bysort panel_id: egen byte tv_min = min(hotspot_tv)
bysort panel_id: egen byte tv_max = max(hotspot_tv)
bysort panel_id: generate byte _f = (_n == 1)
quietly count if _f & !missing(tv_min)
local n_loc_tv = r(N)
quietly count if _f & tv_min == 0 & tv_max == 1
local share_switch = 100 * r(N) / `n_loc_tv'
quietly count if _f & tv_max == 1
local share_ever = 100 * r(N) / `n_loc_tv'
drop _f
sort panel_id ym

display "Share of location-months coded hotspot_tv: " %5.1f `share_tv' "%"
display "Correlation with static hotspot:           " %6.4f `rho_tv'
display "Locations that switch status:              " %5.1f `share_switch' "%"
display "Locations ever coded hotspot:              " %5.1f `share_ever' "%"
if `share_tv' > 40 | `share_tv' < 5 {
    display as error "WARNING: hotspot_tv share is outside 5-40%; check the definition."
}

* Static hotspot on the same estimation sample as the time-varying model
areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt if !missing(hotspot_tv), ///
    absorb(panel_id) vce(cluster panel_id)
estimates store m_static_same
local n_same = e(N)

areg violence_t c.protest_lag1##i.hotspot_tv violence_lag1_alt, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store m_tvhotspot
assert e(N) == `n_same'

local t_tv `""protest_lag1" "1.hotspot" "1.hotspot#c.protest_lag1" "1.hotspot_tv" "1.hotspot_tv#c.protest_lag1" "violence_lag1_alt""'
local l_tv `""Protest (t-1)" "Static hotspot" "Static hotspot `times' Protest (t-1)" "Time-varying hotspot" "Time-varying hotspot `times' Protest (t-1)" "Violence (t-1)""'

pd_regtable, file("$RTF_DIR/timevarying_hotspot.rtf") ///
    models(m_static_same m_tvhotspot) ///
    terms(`t_tv') labels(`l_tv') ///
    mtitles("Static hotspot" "Time-varying hotspot") ///
    stats(N r2) stlabels("Observations" "R-squared") stfmt(0 4) ///
    title("Robustness: static versus time-varying hotspot definition") ///
    notes("Time-varying hotspot: mean violence over months t-36 to t-1 at or above the year-specific 75th percentile among location-months with positive trailing violence." ///
    "Both models use the same sample (locations-months with a full 36-month window); areg with location fixed effects, standard errors clustered at the location level." ///
    "Diagnostics: `=string(`share_tv', "%5.1f")' percent of location-months are coded time-varying hotspots; correlation with the static hotspot = `=string(`rho_tv', "%6.4f")'; `=string(`share_switch', "%5.1f")' percent of locations change status.")

/*------------------------------------------------------------------------------
  S10: SELECTION ON PROTEST (extra) -> selection_robustness.rtf
------------------------------------------------------------------------------*/
display _newline "S10: Selection on protest"

capture drop ever_protest
bysort panel_id: egen byte ever_protest = max(protest_count > 0 & !missing(protest_count))

areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt if ever_protest == 1, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store m_everprotest

areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt if protest_lag1 > 0, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store m_nonzero_protest

pd_regtable, file("$RTF_DIR/selection_robustness.rtf") ///
    models(m2_locfe m_everprotest m_nonzero_protest) ///
    terms(`t_core') labels(`l_core') ///
    mtitles("Full sample" "Ever-protest locations" "Protest > 0 months") ///
    stats(N r2) stlabels("Observations" "R-squared") stfmt(0 4) ///
    title("Robustness: selection on protest") ///
    notes("Model 1: full sample (primary specification). Model 2: locations with any protest, 1997-2024." ///
    "Model 3: location-months with protest at t-1 above zero." ///
    "All models: areg with location fixed effects, standard errors clustered at the location level.")

/*------------------------------------------------------------------------------
  S11: APPENDIX A.3 (ALTERNATIVE HOTSPOT DEFINITIONS) AND A.4 (ALTERNATIVE LAGS)
  Each appendix table is written twice:
    (a) location FE, location-clustered SEs: the specification of the main text
    (b) "as published": OLS with conventional SEs, 3 decimals, which is how
        extended_analysis_alternaive_specs_model_checks_SCDi.do produced them
  Base-level rows (0.hotspot ...) are not shown; they carry no information.
------------------------------------------------------------------------------*/
display _newline "S11: Appendix A.3 and A.4"

sort panel_id ym

* --- lag variables ---
capture confirm variable protest_lag2
if _rc != 0 {
    by panel_id: generate protest_lag2 = protest_count[_n-2]
}
capture confirm variable protest_lag3
if _rc != 0 {
    by panel_id: generate protest_lag3 = protest_count[_n-3]
}
capture drop protest_cumulative
generate protest_cumulative = protest_lag1 + protest_lag2 + protest_lag3
label variable protest_cumulative "Protest count, sum of t-1 to t-3"

* --- alternative hotspot definitions ---
* analysis_data_extended.dta already holds the variables used for the published
* tables. They are rebuilt only if absent (location-level percentiles; a
* location must also have positive violence, or a zero percentile would code
* every location as a hotspot).
capture confirm variable avg_violence_loc hotspot_strict hotspot_loose total_events hotspot_events
local have_alt = (_rc == 0)
display "Stored alternative hotspot variables found: `have_alt'"
if `have_alt' == 0 {
    confirm variable violence_count
    capture drop avg_violence_loc total_events hotspot_strict hotspot_loose hotspot_events
    bysort panel_id: egen double avg_violence_loc = mean(violence_t)
    bysort panel_id: egen double total_events = total(violence_count)
    bysort panel_id: generate byte _f = (_n == 1)
    _pctile avg_violence_loc if _f, percentiles(90 67)
    local p90 = r(r1)
    local p67 = r(r2)
    _pctile total_events if _f, percentiles(75)
    local p75ev = r(r1)
    display "Thresholds: p90 = `p90'  p67 = `p67'  events p75 = `p75ev'"
    generate byte hotspot_strict = (avg_violence_loc >= `p90' & avg_violence_loc > 0)
    generate byte hotspot_loose  = (avg_violence_loc >= `p67' & avg_violence_loc > 0)
    generate byte hotspot_events = (total_events >= `p75ev' & total_events > 0)
    drop _f
}
label variable hotspot_strict "Hotspot (top 10%)"
label variable hotspot_loose  "Hotspot (top 33%)"
label variable hotspot_events "Hotspot (event count)"
sort panel_id ym

* Share of locations coded as hotspot under each definition
bysort panel_id: generate byte _f = (_n == 1)
quietly count if _f
local n_locs_a3 = r(N)
local shares ""
foreach def in hotspot hotspot_strict hotspot_loose hotspot_events {
    quietly count if _f & `def' == 1
    local sh_`def' = string(100 * r(N) / `n_locs_a3', "%4.1f")
    display "  Locations coded `def': `sh_`def'' percent"
    quietly summarize `def'
    if r(sd) == 0 {
        display as error "WARNING: `def' is constant; its terms will be omitted."
    }
}
drop _f
sort panel_id ym

* --- A.3 models ---
foreach def in hotspot hotspot_strict hotspot_loose hotspot_events {
    quietly regress violence_t c.protest_lag1##i.`def' violence_lag1_alt
    estimates store a3o_`def'
    areg violence_t c.protest_lag1##i.`def' violence_lag1_alt, ///
        absorb(panel_id) vce(cluster panel_id)
    estimates store a3f_`def'
}

local t_a3 `""protest_lag1" "1.hotspot" "1.hotspot#c.protest_lag1" "1.hotspot_strict" "1.hotspot_strict#c.protest_lag1" "1.hotspot_loose" "1.hotspot_loose#c.protest_lag1" "1.hotspot_events" "1.hotspot_events#c.protest_lag1" "violence_lag1_alt" "_cons""'
local l_a3 `""Protest (t-1)" "Hotspot: baseline" "Baseline hotspot `times' Protest (t-1)" "Hotspot: strict" "Strict hotspot `times' Protest (t-1)" "Hotspot: loose" "Loose hotspot `times' Protest (t-1)" "Hotspot: events" "Events hotspot `times' Protest (t-1)" "Violence (t-1)" "Constant""'
local m_a3 `""Baseline (2/3)" "Strict (10%)" "Loose (33%)" "Events""'
local n_a3 `""Baseline: hotspot variable of the main analysis. Strict: top 10 percent of locations by mean violence. Loose: top 33 percent. Events: top 25 percent of locations by total violence events.""'
local n_a3b `""Share of locations coded hotspot: baseline `sh_hotspot' percent, strict `sh_hotspot_strict' percent, loose `sh_hotspot_loose' percent, events `sh_hotspot_events' percent.""'

pd_regtable, file("$RTF_DIR/tableA3_hotspot_definitions.rtf") ///
    models(a3f_hotspot a3f_hotspot_strict a3f_hotspot_loose a3f_hotspot_events) ///
    terms(`t_a3') labels(`l_a3') mtitles(`m_a3') ///
    stats(N r2) stlabels("Observations" "R-squared") stfmt(0 4) ///
    title("Table A3: Alternative hotspot definitions (location fixed effects)") ///
    notes(`n_a3' `n_a3b' "Dependent variable: violence at t. areg with location fixed effects, standard errors clustered at the location level.")

pd_regtable, file("$RTF_DIR/tableA3_hotspot_definitions_as_published_ols.rtf") dec(3) ///
    models(a3o_hotspot a3o_hotspot_strict a3o_hotspot_loose a3o_hotspot_events) ///
    terms(`t_a3') labels(`l_a3') mtitles(`m_a3') ///
    stats(N r2) stlabels("Observations" "R-squared") stfmt(0 3) ///
    title("Table A3: Alternative hotspot definitions (OLS, as previously published)") ///
    notes(`n_a3' `n_a3b' "Dependent variable: violence at t. OLS with conventional (non-clustered) standard errors, no fixed effects.")

* --- A.4 models ---
local lagvars protest_lag1 protest_lag2 protest_lag3 protest_cumulative
local j = 0
foreach lv of local lagvars {
    local ++j
    quietly regress violence_t c.`lv'##i.hotspot violence_lag1_alt
    estimates store a4o_`j'
    areg violence_t c.`lv'##i.hotspot violence_lag1_alt, ///
        absorb(panel_id) vce(cluster panel_id)
    estimates store a4f_`j'
}

local t_a4 `""protest_lag1" "1.hotspot" "1.hotspot#c.protest_lag1" "violence_lag1_alt" "protest_lag2" "1.hotspot#c.protest_lag2" "protest_lag3" "1.hotspot#c.protest_lag3" "protest_cumulative" "1.hotspot#c.protest_cumulative" "_cons""'
local l_a4 `""Protest (t-1)" "Hotspot" "Hotspot `times' Protest (t-1)" "Violence (t-1)" "Protest (t-2)" "Hotspot `times' Protest (t-2)" "Protest (t-3)" "Hotspot `times' Protest (t-3)" "Protest, cumulative (t-1 to t-3)" "Hotspot `times' Protest, cumulative" "Constant""'
local m_a4 `""1-month" "2-month" "3-month" "Cumulative""'

pd_regtable, file("$RTF_DIR/tableA4_lag_structures.rtf") ///
    models(a4f_1 a4f_2 a4f_3 a4f_4) ///
    terms(`t_a4') labels(`l_a4') mtitles(`m_a4') ///
    stats(N r2) stlabels("Observations" "R-squared") stfmt(0 4) ///
    title("Table A4: Alternative lag structures (location fixed effects)") ///
    notes("Each column replaces the t-1 protest term with the lag shown; Cumulative is the sum of protest at t-1, t-2 and t-3." "Dependent variable: violence at t. areg with location fixed effects, standard errors clustered at the location level.")

pd_regtable, file("$RTF_DIR/tableA4_lag_structures_as_published_ols.rtf") dec(3) ///
    models(a4o_1 a4o_2 a4o_3 a4o_4) ///
    terms(`t_a4') labels(`l_a4') mtitles(`m_a4') ///
    stats(N r2) stlabels("Observations" "R-squared") stfmt(0 3) ///
    title("Table A4: Alternative lag structures (OLS, as previously published)") ///
    notes("Each column replaces the t-1 protest term with the lag shown; Cumulative is the sum of protest at t-1, t-2 and t-3." "Dependent variable: violence at t. OLS with conventional (non-clustered) standard errors, no fixed effects.")

/*------------------------------------------------------------------------------
  FINISH
------------------------------------------------------------------------------*/
timer off 1
quietly timer list 1
display _newline "Done. Run time (minutes): " %6.1f r(t1)/60
display "Tables: $RTF_DIR"
display "Figures: $FIG_DIR"

display "=== Session Info ==="
display "Stata version: " c(stata_version)
display "Date: " c(current_date) " " c(current_time)
display "Seed: 20260301"
display "Observations: " _N
about

log close
