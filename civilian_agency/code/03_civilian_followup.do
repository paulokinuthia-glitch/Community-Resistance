/*==============================================================================
Project:     Civilian Agency in Conflict Zones
Script:      code/03_civilian_followup.do
Author:      Paul Macharia
Created:     16 Nov 2026
Modified:    16 Nov 2026 (v2: rebuilt around the project's actual files)
Purpose:     Follow-up analyses for the comps defense:
               A. Classify fatalities by perpetrator, event by event
               B. Merge onto the location-month panel; reconcile with the DV
               C. Table 5 Model 2 re-estimated for each fatality component
               D. Hotspot classified from a pre-2010 window
               E. Count-model and outlier checks (PPML, winsorized, asinh)
               F. SCDi sample and slope of protest within each type
               G. Stationarity of the count-based burstiness series
Input:       ConferenceProject/data/merged/analysis_data_extended.dta
             ConferenceProject/data/processed/acled_events_clean.dta
             Civilian_Protection_November_2026/DATA_RAW/<ACLED csv>
Output:      Civilian_Protection_November_2026/temp/panel_perpetrator.dta
             Civilian_Protection_November_2026/output/logs/03_civilian_followup.log
Run:         do "C:/Users/paulo/ConferenceProject/Civilian_Protection_November_2026/code/03_civilian_followup.do"

Why v2:      v1 crashed because the raw-file global held a full path and the
             script added "data/raw/" in front of it. Checking the files also
             showed that v1's assumptions did not hold:
             - The panel is keyed by panel_id and ym, not by location names.
             - acled_events_clean.dta (which built the panel) already carries
               panel_id and ym for every event, but its actor-type fields
               (inter1, inter2, interaction) are empty.
             - The new ACLED csv has one row PER ACTOR (each event appears
               twice), dates as M/D/Y, no inter2 and no battles.
             So v2 takes events and fatalities from acled_events_clean.dta,
             adds each event's ACLED interaction code from the csv by
             event_id_cnty, and derives the perpetrator from that code.
==============================================================================*/

* --- Setup ---
clear all
set more off
set varabbrev off
capture log close _all
version 16
set seed 12345

* --- Paths ---
* Forward slashes work in Stata on Windows and avoid backslash-escape
* problems with macros.
global CONF_ROOT    "C:/Users/paulo/ConferenceProject"
global PROJECT_ROOT "$CONF_ROOT/Civilian_Protection_November_2026"
cd "$PROJECT_ROOT"

global DATA_RAW     "$PROJECT_ROOT/DATA_RAW"
global DATA_MERGED  "$CONF_ROOT/data/merged"
global DATA_PROC    "$CONF_ROOT/data/processed"
global OUTPUT       "$PROJECT_ROOT/output"
global TEMP         "$PROJECT_ROOT/temp"

* capture: the folders may already exist, which is not an error
capture mkdir "$OUTPUT"
capture mkdir "$OUTPUT/logs"
capture mkdir "$TEMP"

* --- Start log ---
log using "$OUTPUT/logs/03_civilian_followup.log", replace text

*==============================================================================
* FILE NAMES (file names only; folders are set above)
*==============================================================================

global PANEL_FILE  "analysis_data_extended.dta"
global EVENTS_FILE "acled_events_clean.dta"
global ACLED_RAW   "ACLED Data_2026-11-17_event_date_from_1997-01-01_event_date_to_2025-11-17.csv"

* Share of locations classified as hotspots in the paper (percent)
global HOT_SHARE   7.30

* First month of the estimation window for Part D
global SPLIT_MONTH "2010m1"

*==============================================================================
* Input validation
*==============================================================================

foreach f in "$DATA_MERGED/$PANEL_FILE" "$DATA_PROC/$EVENTS_FILE" ///
    "$DATA_RAW/$ACLED_RAW" {
    capture confirm file "`f'"
    if _rc != 0 {
        display as error "File not found: `f'"
        error 601
    }
}

*==============================================================================
* PART A1. Interaction codes from the new ACLED csv
*
* ACLED interaction codes join the two actor types, e.g. 17 = state forces
* and civilians, 27 = rebels and civilians, 37 = political militia and
* civilians, 47 = identity militia and civilians, 78 = civilians and
* external forces. Actor types: 1 state, 2 rebel, 3 political militia,
* 4 identity militia, 5 rioters, 6 protesters, 7 civilians, 8 external.
*==============================================================================

import delimited using "$DATA_RAW/$ACLED_RAW", ///
    varnames(1) case(lower) bindquote(strict) encoding("utf-8") clear

count
display "Rows in the ACLED csv (one row per actor): " r(N)

* The csv starts with a byte-order mark, which can garble the first
* variable name. Rename the first variable by position.
unab allvars : _all
local first_var : word 1 of `allvars'
if "`first_var'" != "event_id_cnty" {
    rename `first_var' event_id_cnty
}

foreach v in event_id_cnty event_type interaction fatalities {
    capture confirm variable `v'
    if _rc != 0 {
        display as error "Variable not found in the ACLED csv: `v'"
        error 111
    }
}

capture confirm numeric variable interaction
if _rc != 0 {
    destring interaction, replace force
}

keep event_id_cnty event_type interaction fatalities

* One row per event: the actor rows of an event share these fields
bysort event_id_cnty (interaction): generate byte _int_varies = ///
    interaction[1] != interaction[_N]
count if _int_varies == 1
display "Rows whose event has more than one interaction code: " r(N)
drop _int_varies

bysort event_id_cnty: keep if _n == 1
isid event_id_cnty

count
display "Distinct events in the ACLED csv: " r(N)

rename event_type event_type_csv
rename fatalities fatalities_csv

save "$TEMP/acled_csv_interaction.dta", replace

*==============================================================================
* PART A2. Events that built the panel, with perpetrator added
*==============================================================================

use "$DATA_PROC/$EVENTS_FILE", clear

unab allvars : _all
local first_var : word 1 of `allvars'
if "`first_var'" != "event_id_cnty" {
    rename `first_var' event_id_cnty
}

foreach v in event_id_cnty event_type fatalities panel_id ym {
    capture confirm variable `v'
    if _rc != 0 {
        display as error "Variable not found in the events file: `v'"
        error 111
    }
}

keep event_id_cnty event_type fatalities panel_id ym

count
display "Events in the clean events file (expect 175,968): " r(N)
isid event_id_cnty

tabulate event_type, missing

merge 1:1 event_id_cnty using "$TEMP/acled_csv_interaction.dta", ///
    keep(master match)

* Unmatched events: ACLED revises and deletes events between releases,
* and the csv is a different download. They keep an "unknown" code.
tabulate event_type _merge, missing

generate byte matched = (_merge == 3)
drop _merge

* Fatality revisions between the two downloads
count if matched == 1 & fatalities != fatalities_csv
display "Matched events whose fatalities differ in the csv: " r(N)

* --- Event-type flags ---
generate str40 etype = lower(strtrim(event_type))
generate byte is_vac  = (etype == "violence against civilians")
generate byte is_prot = (etype == "protests")
generate byte is_riot = (etype == "riots")

count if is_vac + is_prot + is_riot != 1
display "Events of another type (expect 0): " r(N)

* --- Perpetrator from the interaction code ---
* For violence against civilians the code is X7 (X = perpetrator type),
* except external forces, coded 78.
generate byte int_lo = floor(interaction / 10)
generate byte int_hi = mod(interaction, 10)

generate byte perp = .
replace perp = int_lo if is_vac == 1 & int_hi == 7
replace perp = int_hi if is_vac == 1 & int_lo == 7 & int_hi != 7

label define perp_lbl 1 "State" 2 "Rebel" 3 "Political militia" ///
    4 "Identity militia" 5 "Rioters" 6 "Protesters" 8 "External"
label values perp perp_lbl

tabulate perp if is_vac == 1, missing

* --- Fatality components (each event counted once) ---
replace fatalities = 0 if missing(fatalities)

generate double fat_vac         = fatalities * is_vac
generate double fat_vac_state   = fatalities * is_vac * (perp == 1)
generate double fat_vac_rebel   = fatalities * is_vac * (perp == 2)
generate double fat_vac_polmil  = fatalities * is_vac * (perp == 3)
generate double fat_vac_idmil   = fatalities * is_vac * (perp == 4)
generate double fat_vac_extern  = fatalities * is_vac * (perp == 8)
generate double fat_vac_unknown = fatalities * is_vac * missing(perp)

generate double fat_vac_otherp = fat_vac - fat_vac_state - fat_vac_rebel ///
    - fat_vac_polmil - fat_vac_idmil - fat_vac_extern - fat_vac_unknown

* Deaths recorded AT protest and riot events
generate double fat_protest_ev = fatalities * is_prot
generate double fat_riot_ev    = fatalities * is_riot

* --- Totals by component ---
tabstat fat_vac fat_vac_state fat_vac_rebel fat_vac_polmil ///
    fat_vac_idmil fat_vac_extern fat_vac_otherp fat_vac_unknown ///
    fat_protest_ev fat_riot_ev, statistics(sum) format(%12.0fc) ///
    columns(statistics)

* --- Collapse to location-month ---
collapse (sum) fat_*, by(panel_id ym)

isid panel_id ym

count
display "Location-months with at least one event: " r(N)

save "$TEMP/perpetrator_locmonth.dta", replace

*==============================================================================
* PART B. Merge onto the analysis panel; reconcile with the DV
*==============================================================================

use panel_id ym year violence_t protest_count protest_lag1 ///
    violence_lag1_alt hotspot scdi_type ///
    using "$DATA_MERGED/$PANEL_FILE", clear

count
display "Panel observations (expect 5,888,064): " r(N)

* Same duplicate guard as code/01_analysis.do
bysort panel_id ym: generate byte _dup = _n
count if _dup > 1
display "Duplicate panel_id-ym rows dropped: " r(N)
keep if _dup == 1
drop _dup

isid panel_id ym
assert inlist(hotspot, 0, 1)

merge 1:1 panel_id ym using "$TEMP/perpetrator_locmonth.dta"
tabulate _merge

* Every event location-month should exist in the panel
count if _merge == 2
display "Event location-months missing from the panel (expect 0): " r(N)
assert r(N) == 0

foreach v of varlist fat_* {
    replace `v' = 0 if _merge == 1
}
drop _merge

* --- Does violence_t equal the sum of all event fatalities? ---
generate double fat_all_events = fat_vac + fat_protest_ev + fat_riot_ev

count if abs(violence_t - fat_all_events) > 0.5
display "Location-months where violence_t differs from all-event deaths: " r(N)

count if abs(violence_t - fat_vac) > 0.5
display "Location-months where violence_t differs from VAC deaths only: " r(N)

tabstat violence_t fat_all_events fat_vac fat_protest_ev fat_riot_ev, ///
    statistics(sum) format(%12.0fc) columns(statistics)

* --- Composite outcomes ---
generate double fat_nonstate = fat_vac_rebel + fat_vac_polmil ///
    + fat_vac_idmil + fat_vac_extern

label variable fat_vac         "Deaths: violence against civilians (VAC)"
label variable fat_vac_state   "Deaths: VAC by state forces"
label variable fat_vac_rebel   "Deaths: VAC by rebels"
label variable fat_vac_polmil  "Deaths: VAC by political militias"
label variable fat_vac_idmil   "Deaths: VAC by identity militias"
label variable fat_vac_extern  "Deaths: VAC by external forces"
label variable fat_vac_otherp  "Deaths: VAC by other actor types"
label variable fat_vac_unknown "Deaths: VAC, perpetrator unknown"
label variable fat_nonstate    "Deaths: VAC by non-state armed actors"
label variable fat_protest_ev  "Deaths at protest events"
label variable fat_riot_ev     "Deaths at riot events"
label variable fat_all_events  "Deaths: all event types"

compress

* --- Lags of each component ---
xtset panel_id ym

local outcomes fat_vac fat_vac_state fat_nonstate fat_vac_rebel ///
    fat_vac_polmil fat_vac_idmil fat_vac_unknown ///
    fat_protest_ev fat_riot_ev

foreach v of local outcomes {
    generate double `v'_l1 = L.`v'
}

save "$TEMP/panel_perpetrator.dta", replace

*==============================================================================
* PART C. Table 5, Model 2, by fatality component
*==============================================================================

* --- Replicate Table 5, Model 2 ---
* Expect: protest 0.0255, interaction 0.0424, N = 5,870,540
areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store c_replicate

foreach v of local outcomes {
    display _newline "=== Outcome: `v' ==="
    areg `v' c.protest_lag1##i.hotspot `v'_l1, ///
        absorb(panel_id) vce(cluster panel_id)
    estimates store c_`v'
}

esttab c_replicate c_fat_vac c_fat_vac_state c_fat_nonstate ///
    c_fat_protest_ev c_fat_riot_ev, ///
    keep(protest_lag1 1.hotspot#c.protest_lag1) ///
    b(4) se(4) star(* 0.10 ** 0.05 *** 0.01) stats(N) ///
    mtitles("DV (all)" "VAC" "VAC state" "VAC non-state" ///
    "At protests" "At riots") nonumbers

esttab c_fat_vac_rebel c_fat_vac_polmil c_fat_vac_idmil ///
    c_fat_vac_unknown, ///
    keep(protest_lag1 1.hotspot#c.protest_lag1) ///
    b(4) se(4) star(* 0.10 ** 0.05 *** 0.01) stats(N) ///
    mtitles("Rebel" "Pol. militia" "Id. militia" "Unknown") nonumbers

*==============================================================================
* PART D. Hotspot classified from a pre-2010 window
*
* The static hotspot uses 1997-2024 fatalities, the same quantity as the
* DV. Here hotspots are the top HOT_SHARE percent of locations by mean
* fatalities before SPLIT_MONTH, and the model is estimated only from
* SPLIT_MONTH on. Pre-2010 ACLED coverage is incomplete, so this
* classifier favours countries covered early.
*==============================================================================

generate byte pre_period = (ym < tm($SPLIT_MONTH))
tabulate pre_period

generate double viol_pre = violence_t if pre_period == 1
bysort panel_id: egen double pre_mean_viol = mean(viol_pre)
drop viol_pre

egen byte loc_tag = tag(panel_id)

local cut_pctile = 100 - $HOT_SHARE
_pctile pre_mean_viol if loc_tag == 1, percentiles(`cut_pctile')
scalar pre_cut = r(r1)
display "Pre-period cutoff (mean monthly deaths): " pre_cut

* If the cutoff is 0, every location with any pre-period death qualifies
generate byte hot_pre = (pre_mean_viol > pre_cut) ///
    if !missing(pre_mean_viol)
label variable hot_pre "Hotspot from pre-2010 fatalities (1 = yes)"

tabulate hot_pre if loc_tag == 1, missing
tabulate hot_pre hotspot if loc_tag == 1, missing

* Restore the panel sort order after bysort
sort panel_id ym
xtset panel_id ym

areg violence_t c.protest_lag1##i.hot_pre violence_lag1_alt ///
    if pre_period == 0, absorb(panel_id) vce(cluster panel_id)
estimates store d_prehot

areg violence_t c.protest_lag1##i.hotspot violence_lag1_alt ///
    if pre_period == 0, absorb(panel_id) vce(cluster panel_id)
estimates store d_static_post

esttab d_static_post d_prehot, ///
    keep(protest_lag1 1.hotspot#c.protest_lag1 1.hot_pre#c.protest_lag1) ///
    b(4) se(4) star(* 0.10 ** 0.05 *** 0.01) stats(N) ///
    mtitles("Static, post-2010" "Pre-2010 classifier") nonumbers

*==============================================================================
* PART E. Count-model and outlier checks
*
* The DV is 99.3% zeros with a maximum of 5,100. These checks show whether
* a few location-months carry the linear estimates.
*==============================================================================

* --- E1. Fixed-effects Poisson (PPML) ---
capture which ppmlhdfe
if _rc != 0 {
    ssc install ftools, replace
    ssc install reghdfe, replace
    ssc install ppmlhdfe, replace
}

generate double ln_viol_l1 = ln(1 + violence_lag1_alt)
label variable ln_viol_l1 "ln(1 + deaths), t-1"

* Locations with zero violence throughout are dropped by the estimator
ppmlhdfe violence_t c.protest_lag1##i.hotspot ln_viol_l1, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store e_ppml

* --- E2. Winsorized DV (99th percentile of positive values) ---
_pctile violence_t if violence_t > 0, percentiles(99)
scalar viol_p99 = r(r1)
display "99th percentile of positive deaths: " viol_p99

generate double viol_w = violence_t
replace viol_w = viol_p99 if violence_t > viol_p99 & !missing(violence_t)
generate double viol_w_l1 = L.viol_w

count if violence_t > viol_p99 & !missing(violence_t)
display "Location-months winsorized: " r(N)

areg viol_w c.protest_lag1##i.hotspot viol_w_l1, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store e_winsor

* --- E3. Inverse hyperbolic sine DV ---
generate double viol_ihs = asinh(violence_t)
generate double viol_ihs_l1 = L.viol_ihs

areg viol_ihs c.protest_lag1##i.hotspot viol_ihs_l1, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store e_ihs

esttab c_replicate e_winsor e_ihs e_ppml, ///
    keep(protest_lag1 1.hotspot#c.protest_lag1) ///
    b(4) se(4) star(* 0.10 ** 0.05 *** 0.01) stats(N) ///
    mtitles("OLS (Table 5)" "Winsorized" "asinh" "PPML") nonumbers

*==============================================================================
* PART F. SCDi sample and slope of protest within each type
*
* Table 6 uses 88,285 observations: SCDi types exist only for some
* location-months. This part shows which ones and how many per type.
*==============================================================================

tabulate scdi_type, missing

generate byte viol_pos = (violence_t > 0) if !missing(violence_t)
tabulate scdi_type viol_pos, row

* Locations per type
egen byte loc_type_tag = tag(panel_id scdi_type) if !missing(scdi_type)
tabulate scdi_type if loc_type_tag == 1

* --- Table 6, Model 2: expect N = 88,285 ---
areg violence_t c.protest_lag1##i.scdi_type violence_lag1_alt, ///
    absorb(panel_id) vce(cluster panel_id)
estimates store f_scdi

tabulate scdi_type if e(sample)

* --- Slope of lagged protest within each type ---
* Expect roughly: Hot Spot -0.62, Widespread 6.79, Localized -0.05,
* Diffuse -0.16
display _newline "Hot Spot (type 1)"
lincom protest_lag1
display _newline "Widespread (type 2)"
lincom protest_lag1 + 2.scdi_type#c.protest_lag1
display _newline "Localized (type 3)"
lincom protest_lag1 + 3.scdi_type#c.protest_lag1
display _newline "Diffuse (type 4)"
lincom protest_lag1 + 4.scdi_type#c.protest_lag1

*==============================================================================
* PART G. Stationarity of the count-based burstiness series
*
* Rebuilds the 6-month series exactly as code/01_analysis.do (S6) does,
* then tests for unit roots. The headline Granger result uses the levels.
* This part replaces the data in memory; it runs last for that reason.
*==============================================================================

keep panel_id ym violence_t protest_count

generate period = floor((ym - ym(1997, 1)) / 6)

bysort panel_id period: egen period_mean_viol = mean(violence_t)
bysort panel_id period: egen period_sd_viol   = sd(violence_t)
bysort panel_id period: egen period_mean_prot = mean(protest_count)
bysort panel_id period: egen period_sd_prot   = sd(protest_count)
bysort panel_id period: generate period_n = _N

generate period_burst_viol = (period_sd_viol - period_mean_viol) / ///
    (period_sd_viol + period_mean_viol) if period_n >= 3
generate period_burst_prot = (period_sd_prot - period_mean_prot) / ///
    (period_sd_prot + period_mean_prot) if period_n >= 3

collapse (mean) burst_viol=period_burst_viol ///
    burst_prot=period_burst_prot, by(period)

tsset period

count
display "Periods in the burstiness series (expect 56): " r(N)

* --- G1. Augmented Dickey-Fuller tests ---
foreach v in burst_viol burst_prot {
    display _newline "=== ADF, levels: `v' ==="
    dfuller `v', lags(1)
    display _newline "=== ADF, levels with trend: `v' ==="
    dfuller `v', lags(1) trend
    display _newline "=== ADF, first difference: `v' ==="
    dfuller D.`v', lags(1)
}

* --- G2. Levels VAR as in the paper: expect chi2 23.85 and 4.18 ---
varsoc burst_viol burst_prot, maxlag(4)
var burst_viol burst_prot, lags(1/2)
vargranger
varstable

* --- G3. Levels VAR with a linear trend ---
var burst_viol burst_prot, lags(1/2) exog(period)
vargranger

* --- G4. First-differenced VAR ---
var D.burst_viol D.burst_prot, lags(1/2)
vargranger
varstable

* --- Session info ---
display "=== Session Info ==="
display "Stata version: " c(stata_version)
display "Date: " c(current_date) " " c(current_time)
display "User: " c(username)
display "OS: " c(os)
display "Seed: " c(seed)
display "Observations: " _N
which areg
capture noisily which ppmlhdfe
capture noisily which esttab
about

log close
