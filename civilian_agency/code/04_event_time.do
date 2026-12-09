/*==============================================================================
Project:     Civilian Agency in Conflict Zones
Script:      code/04_event_time.do
Author:      Paul Macharia
Created:     19 Nov 2026
Modified:    19 Nov 2026
Purpose:     Event-time analysis of killings of civilians around protests,
             at daily resolution. Answers the ARNOVA chair's question: how
             fast does violence follow protest, and how fast does it fade?
               A. Hotspot status by location (from the panel)
               B. Event file with dates and date precision
               C. Protest location-days (the anchors)
               D. Location-days with violence against civilians (VAC),
                  split by perpetrator
               E. Link every VAC location-day within 60 days of an anchor
               F. Stacked anchor x window dataset
               G. Descriptives: deaths per day in each window
               H. Event-time regressions with one fixed effect per anchor
               I. Figure
Design:      Each protest location-day is an anchor. For the same location,
             I count civilian deaths in nine windows around it:
               -60 to -31, -30 to -15, -14 to -8, -7 to -1  (before)
               day 0                                         (same day)
               1 to 7, 8 to 14, 15 to 30, 31 to 60           (after)
             Each window is converted to deaths per day, so windows of
             different lengths compare directly. With one fixed effect per
             anchor, each coefficient compares a window with the -60 to -31
             window around the SAME protest.
               - Windows before the protest test for a pre-existing rise
                 in violence (the reverse-causality check).
               - Windows after it show how fast the association appears
                 and how fast it fades.
             These are associations around protest dates, not effects.
Input:       ConferenceProject/data/merged/analysis_data_extended.dta
             ConferenceProject/data/processed/acled_events_clean.dta
             Civilian_Protection_November_2026/temp/acled_csv_interaction.dta
               (written by 03_civilian_followup.do, Part A1)
Output:      temp/et_stacked.dta
             output/figures/event_time_vac.png
             output/logs/04_event_time.log
Run:         do "C:/Users/paulo/ConferenceProject/Civilian_Protection_November_2026/code/04_event_time.do"
Packages:    rangestat, rangejoin, ftools, reghdfe (installed below if absent)
==============================================================================*/

* --- Setup ---
clear all
set more off
set varabbrev off
capture log close _all
version 16
set seed 12345

* --- Paths ---
global CONF_ROOT    "C:/Users/paulo/ConferenceProject"
global PROJECT_ROOT "$CONF_ROOT/Civilian_Protection_November_2026"
cd "$PROJECT_ROOT"

global DATA_MERGED  "$CONF_ROOT/data/merged"
global DATA_PROC    "$CONF_ROOT/data/processed"
global OUTPUT       "$PROJECT_ROOT/output"
global TEMP         "$PROJECT_ROOT/temp"

* capture: the folders may already exist, which is not an error
capture mkdir "$OUTPUT"
capture mkdir "$OUTPUT/logs"
capture mkdir "$OUTPUT/figures"
capture mkdir "$TEMP"

* --- Start log ---
log using "$OUTPUT/logs/04_event_time.log", replace text

*==============================================================================
* SETTINGS
*==============================================================================

global PANEL_FILE  "analysis_data_extended.dta"
global EVENTS_FILE "acled_events_clean.dta"
global PERP_FILE   "acled_csv_interaction.dta"

* Window half-width in days. The bins in Part F assume 60.
global WIN 60

* ACLED time_precision: 1 = exact day, 2 = within a week, 3 = within a
* month. The main run keeps exact-day events only, because a date coded
* to the middle of a month would put events in the wrong window.
* Set to 3 to rerun with all events.
global MAX_PRECISION 1

*==============================================================================
* Packages
*==============================================================================

* ftools must come before reghdfe; rangestat before rangejoin
foreach pkg in ftools reghdfe rangestat rangejoin {
    capture which `pkg'
    if _rc != 0 {
        display "Installing `pkg'"
        ssc install `pkg', replace
    }
}

*==============================================================================
* Input validation
*==============================================================================

foreach f in "$DATA_MERGED/$PANEL_FILE" "$DATA_PROC/$EVENTS_FILE" ///
    "$TEMP/$PERP_FILE" {
    capture confirm file "`f'"
    if _rc != 0 {
        display as error "File not found: `f'"
        display as error "(acled_csv_interaction.dta comes from 03_civilian_followup.do)"
        error 601
    }
}

if $WIN != 60 {
    display as error "The bins in Part F are written for a 60-day window."
    error 198
}

*==============================================================================
* PART A. Hotspot status by location
*==============================================================================

use panel_id hotspot using "$DATA_MERGED/$PANEL_FILE", clear

* Hotspot should be fixed within a location; check before collapsing
collapse (min) hot_min = hotspot (max) hotspot, by(panel_id)
isid panel_id

count if hot_min != hotspot
display "Locations whose hotspot status varies (expect 0): " r(N)
drop hot_min

tabulate hotspot, missing

save "$TEMP/et_hotspot.dta", replace

*==============================================================================
* PART B. Events with dates and date precision
*==============================================================================

use "$DATA_PROC/$EVENTS_FILE", clear

* The first variable can carry a byte-order mark in its name
unab allvars : _all
local first_var : word 1 of `allvars'
if "`first_var'" != "event_id_cnty" {
    rename `first_var' event_id_cnty
}

foreach v in event_id_cnty event_type event_date time_precision ///
    fatalities panel_id {
    capture confirm variable `v'
    if _rc != 0 {
        display as error "Variable not found in the events file: `v'"
        error 111
    }
}

keep event_id_cnty event_type event_date time_precision fatalities panel_id

* event_date must be a Stata daily date
capture confirm numeric variable event_date
if _rc != 0 {
    display as error "event_date is not numeric; expected a %td date"
    error 109
}

* time_precision may have been read as text
capture confirm numeric variable time_precision
if _rc != 0 {
    destring time_precision, replace
}

isid event_id_cnty

generate str40 etype = lower(strtrim(event_type))
generate byte is_vac  = (etype == "violence against civilians")
generate byte is_prot = (etype == "protests")

replace fatalities = 0 if missing(fatalities)

tabulate time_precision etype, missing

* Data range, used to keep only full windows
quietly summarize event_date
global FIRST_DATE = r(min)
global LAST_DATE  = r(max)
display "Event dates run from " %td $FIRST_DATE " to " %td $LAST_DATE

save "$TEMP/et_events.dta", replace

*==============================================================================
* PART C. Protest location-days (anchors)
*==============================================================================

use "$TEMP/et_events.dta", clear

keep if is_prot == 1
count
display "Protest events, all precisions: " r(N)

keep if time_precision <= $MAX_PRECISION
count
display "Protest events kept (time_precision <= $MAX_PRECISION): " r(N)

* Several protests on the same day in the same location form one anchor
generate byte one = 1
collapse (sum) n_protests = one, by(panel_id event_date)
isid panel_id event_date

count
display "Protest location-days: " r(N)

* --- Isolation from other protests in the same location ---
sort panel_id event_date
by panel_id: generate gap_prev = event_date - event_date[_n-1]
by panel_id: generate gap_next = event_date[_n+1] - event_date

* No other protest in the 60 days before
generate byte isolated_pre = missing(gap_prev) | gap_prev > $WIN

* No other protest in the 60 days before or after: a clean window
generate byte isolated_both = isolated_pre == 1 & ///
    (missing(gap_next) | gap_next > $WIN)

label variable n_protests   "Protest events at this location on this day"
label variable isolated_pre  "No other protest here in the prior 60 days"
label variable isolated_both "No other protest here within 60 days either side"

* --- Keep anchors whose full window lies inside the data ---
drop if event_date - $WIN < $FIRST_DATE
drop if event_date + $WIN > $LAST_DATE

count
local n_anchor = r(N)
display "Anchors with a full 121-day window: " `n_anchor'

tabulate isolated_pre isolated_both, missing

* --- Interval bounds for the link in Part E ---
generate long anchor_id = _n
generate long low_d  = event_date - $WIN
generate long high_d = event_date + $WIN
format low_d high_d event_date %td

* --- Hotspot status ---
merge m:1 panel_id using "$TEMP/et_hotspot.dta", keep(master match)
tabulate _merge
assert _merge == 3
drop _merge

tabulate hotspot isolated_both, missing

isid anchor_id
save "$TEMP/et_anchors.dta", replace

*==============================================================================
* PART D. Location-days with violence against civilians
*==============================================================================

use "$TEMP/et_events.dta", clear

keep if is_vac == 1
keep if time_precision <= $MAX_PRECISION
count
display "VAC events kept: " r(N)

* --- Perpetrator from the ACLED interaction code (as in 03, Part A2) ---
merge 1:1 event_id_cnty using "$TEMP/$PERP_FILE", ///
    keep(master match) keepusing(interaction)
tabulate _merge
count if _merge == 1
display "VAC events without an interaction code: " r(N)
drop _merge

* For violence against civilians the code is X7 (X = perpetrator type),
* except external forces, coded 78.
generate byte int_lo = floor(interaction / 10)
generate byte int_hi = mod(interaction, 10)

generate byte perp = .
replace perp = int_lo if int_hi == 7
replace perp = int_hi if int_lo == 7 & int_hi != 7

label define perp_lbl 1 "State" 2 "Rebel" 3 "Political militia" ///
    4 "Identity militia" 5 "Rioters" 6 "Protesters" 8 "External"
label values perp perp_lbl

tabulate perp, missing

* --- Deaths and events by perpetrator ---
generate double d_vac      = fatalities
generate double d_state    = fatalities * (perp == 1)
generate double d_nonstate = fatalities * inlist(perp, 2, 3, 4)
generate double e_vac      = 1

* --- Collapse to location-day ---
collapse (sum) d_vac d_state d_nonstate e_vac, by(panel_id event_date)
isid panel_id event_date

* Renamed so the date does not clash with the anchor date in Part E
rename event_date vac_date

count
display "VAC location-days: " r(N)

tabstat d_vac d_state d_nonstate e_vac, statistics(sum) ///
    format(%12.0fc) columns(statistics)

save "$TEMP/et_vac_days.dta", replace

*==============================================================================
* PART E. Link VAC location-days to anchors within 60 days
*==============================================================================

use "$TEMP/et_anchors.dta", clear

* One row per anchor x VAC location-day in the same location and window.
* Anchors with no VAC in their window keep one row with missing vac_date.
rangejoin vac_date low_d high_d using "$TEMP/et_vac_days.dta", by(panel_id)

count
display "Rows after the link: " r(N)

count if !missing(vac_date)
display "Anchor x VAC-day pairs: " r(N)

generate int rel_day = vac_date - event_date
assert inrange(rel_day, -$WIN, $WIN) if !missing(rel_day)

*==============================================================================
* PART F. Stacked anchor x window dataset
*==============================================================================

generate byte bin = .
replace bin = 1 if inrange(rel_day, -60, -31)
replace bin = 2 if inrange(rel_day, -30, -15)
replace bin = 3 if inrange(rel_day, -14, -8)
replace bin = 4 if inrange(rel_day, -7, -1)
replace bin = 5 if rel_day == 0
replace bin = 6 if inrange(rel_day, 1, 7)
replace bin = 7 if inrange(rel_day, 8, 14)
replace bin = 8 if inrange(rel_day, 15, 30)
replace bin = 9 if inrange(rel_day, 31, 60)

assert !missing(bin) if !missing(rel_day)

foreach v in d_vac d_state d_nonstate e_vac {
    replace `v' = 0 if missing(`v')
}

* --- Sum within anchor and window ---
collapse (sum) d_vac d_state d_nonstate e_vac, by(anchor_id bin)

* --- Add the windows with no violence as zeros ---
fillin anchor_id bin

* Rows with missing bin are anchors that had no VAC in any window;
* fillin has now given those anchors a zero row for every window.
drop if missing(bin)

foreach v in d_vac d_state d_nonstate e_vac {
    replace `v' = 0 if _fillin == 1
}
drop _fillin

isid anchor_id bin
count
display "Anchor x window rows: " r(N) " (expect " 9 * `n_anchor' ")"
assert _N == 9 * `n_anchor'

* --- Anchor attributes ---
merge m:1 anchor_id using "$TEMP/et_anchors.dta", ///
    keepusing(panel_id event_date hotspot isolated_pre isolated_both ///
    n_protests) assert(match) nogenerate

* --- Window length and per-day rates ---
generate byte bin_days = .
replace bin_days = 30 if inlist(bin, 1, 9)
replace bin_days = 16 if inlist(bin, 2, 8)
replace bin_days = 7  if inlist(bin, 3, 4, 6, 7)
replace bin_days = 1  if bin == 5
assert !missing(bin_days)

* Rates per day, scaled per 100 protest location-days, so that a mean of
* 0.50 reads as "half a death per day across 100 protests"
foreach v in d_vac d_state d_nonstate e_vac {
    generate double `v'_pd = 100 * `v' / bin_days
}

label variable d_vac_pd      "Civilian deaths per day, per 100 protest location-days"
label variable d_state_pd    "Civilian deaths by state forces per day, per 100"
label variable d_nonstate_pd "Civilian deaths by non-state armed actors per day, per 100"
label variable e_vac_pd      "VAC events per day, per 100 protest location-days"

label define bin_lbl 1 "-60 to -31" 2 "-30 to -15" 3 "-14 to -8" ///
    4 "-7 to -1" 5 "Day 0" 6 "1 to 7" 7 "8 to 14" 8 "15 to 30" ///
    9 "31 to 60"
label values bin bin_lbl
label variable bin "Days relative to the protest"

save "$TEMP/et_stacked.dta", replace

*==============================================================================
* PART G. Descriptives
*==============================================================================

display _newline "Mean deaths per day per 100 protest location-days, all anchors"
tabstat d_vac_pd d_state_pd d_nonstate_pd e_vac_pd, by(bin) ///
    statistics(mean) format(%9.3f) nototal

display _newline "Same, anchors with a clean window (no other protest within 60 days)"
tabstat d_vac_pd d_state_pd d_nonstate_pd e_vac_pd if isolated_both == 1, ///
    by(bin) statistics(mean) format(%9.3f) nototal

display _newline "Civilian deaths per day, by hotspot status"
tabstat d_vac_pd, by(bin) statistics(mean) format(%9.3f) nototal
tabstat d_vac_pd if hotspot == 0, by(bin) statistics(mean) format(%9.3f) nototal
tabstat d_vac_pd if hotspot == 1, by(bin) statistics(mean) format(%9.3f) nototal

*==============================================================================
* PART H. Event-time regressions
*==============================================================================
* One fixed effect per anchor: each coefficient is the difference between
* a window and the -60 to -31 window around the same protest.
* SEs clustered by location, because anchors in one location share days.

local outcomes d_vac_pd d_state_pd d_nonstate_pd e_vac_pd

foreach y of local outcomes {
    display _newline "=== Outcome: `y' ==="
    reghdfe `y' ib1.bin, absorb(anchor_id) vce(cluster panel_id)
    estimates store et_`y'

    * Pre-protest windows jointly zero: no rise before the protest
    testparm i(2/4).bin

    * Post-protest windows jointly zero
    testparm i(6/9).bin
}

* --- Clean windows only: no other protest within 60 days ---
display _newline "=== Civilian deaths, clean windows only ==="
reghdfe d_vac_pd ib1.bin if isolated_both == 1, ///
    absorb(anchor_id) vce(cluster panel_id)
estimates store et_clean
testparm i(2/4).bin
testparm i(6/9).bin

* --- Hotspot difference in timing ---
* The hotspot main effect is absorbed by the anchor fixed effects
display _newline "=== Civilian deaths, windows by hotspot status ==="
reghdfe d_vac_pd ib1.bin##i.hotspot, absorb(anchor_id) vce(cluster panel_id)
estimates store et_hot
testparm i(2/9).bin#i.hotspot

* --- Compare ---
estimates table et_d_vac_pd et_clean et_d_state_pd et_d_nonstate_pd ///
    et_e_vac_pd, keep(2.bin 3.bin 4.bin 5.bin 6.bin 7.bin 8.bin 9.bin) ///
    b(%9.3f) se(%9.3f) stats(N N_clust r2)

*==============================================================================
* PART I. Figure: civilian deaths around protests
*==============================================================================

estimates restore et_d_vac_pd
local tcrit = invttail(e(df_r), 0.025)

frame create etplot byte bin double b double lo double hi

forvalues k = 1/9 {
    if `k' == 1 {
        * Reference window
        frame post etplot (`k') (0) (0) (0)
    }
    else {
        local bk  = _b[`k'.bin]
        local sek = _se[`k'.bin]
        frame post etplot (`k') (`bk') (`bk' - `tcrit' * `sek') ///
            (`bk' + `tcrit' * `sek')
    }
}

frame etplot {
    label define bin_lbl 1 "-60 to -31" 2 "-30 to -15" 3 "-14 to -8" ///
        4 "-7 to -1" 5 "Day 0" 6 "1 to 7" 7 "8 to 14" 8 "15 to 30" ///
        9 "31 to 60"
    label values bin bin_lbl

    list, noobs

    * Colorblind-safe: blue estimates, orange marker for the protest day
    twoway (rcap lo hi bin, lcolor("0 114 178")) ///
           (scatter b bin, mcolor("0 114 178") msymbol(circle)), ///
        yline(0, lcolor(gs10)) ///
        xline(4.5, lpattern(dash) lcolor("230 159 0")) ///
        xlabel(1(1)9, valuelabel angle(45) labsize(small)) ///
        ytitle("Civilian deaths per day, per 100 protests" ///
               "(difference from days -60 to -31)") ///
        xtitle("Days relative to the protest") ///
        legend(off) graphregion(color(white)) plotregion(color(white))

    graph export "$OUTPUT/figures/event_time_vac.png", replace width(2000)
}

frame drop etplot

*==============================================================================
* Session info
*==============================================================================

display _newline "=== Session Info ==="
display "Stata version: " c(stata_version)
display "Date: " c(current_date) " " c(current_time)
display "Seed: " c(seed)
display "Window: +/- $WIN days; max time_precision: $MAX_PRECISION"
display "Anchors: " `n_anchor'
which reghdfe
which rangejoin
about

log close
