/*==============================================================================
Project:     Civilian Agency in Conflict Zones
Script:      code/07_state_vs_nonstate.do
Author:      Paul Macharia
Created:     9 Dec 2026
Modified:    9 Dec 2026
Purpose:     Formal test of H2 (state contrast): is the pre-protest rise in
             civilian deaths larger for non-state armed actors than for
             state forces? 04 and 06 estimate each perpetrator separately
             and never test the difference. This script does.
               A. Load the stacked anchor x window file written by 04
               B. Stack the two perpetrator outcomes (long by perpetrator)
               C. Absolute scale: window x non-state interaction
                    C1. All anchors
                    C2. Clean windows only
                    C3. Check against a difference-outcome regression
               D. Relative scale: each perpetrator's rate as a percentage
                  of its own reference-window mean
               E. RTF table
Design:      Same as 04 and 06. Each protest location-day is an anchor;
             outcomes are deaths per day per 100 anchors in nine windows.
             The stacked model has one fixed effect per anchor x perpetrator,
             so each perpetrator keeps its own reference window. The
             window x non-state coefficient is the non-state window
             coefficient minus the state window coefficient. SEs are
             clustered by location, which allows the state and non-state
             errors of the same location to be correlated.
             Why two scales: non-state actors account for 81.2% of civilian
             deaths, so a larger absolute rise may only reflect a larger
             base. Part D asks whether the rise is larger relative to each
             perpetrator's own baseline. Part D treats the reference means
             as fixed and so understates uncertainty slightly.
             These are associations around protest dates, not effects.
             No p-value is adjusted for multiple tests.
Input:       Civilian_Protection_November_2026/temp/et_stacked.dta
               (written by 04_event_time.do, Part F)
Output:      output/tables_rtf/tableA7_state_vs_nonstate.rtf
             output/logs/07_state_vs_nonstate.log
Run:         do "C:/Users/paulo/ConferenceProject/Civilian_Protection_November_2026/code/07_state_vs_nonstate.do"
Packages:    ftools, reghdfe, estout (installed below if absent)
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

global OUTPUT       "$PROJECT_ROOT/output"
global TEMP         "$PROJECT_ROOT/temp"

* capture: the folders may already exist, which is not an error
capture mkdir "$OUTPUT"
capture mkdir "$OUTPUT/logs"
capture mkdir "$OUTPUT/tables_rtf"

* --- Start log ---
log using "$OUTPUT/logs/07_state_vs_nonstate.log", replace text

*==============================================================================
* Packages
*==============================================================================

* ftools must come before reghdfe
foreach pkg in ftools reghdfe {
    capture which `pkg'
    if _rc != 0 {
        display "Installing `pkg'"
        ssc install `pkg', replace
    }
}

capture which esttab
if _rc != 0 {
    display "Installing estout"
    ssc install estout, replace
}

*==============================================================================
* Input validation
*==============================================================================

capture confirm file "$TEMP/et_stacked.dta"
if _rc != 0 {
    display as error "File not found: $TEMP/et_stacked.dta"
    display as error "Run 04_event_time.do first; it writes this file."
    error 601
}

*==============================================================================
* PART A. Load the stacked anchor x window file
*==============================================================================

use "$TEMP/et_stacked.dta", clear

foreach v in anchor_id panel_id bin hotspot isolated_both ///
    d_state_pd d_nonstate_pd {
    capture confirm variable `v'
    if _rc != 0 {
        display as error "Variable not found in et_stacked.dta: `v'"
        error 111
    }
}

isid anchor_id bin

count if bin == 1
local n_anchor = r(N)
display "Anchors: " `n_anchor'

keep anchor_id panel_id bin hotspot isolated_both d_state_pd d_nonstate_pd

*==============================================================================
* PART B. Stack the two perpetrator outcomes
*==============================================================================
* perp = 1 state forces, perp = 2 non-state armed actors

rename d_state_pd    d_pd1
rename d_nonstate_pd d_pd2

reshape long d_pd, i(anchor_id bin) j(perp)

count
display "Rows after stacking: " r(N) " (expect " 18 * `n_anchor' ")"
assert _N == 18 * `n_anchor'

generate byte nonstate = (perp == 2)
label define nonstate_lbl 0 "State forces" 1 "Non-state armed actors"
label values nonstate nonstate_lbl
label variable nonstate "Perpetrator is a non-state armed actor"
label variable d_pd "Civilian deaths per day, per 100 protest location-days"

* One fixed effect per anchor x perpetrator
egen long anchor_perp = group(anchor_id perp)
label variable anchor_perp "Anchor x perpetrator fixed-effect group"

isid anchor_perp bin

display _newline "Mean deaths per day per 100 anchors, by window and perpetrator"
tabstat d_pd if nonstate == 0, by(bin) statistics(mean) format(%9.3f) nototal
tabstat d_pd if nonstate == 1, by(bin) statistics(mean) format(%9.3f) nototal

*==============================================================================
* PART C1. Absolute scale, all anchors
*==============================================================================
* Window rows = state forces. Window x non-state rows = non-state minus state.

display _newline "=== Absolute scale: window x non-state, all anchors ==="
reghdfe d_pd ib1.bin##i.nonstate, ///
    absorb(anchor_perp) vce(cluster panel_id)

* H2 test: pre-protest windows equal for both perpetrators
testparm i(2/4).bin#1.nonstate
estadd scalar p_diff_pre = r(p)

testparm i(6/9).bin#1.nonstate
estadd scalar p_diff_post = r(p)

testparm i(2/9).bin#1.nonstate
estadd scalar p_diff_all = r(p)
estimates store m_abs

display _newline "--- Key contrasts, days -7 to -1 ---"
display "State forces"
lincom 4.bin
display "Non-state armed actors (should match 0.399 in 04 and 06)"
lincom 4.bin + 4.bin#1.nonstate
display "Non-state minus state"
lincom 4.bin#1.nonstate

* Keep the difference for the check in C3
scalar b_diff_w4 = _b[4.bin#1.nonstate]

*==============================================================================
* PART C2. Absolute scale, clean windows only
*==============================================================================

display _newline "=== Absolute scale: window x non-state, clean windows ==="
reghdfe d_pd ib1.bin##i.nonstate if isolated_both == 1, ///
    absorb(anchor_perp) vce(cluster panel_id)

testparm i(2/4).bin#1.nonstate
estadd scalar p_diff_pre = r(p)

testparm i(6/9).bin#1.nonstate
estadd scalar p_diff_post = r(p)

testparm i(2/9).bin#1.nonstate
estadd scalar p_diff_all = r(p)
estimates store m_abs_clean

*==============================================================================
* PART C3. Check: difference-outcome regression on the wide data
*==============================================================================
* Regressing (non-state minus state) on the windows with anchor fixed effects
* must give the same point estimates as the interaction in C1.

preserve
    keep if perp == 2
    keep anchor_id bin
    tempfile keys
    save `keys'
restore

* Rebuild the wide difference from the stacked data
frame copy default chk
frame chk {
    keep anchor_id bin perp d_pd panel_id
    reshape wide d_pd, i(anchor_id bin) j(perp)
    generate double d_diff = d_pd2 - d_pd1
    label variable d_diff "Non-state minus state deaths per day, per 100"

    reghdfe d_diff ib1.bin, absorb(anchor_id) vce(cluster panel_id)
    display "Difference regression, days -7 to -1: " _b[4.bin]
    display "Interaction in C1, days -7 to -1:     " b_diff_w4
    assert reldif(_b[4.bin], b_diff_w4) < 1e-6
}
frame drop chk

*==============================================================================
* PART D. Relative scale
*==============================================================================
* Each perpetrator's rate is divided by its own reference-window mean
* (days -60 to -31, all anchors) and multiplied by 100. A coefficient of
* 50 then reads as "50% above that perpetrator's reference level".

quietly summarize d_pd if bin == 1 & perp == 1
scalar ref_state = r(mean)
quietly summarize d_pd if bin == 1 & perp == 2
scalar ref_nonstate = r(mean)

display "Reference mean, state forces:  " ref_state
display "Reference mean, non-state:     " ref_nonstate

if ref_state <= 0 | ref_nonstate <= 0 {
    display as error "A reference-window mean is zero; relative scale undefined"
    error 459
}

generate double d_rel = .
replace d_rel = 100 * d_pd / ref_state    if perp == 1
replace d_rel = 100 * d_pd / ref_nonstate if perp == 2
label variable d_rel "Deaths per day as % of own reference-window mean"

count if missing(d_rel)
assert r(N) == 0

display _newline "=== Relative scale: window x non-state, all anchors ==="
reghdfe d_rel ib1.bin##i.nonstate, ///
    absorb(anchor_perp) vce(cluster panel_id)

testparm i(2/4).bin#1.nonstate
estadd scalar p_diff_pre = r(p)

testparm i(6/9).bin#1.nonstate
estadd scalar p_diff_post = r(p)

testparm i(2/9).bin#1.nonstate
estadd scalar p_diff_all = r(p)
estimates store m_rel

display _newline "--- Key contrasts, days -7 to -1, % of own reference ---"
display "State forces"
lincom 4.bin
display "Non-state armed actors"
lincom 4.bin + 4.bin#1.nonstate
display "Non-state minus state"
lincom 4.bin#1.nonstate

*==============================================================================
* PART E. RTF table
*==============================================================================

local binlabs `" "-30 to -15" "-14 to -8" "-7 to -1" "Day 0" "1 to 7" "8 to 14" "15 to 30" "31 to 60" "'

local keepmain ""
local keepint  ""
local lbl_main ""
local lbl_int  ""
local k = 1
foreach bl of local binlabs {
    local ++k
    local keepmain `keepmain' `k'.bin
    local keepint  `keepint' `k'.bin#1.nonstate
    local lbl_main `lbl_main' `k'.bin `"State: `bl'"'
    local lbl_int  `lbl_int' `k'.bin#1.nonstate `"Non-state minus state: `bl'"'
}

esttab m_abs m_abs_clean m_rel ///
    using "$OUTPUT/tables_rtf/tableA7_state_vs_nonstate.rtf", ///
    rtf replace ///
    b(3) se(3) star(* 0.1 ** 0.05 *** 0.01) nonumbers ///
    title("Table A7. Non-state versus state civilian deaths around protests") ///
    mtitles("(1) Absolute" "(2) Absolute, clean windows" ///
        "(3) Relative to own reference") ///
    keep(`keepmain' `keepint') order(`keepmain' `keepint') ///
    coeflabels(`lbl_main' `lbl_int') ///
    stats(N N_clust p_diff_pre p_diff_post p_diff_all, ///
        fmt(%9.0fc %9.0fc %9.3f %9.3f %9.3f) ///
        labels("Observations (anchor x window x perpetrator)" ///
        "Clusters (locations)" ///
        "p, pre-protest differences jointly zero" ///
        "p, post-protest differences jointly zero" ///
        "p, all differences jointly zero")) ///
    nonotes addnotes( ///
        "Notes: Columns 1 and 2: deaths per day per 100 protest location-days. Column 3: deaths per day as a percentage of each perpetrator's days -60 to -31 mean." ///
        "Each coefficient is relative to days -60 to -31 around the same protest, with one fixed effect per protest location-day and perpetrator." ///
        "State rows give the state-forces window coefficient. Difference rows give the non-state coefficient minus the state coefficient." ///
        "Standard errors, clustered by location, in parentheses. * p<0.10, ** p<0.05, *** p<0.01. No adjustment for multiple tests." ///
        "Estimates are associations around protest dates. Day 0 is a same-day co-occurrence.")

*==============================================================================
* Session info
*==============================================================================

display _newline "=== Session Info ==="
display "Stata version: " c(stata_version)
display "Date: " c(current_date) " " c(current_time)
display "Seed: " c(seed)
display "Anchors: " `n_anchor'
display "Observations in memory: " _N
which reghdfe
which esttab
about

log close
