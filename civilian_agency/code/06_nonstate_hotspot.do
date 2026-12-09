/*==============================================================================
Project:     Civilian Agency in Conflict Zones
Script:      code/06_nonstate_hotspot.do
Author:      Paul Macharia
Created:     9 Dec 2026
Modified:    9 Dec 2026
Purpose:     Direct test of the claim raised after the ARNOVA panel: killings
             of civilians by non-state armed actors rise in the days before
             a protest, and the rise is larger in hotspot locations.
             04_event_time.do estimated non-state deaths for all locations
             pooled, but split by hotspot status only for ALL civilian
             deaths. This script fills that gap.
               A. Load the stacked anchor x window file written by 04
               B. Counts that govern power (anchors and deaths by hotspot)
               C. Descriptives: non-state deaths per day by window, by hotspot
               D. Event-time regressions
                    D1. Non-state and state forces, pooled and split by hotspot
                    D2. Window x hotspot interaction, with joint tests
                    D3. Same interaction, clean windows only
               E. RTF tables and a figure
Design:      Identical to 04_event_time.do. Each protest location-day is an
             anchor. Outcomes are deaths per day per 100 anchors in nine
             windows. One fixed effect per anchor, so each coefficient
             compares a window with days -60 to -31 around the SAME protest.
             SEs are clustered by location. The hotspot main effect is
             absorbed by the anchor fixed effects.
             These are associations around protest dates, not effects.
             Day 0 is a same-day co-occurrence: a daily design cannot order
             a killing and a protest on the same date.
             Many window and subgroup tests are reported. No p-value is
             adjusted for multiplicity.
Input:       Civilian_Protection_November_2026/temp/et_stacked.dta
               (written by 04_event_time.do, Part F)
Output:      output/tables_rtf/tableA5_nonstate_by_hotspot.rtf
             output/tables_rtf/tableA6_hotspot_interaction.rtf
             output/figures/nonstate_by_hotspot.png
             output/logs/06_nonstate_hotspot.log
Run:         do "C:/Users/paulo/ConferenceProject/Civilian_Protection_November_2026/code/06_nonstate_hotspot.do"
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
capture mkdir "$OUTPUT/figures"
capture mkdir "$OUTPUT/tables_rtf"

* --- Start log ---
log using "$OUTPUT/logs/06_nonstate_hotspot.log", replace text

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

* esttab and estadd both come from the estout package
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

foreach v in anchor_id panel_id bin hotspot isolated_both d_nonstate ///
    d_nonstate_pd d_state_pd {
    capture confirm variable `v'
    if _rc != 0 {
        display as error "Variable not found in et_stacked.dta: `v'"
        error 111
    }
}

* One row per anchor and window, nine windows per anchor
isid anchor_id bin
bysort anchor_id: generate byte first_row = (_n == 1)
bysort anchor_id: generate byte n_win = _N
assert n_win == 9
drop n_win

* Hotspot status is an anchor attribute and must not vary within an anchor
bysort anchor_id: assert hotspot == hotspot[1]
assert inlist(hotspot, 0, 1)

display _newline "Anchors by hotspot status"
tabulate hotspot if first_row == 1

count if first_row == 1
display "Anchors in total: " r(N)

*==============================================================================
* PART B. Counts that govern power
*==============================================================================

display _newline "Hotspot locations that contribute at least one anchor"
preserve
    keep if first_row == 1 & hotspot == 1
    bysort panel_id: generate byte first_loc = (_n == 1)
    count if first_loc == 1
    display "Hotspot locations with an anchor: " r(N)
restore

display _newline "Anchors with at least one non-state death, days -7 to -1"
tabulate hotspot if bin == 4 & d_nonstate > 0

display _newline "Anchors with at least one non-state death, day 0"
tabulate hotspot if bin == 5 & d_nonstate > 0

display _newline "Anchors with a clean window (no other protest within 60 days)"
tabulate hotspot if first_row == 1 & isolated_both == 1

*==============================================================================
* PART C. Descriptives
*==============================================================================

display _newline "Non-state deaths per day per 100 anchors: HOTSPOT locations"
tabstat d_nonstate_pd if hotspot == 1, by(bin) statistics(mean) ///
    format(%9.3f) nototal

display _newline "Non-state deaths per day per 100 anchors: OTHER locations"
tabstat d_nonstate_pd if hotspot == 0, by(bin) statistics(mean) ///
    format(%9.3f) nototal

*==============================================================================
* PART D1. Event-time regressions, pooled and split by hotspot
*==============================================================================

* --- Pooled non-state: this should reproduce the pooled column in
*     04_event_time.log (days -7 to -1: 0.399, SE 0.107) ---
display _newline "=== Non-state deaths, all locations ==="
reghdfe d_nonstate_pd ib1.bin, absorb(anchor_id) vce(cluster panel_id)
testparm i(2/4).bin
estadd scalar p_pre = r(p)
testparm i(6/9).bin
estadd scalar p_post = r(p)
estimates store m_ns_all

* --- Non-state and state forces, hotspot (1) and other locations (0) ---
foreach y in d_nonstate_pd d_state_pd {
    foreach h in 1 0 {
        display _newline "=== `y', hotspot == `h' ==="
        reghdfe `y' ib1.bin if hotspot == `h', ///
            absorb(anchor_id) vce(cluster panel_id)
        testparm i(2/4).bin
        estadd scalar p_pre = r(p)
        testparm i(6/9).bin
        estadd scalar p_post = r(p)
        estimates store m_`y'_`h'
    }
}

*==============================================================================
* PART D2. Window x hotspot interaction, non-state and state forces
*==============================================================================
* The interaction coefficient is the hotspot difference in the window
* coefficient. The joint tests ask whether the hotspot difference is
* zero in every window, in the pre-protest windows, and in the
* post-protest windows.

display _newline "=== Non-state deaths, windows x hotspot ==="
reghdfe d_nonstate_pd ib1.bin##i.hotspot, ///
    absorb(anchor_id) vce(cluster panel_id)
testparm i(2/9).bin#i.hotspot
estadd scalar p_int_all = r(p)
testparm i(2/4).bin#i.hotspot
estadd scalar p_int_pre = r(p)
testparm i(6/9).bin#i.hotspot
estadd scalar p_int_post = r(p)
estimates store m_int_ns

display _newline "--- Non-state: key linear combinations ---"
display "Other locations, days -7 to -1"
lincom 4.bin
display "Hotspot locations, days -7 to -1"
lincom 4.bin + 4.bin#1.hotspot
display "Hotspot minus other locations, days -7 to -1"
lincom 4.bin#1.hotspot
display "Hotspot locations, day 0"
lincom 5.bin + 5.bin#1.hotspot
display "Hotspot locations, days 1 to 7"
lincom 6.bin + 6.bin#1.hotspot

display _newline "=== State forces, windows x hotspot (comparison) ==="
reghdfe d_state_pd ib1.bin##i.hotspot, ///
    absorb(anchor_id) vce(cluster panel_id)
testparm i(2/9).bin#i.hotspot
estadd scalar p_int_all = r(p)
testparm i(2/4).bin#i.hotspot
estadd scalar p_int_pre = r(p)
testparm i(6/9).bin#i.hotspot
estadd scalar p_int_post = r(p)
estimates store m_int_st

*==============================================================================
* PART D3. Interaction, clean windows only
*==============================================================================

count if bin == 1 & hotspot == 1 & isolated_both == 1
local n_clean_hot = r(N)
display "Hotspot anchors with a clean window: " `n_clean_hot'
if `n_clean_hot' < 100 {
    display as error "Fewer than 100 hotspot anchors with a clean window"
    error 2001
}

display _newline "=== Non-state deaths, windows x hotspot, clean windows ==="
reghdfe d_nonstate_pd ib1.bin##i.hotspot if isolated_both == 1, ///
    absorb(anchor_id) vce(cluster panel_id)
testparm i(2/9).bin#i.hotspot
estadd scalar p_int_all = r(p)
testparm i(2/4).bin#i.hotspot
estadd scalar p_int_pre = r(p)
testparm i(6/9).bin#i.hotspot
estadd scalar p_int_post = r(p)
estimates store m_int_ns_clean

*==============================================================================
* PART E1. RTF tables
*==============================================================================

* --- Window labels and coefficient lists ---
local binlabs `" "-30 to -15" "-14 to -8" "-7 to -1" "Day 0" "1 to 7" "8 to 14" "15 to 30" "31 to 60" "'

local keepmain ""
local keepint  ""
local lbl_main ""
local lbl_int  ""
local k = 1
foreach bl of local binlabs {
    local ++k
    local keepmain `keepmain' `k'.bin
    local keepint  `keepint' `k'.bin#1.hotspot
    local lbl_main `lbl_main' `k'.bin `"`bl'"'
    local lbl_int  `lbl_int' `k'.bin#1.hotspot `"Hotspot x `bl'"'
}
display "Window coefficients kept: `keepmain'"
display "Interaction coefficients kept: `keepint'"

* --- Table A5: non-state and state forces, by hotspot status ---
esttab m_ns_all m_d_nonstate_pd_1 m_d_nonstate_pd_0 ///
    m_d_state_pd_1 m_d_state_pd_0 ///
    using "$OUTPUT/tables_rtf/tableA5_nonstate_by_hotspot.rtf", ///
    rtf replace ///
    b(3) se(3) star(* 0.1 ** 0.05 *** 0.01) nonumbers ///
    title("Table A5. Civilian deaths around protests, by perpetrator and hotspot status") ///
    mtitles("(1) Non-state, all" "(2) Non-state, hotspot" ///
        "(3) Non-state, other" "(4) State, hotspot" "(5) State, other") ///
    keep(`keepmain') order(`keepmain') coeflabels(`lbl_main') ///
    stats(N N_clust r2 p_pre p_post, ///
        fmt(%9.0fc %9.0fc %9.3f %9.3f %9.3f) ///
        labels("Observations" "Clusters (locations)" "R-squared" ///
        "p, pre-protest windows jointly zero" ///
        "p, post-protest windows jointly zero")) ///
    nonotes addnotes( ///
        "Notes: Outcome is civilian deaths per day per 100 protest location-days. Each coefficient is the difference from days -60 to -31 around the same protest (one fixed effect per protest location-day)." ///
        "Standard errors, clustered by location, in parentheses. * p<0.10, ** p<0.05, *** p<0.01. No adjustment for multiple tests." ///
        "Hotspot is the static location-level indicator in the analysis panel. Non-state actors are rebel, political militia and identity militia groups." ///
        "Estimates are associations around protest dates. Day 0 is a same-day co-occurrence.")

* --- Table A6: window x hotspot interaction ---
esttab m_int_ns m_int_ns_clean m_int_st ///
    using "$OUTPUT/tables_rtf/tableA6_hotspot_interaction.rtf", ///
    rtf replace ///
    b(3) se(3) star(* 0.1 ** 0.05 *** 0.01) nonumbers ///
    title("Table A6. Hotspot differences in the timing of civilian deaths around protests") ///
    mtitles("(1) Non-state" "(2) Non-state, clean windows" "(3) State") ///
    keep(`keepmain' `keepint') order(`keepmain' `keepint') ///
    coeflabels(`lbl_main' `lbl_int') ///
    stats(N N_clust r2 p_int_all p_int_pre p_int_post, ///
        fmt(%9.0fc %9.0fc %9.3f %9.3f %9.3f %9.3f) ///
        labels("Observations" "Clusters (locations)" "R-squared" ///
        "p, all hotspot interactions jointly zero" ///
        "p, pre-protest interactions jointly zero" ///
        "p, post-protest interactions jointly zero")) ///
    nonotes addnotes( ///
        "Notes: Window rows give the coefficient for non-hotspot locations. Hotspot rows give the additional difference in hotspot locations. The hotspot main effect is absorbed by the protest fixed effects." ///
        "Outcome is civilian deaths per day per 100 protest location-days, relative to days -60 to -31 around the same protest. Standard errors, clustered by location, in parentheses." ///
        "* p<0.10, ** p<0.05, *** p<0.01. No adjustment for multiple tests. Column (2) keeps protests with no other protest in the same location within 60 days.")

*==============================================================================
* PART E2. Figure: non-state deaths around protests, hotspot vs other
*==============================================================================

capture frame drop etplot2
frame create etplot2 byte bin byte grp double x double b double lo double hi

forvalues g = 0/1 {
    estimates restore m_d_nonstate_pd_`g'
    local tcrit = invttail(e(df_r), 0.025)
    forvalues k = 2/9 {
        local bk  = _b[`k'.bin]
        local sek = _se[`k'.bin]
        local xk  = `k' + cond(`g' == 1, 0.12, -0.12)
        frame post etplot2 (`k') (`g') (`xk') (`bk') ///
            (`bk' - `tcrit' * `sek') (`bk' + `tcrit' * `sek')
    }
}

frame etplot2 {
    count
    assert r(N) == 16
    list, noobs

    * Colorblind-safe: blue circles for hotspot, orange diamonds for other
    twoway (rcap lo hi x if grp == 1, lcolor("0 114 178")) ///
           (scatter b x if grp == 1, mcolor("0 114 178") msymbol(circle)) ///
           (rcap lo hi x if grp == 0, lcolor("230 159 0")) ///
           (scatter b x if grp == 0, mcolor("230 159 0") msymbol(diamond)), ///
        yline(0, lcolor(gs10)) ///
        xline(4.5, lpattern(dash) lcolor(gs8)) ///
        xlabel(2 "-30 to -15" 3 "-14 to -8" 4 "-7 to -1" 5 "Day 0" ///
            6 "1 to 7" 7 "8 to 14" 8 "15 to 30" 9 "31 to 60", ///
            angle(45) labsize(small)) ///
        legend(order(2 "Hotspot locations" 4 "Other locations") ///
            rows(1) position(6)) ///
        ytitle("Non-state civilian deaths per day, per 100 protests" ///
               "(difference from days -60 to -31)") ///
        xtitle("Days relative to the protest") ///
        graphregion(color(white)) plotregion(color(white))

    graph export "$OUTPUT/figures/nonstate_by_hotspot.png", replace width(2000)
}

frame drop etplot2

*==============================================================================
* Session info
*==============================================================================

display _newline "=== Session Info ==="
display "Stata version: " c(stata_version)
display "Date: " c(current_date) " " c(current_time)
display "Seed: " c(seed)
which reghdfe
which esttab
about

log close
