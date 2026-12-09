/*==============================================================================
Project:     Civilian Agency in Conflict Zones
Script:      code/05_coclustering.do
Author:      Paul Macharia
Created:     19 Nov 2026
Modified:    19 Nov 2026
Purpose:     Do protests and violence against civilians (VAC) burst
             together in the same place, beyond what each series' own
             burstiness would produce by chance?
               A. Daily series: protest days and VAC days by location
               B. Co-occurrence beyond chance (shift test)
               C. Bursty trains: sizes, and a shuffled-gap benchmark
               D. Train ordering: when trains overlap, which starts first
Design:
  B. For each protest location-day, I record whether a VAC day falls in
     the same location 1-7 days before, on the same day, or 1-7 days
     after. The null shifts each location's entire VAC series by a random
     31 to 365 days (either direction). That keeps each series' own
     clustering and its local trend, and breaks only the alignment
     between the two series at the scale of days. The p-value is the
     share of shifted runs that match or exceed the observed share.
  C. A bursty train is a run of event days in which each follows the
     previous one within DT days (Karsai et al. 2012). E is the number of
     event days in a train. For independent events, P(E) decays
     exponentially; for correlated bursts it is heavy-tailed. The
     benchmark shuffles the gaps between event days within each
     location, which keeps the gap distribution and removes their order.
  D. For each VAC train, I find protest trains in the same location that
     overlap it (within DT days) and record which started first.
Input:       temp/et_events.dta   (written by 04_event_time.do, Part B)
             temp/et_vac_days.dta (written by 04_event_time.do, Part D)
Output:      temp/cc_*.dta, output/data/cc_trains.csv
             output/figures/cc_train_ccdf.png
             output/logs/05_coclustering.log
Run:         do "C:/Users/paulo/ConferenceProject/Civilian_Protection_November_2026/code/05_coclustering.do"
Packages:    rangestat, rangejoin (installed by 04_event_time.do)
==============================================================================*/

* --- Setup ---
clear all
set more off
set varabbrev off
capture log close _all
version 16
set seed 20261119

* --- Paths ---
global CONF_ROOT    "C:/Users/paulo/ConferenceProject"
global PROJECT_ROOT "$CONF_ROOT/Civilian_Protection_November_2026"
cd "$PROJECT_ROOT"

global OUTPUT       "$PROJECT_ROOT/output"
global TEMP         "$PROJECT_ROOT/temp"

capture mkdir "$OUTPUT"
capture mkdir "$OUTPUT/logs"
capture mkdir "$OUTPUT/figures"
capture mkdir "$OUTPUT/data"

* --- Start log ---
log using "$OUTPUT/logs/05_coclustering.log", replace text

*==============================================================================
* SETTINGS
*==============================================================================

* Co-occurrence window, days either side (Part B)
global CW 7

* Null shifts: whole VAC series moved by SHIFT_MIN to SHIFT_MAX days
global SHIFT_MIN 31
global SHIFT_MAX 365

* Shifted runs for the null distribution (200 takes several minutes)
global REPS 200

* Maximum gap within a bursty train, days (Parts C and D). The event-time
* results show bursts of one to three weeks, hence 14.
global DT 14

* Same date-precision rule as 04_event_time.do (1 = exact day)
global MAX_PRECISION 1

*==============================================================================
* Input validation
*==============================================================================

foreach f in "$TEMP/et_events.dta" "$TEMP/et_vac_days.dta" {
    capture confirm file "`f'"
    if _rc != 0 {
        display as error "File not found: `f' (run 04_event_time.do first)"
        error 601
    }
}

capture which rangejoin
if _rc != 0 {
    ssc install rangestat, replace
    ssc install rangejoin, replace
}

*==============================================================================
* PART A. Daily series
*==============================================================================

* --- A1. Protest location-days ---
use "$TEMP/et_events.dta", clear

keep if is_prot == 1
keep if time_precision <= $MAX_PRECISION

generate byte one = 1
collapse (sum) n_prot = one, by(panel_id event_date)
rename event_date prot_date
isid panel_id prot_date

count
display "Protest location-days: " r(N)

save "$TEMP/cc_prot_days_all.dta", replace

* --- A2. VAC location-days (already exact-date only, from 04) ---
use "$TEMP/et_vac_days.dta", clear
isid panel_id vac_date

count
display "VAC location-days: " r(N)

* --- A3. Locations with both series ---
* Co-occurrence is only possible where both occur
keep panel_id
duplicates drop
generate byte has_vac = 1
save "$TEMP/cc_vac_locs.dta", replace

use "$TEMP/cc_prot_days_all.dta", clear
merge m:1 panel_id using "$TEMP/cc_vac_locs.dta", keep(master match)
tabulate _merge
generate byte both_series = (_merge == 3)
drop _merge has_vac

count if both_series == 1
display "Protest location-days in locations that also have VAC: " r(N)

quietly levelsof panel_id if both_series == 1
display "Locations with both series: " r(r)

keep if both_series == 1
drop both_series

generate long prot_id = _n
generate long low_w  = prot_date - $CW
generate long high_w = prot_date + $CW
format prot_date low_w high_w %td

save "$TEMP/cc_prot_days.dta", replace

* --- A4. Combined series for Parts C and D ---
use panel_id prot_date using "$TEMP/cc_prot_days_all.dta", clear
rename prot_date date
generate str1 type = "P"
save "$TEMP/cc_series.dta", replace

use panel_id vac_date using "$TEMP/et_vac_days.dta", clear
rename vac_date date
generate str1 type = "V"
append using "$TEMP/cc_series.dta"

format date %td
isid type panel_id date
tabulate type
save "$TEMP/cc_series.dta", replace

*==============================================================================
* PART B. Co-occurrence beyond chance
*==============================================================================

* --- Program: share of protest days with a VAC day in each window ---
* Returns nine shares: windows pre / same / post, for all VAC, VAC by
* state forces (st) and VAC by non-state armed actors (ns).
capture program drop co_share
program define co_share, rclass
    args vacfile

    use "$TEMP/cc_prot_days.dta", clear
    rangejoin vac_date low_w high_w using "`vacfile'", by(panel_id)

    generate int rel = vac_date - prot_date
    generate byte st = (d_state > 0 & !missing(d_state))
    generate byte ns = (d_nonstate > 0 & !missing(d_nonstate))

    * inrange() is 0 when rel is missing (no VAC day in the window)
    generate byte pre_all  = inrange(rel, -$CW, -1)
    generate byte same_all = (rel == 0)
    generate byte post_all = inrange(rel, 1, $CW)

    generate byte pre_st  = pre_all  * st
    generate byte same_st = same_all * st
    generate byte post_st = post_all * st

    generate byte pre_ns  = pre_all  * ns
    generate byte same_ns = same_all * ns
    generate byte post_ns = post_all * ns

    collapse (max) pre_all same_all post_all pre_st same_st post_st ///
        pre_ns same_ns post_ns, by(prot_id)

    foreach v in pre_all same_all post_all pre_st same_st post_st ///
        pre_ns same_ns post_ns {
        quietly summarize `v'
        return scalar `v' = r(mean)
    }
    return scalar n = _N
end

* --- B1. Observed shares ---
co_share "$TEMP/et_vac_days.dta"

display "Protest days used: " r(n)
local stats pre_all same_all post_all pre_st same_st post_st ///
    pre_ns same_ns post_ns
foreach v of local stats {
    scalar obs_`v' = r(`v')
    display "Observed share, `v': " %6.4f obs_`v'
}

* --- B2. Null distribution from shifted VAC series ---
frame create ccnull int rep double pre_all double same_all ///
    double post_all double pre_st double same_st double post_st ///
    double pre_ns double same_ns double post_ns

tempfile shifted

forvalues rep = 1/$REPS {
    quietly {
        use "$TEMP/et_vac_days.dta", clear

        * One offset per location: 31 to 365 days, random direction
        sort panel_id vac_date
        by panel_id: generate double u_off = runiform() if _n == 1
        by panel_id: generate double u_sgn = runiform() if _n == 1
        by panel_id: replace u_off = u_off[1]
        by panel_id: replace u_sgn = u_sgn[1]

        generate int offset = $SHIFT_MIN + ///
            floor(u_off * ($SHIFT_MAX - $SHIFT_MIN + 1))
        replace offset = -offset if u_sgn < 0.5

        replace vac_date = vac_date + offset
        drop u_off u_sgn offset
        save `shifted', replace

        co_share "`shifted'"
    }

    frame post ccnull (`rep') (r(pre_all)) (r(same_all)) (r(post_all)) ///
        (r(pre_st)) (r(same_st)) (r(post_st)) ///
        (r(pre_ns)) (r(same_ns)) (r(post_ns))

    if mod(`rep', 25) == 0 {
        display "Shifted runs completed: `rep' of $REPS"
    }
}

* --- B3. Compare observed with the null ---
frame ccnull {
    count
    display "Null runs: " r(N)

    display _newline "Window x VAC type | observed | null mean | ratio | p"
    foreach v of local stats {
        quietly summarize `v'
        local nmean = r(mean)

        quietly count if `v' >= obs_`v'
        local pval = (r(N) + 1) / (_N + 1)

        local ratio = obs_`v' / `nmean'

        display %-10s "`v'" "  " %6.4f obs_`v' "  " %6.4f `nmean' ///
            "  " %5.2f `ratio' "  " %6.4f `pval'
    }

    save "$TEMP/cc_null_shares.dta", replace
}

*==============================================================================
* PART C. Bursty trains
*==============================================================================

* --- C1. Observed trains ---
use "$TEMP/cc_series.dta", clear

sort type panel_id date
by type panel_id: generate int gap = date - date[_n-1]
generate byte newtrain = missing(gap) | gap > $DT
by type panel_id: generate long train = sum(newtrain)

collapse (count) E = date (min) t_start = date (max) t_stop = date, ///
    by(type panel_id train)

generate int dur = t_stop - t_start + 1
generate str8 version = "observed"
format t_start t_stop %td

label variable E   "Event days in the train"
label variable dur "Train length in days"

display _newline "Observed trains: event days per train, by type"
tabstat E dur, by(type) statistics(n mean p50 p90 p99 max) ///
    format(%9.1f) nototal

save "$TEMP/cc_trains_obs.dta", replace

* --- C2. Benchmark: gaps shuffled within each location ---
use "$TEMP/cc_series.dta", clear

sort type panel_id date
by type panel_id: generate int gap = date - date[_n-1]

* The first event keeps its place; the remaining gaps are reordered
generate double u = runiform()
replace u = -1 if missing(gap)
sort type panel_id u

generate byte newtrain = missing(gap) | gap > $DT
by type panel_id: generate long train = sum(newtrain)

* Dates are not needed: a train's size depends only on its gaps
collapse (count) E = newtrain, by(type panel_id train)
generate str8 version = "shuffled"

display _newline "Shuffled-gap trains: event days per train, by type"
tabstat E, by(type) statistics(n mean p50 p90 p99 max) ///
    format(%9.1f) nototal

save "$TEMP/cc_trains_shuf.dta", replace

* --- C3. Distribution of train sizes, observed vs shuffled ---
use type E version using "$TEMP/cc_trains_obs.dta", clear
append using "$TEMP/cc_trains_shuf.dta", keep(type E version)

generate str12 group = type + " " + version
label variable group "Series and version"

generate byte E_cat = .
replace E_cat = 1 if E == 1
replace E_cat = 2 if E == 2
replace E_cat = 3 if inrange(E, 3, 4)
replace E_cat = 4 if inrange(E, 5, 9)
replace E_cat = 5 if inrange(E, 10, 19)
replace E_cat = 6 if E >= 20 & !missing(E)
assert !missing(E_cat)

label define ecat_lbl 1 "1" 2 "2" 3 "3-4" 4 "5-9" 5 "10-19" 6 "20+"
label values E_cat ecat_lbl
label variable E_cat "Event days per train"

display _newline "Share of trains by size (column percent)"
tabulate E_cat group, column nofreq

* --- C4. CCDF of train sizes, log-log ---
* P(E >= e) for each group: count trains at each size, then cumulate
* from the largest size down
generate long one = 1
collapse (sum) n_trains = one, by(group E)

bysort group: egen long n_total = total(n_trains)
gsort group -E
by group: generate long n_ge = sum(n_trains)
generate double ccdf = n_ge / n_total

label variable ccdf "Share of trains with at least E event days"

save "$TEMP/cc_ccdf.dta", replace

* Colorblind-safe: protest blue, VAC orange; shuffled dashed
twoway (line ccdf E if group == "P observed", ///
            lcolor("0 114 178") lpattern(solid) lwidth(medthick)) ///
       (line ccdf E if group == "P shuffled", ///
            lcolor("0 114 178") lpattern(dash)) ///
       (line ccdf E if group == "V observed", ///
            lcolor("230 159 0") lpattern(solid) lwidth(medthick)) ///
       (line ccdf E if group == "V shuffled", ///
            lcolor("230 159 0") lpattern(dash)), ///
    xscale(log) yscale(log) ///
    xlabel(1 2 5 10 20 50 100 200 500) ///
    ylabel(1 0.1 0.01 0.001 0.0001, angle(0)) ///
    xtitle("Event days in the train (E)") ///
    ytitle("Share of trains with at least E event days") ///
    legend(order(1 "Protest, observed" 2 "Protest, gaps shuffled" ///
                 3 "VAC, observed" 4 "VAC, gaps shuffled") ///
           cols(2) position(6)) ///
    graphregion(color(white)) plotregion(color(white))

graph export "$OUTPUT/figures/cc_train_ccdf.png", replace width(2000)

* --- C5. Export observed trains for power-law fitting outside Stata ---
use "$TEMP/cc_trains_obs.dta", clear
export delimited type panel_id train E dur t_start t_stop ///
    using "$OUTPUT/data/cc_trains.csv", replace

*==============================================================================
* PART D. Train ordering: when trains overlap, which starts first?
*==============================================================================

* --- D1. Protest trains ---
use "$TEMP/cc_trains_obs.dta", clear
keep if type == "P"
keep panel_id train E t_start t_stop
rename train   p_train
rename E       p_E
rename t_start p_start
rename t_stop  p_stop
save "$TEMP/cc_ptrains.dta", replace

* --- D2. VAC trains, paired with every protest train in the location ---
use "$TEMP/cc_trains_obs.dta", clear
keep if type == "V"
keep panel_id train E t_start t_stop
rename train   v_train
rename E       v_E
rename t_start v_start
rename t_stop  v_stop

generate long v_id = _n
count
local n_vtrains = r(N)
display "VAC trains: " `n_vtrains'

joinby panel_id using "$TEMP/cc_ptrains.dta", unmatched(master)
tabulate _merge
count
display "VAC train x protest train pairs (incl. unmatched): " r(N)

* --- D3. Overlap within DT days ---
generate byte overlap = (_merge == 3) & ///
    p_start <= v_stop + $DT & p_stop >= v_start - $DT
drop _merge

* VAC trains that overlap at least one protest train
bysort v_id: egen byte any_overlap = max(overlap)

preserve
    bysort v_id: keep if _n == 1
    count
    assert r(N) == `n_vtrains'
    display _newline "Share of VAC trains overlapping a protest train"
    summarize any_overlap
    display "By VAC train size"
    tabstat any_overlap, by(v_E) statistics(mean n) format(%6.3f) nototal
restore

* --- D4. Which started first, among overlapping pairs ---
keep if overlap == 1
count
display "Overlapping pairs: " r(N)

* Positive lead: the protest train started first
generate int lead = v_start - p_start

generate byte order = .
replace order = 1 if lead > 0
replace order = 2 if lead == 0
replace order = 3 if lead < 0
assert !missing(order)

label define order_lbl 1 "Protest train first" 2 "Same day" ///
    3 "VAC train first"
label values order order_lbl

display _newline "Which train started first (all overlapping pairs)"
tabulate order

display _newline "Pairs where both trains have 3+ event days"
tabulate order if p_E >= 3 & v_E >= 3

display _newline "Lead in days (positive = protest first)"
summarize lead, detail

save "$TEMP/cc_train_pairs.dta", replace

*==============================================================================
* Session info
*==============================================================================

display _newline "=== Session Info ==="
display "Stata version: " c(stata_version)
display "Date: " c(current_date) " " c(current_time)
display "Seed: " c(seed)
display "Window: +/- $CW days; shifts $SHIFT_MIN-$SHIFT_MAX days; reps $REPS"
display "Train gap DT: $DT days; max time_precision: $MAX_PRECISION"
which rangejoin
about

log close
