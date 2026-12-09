# Civilian Agency in Conflict Zones: analysis code

Stata code for the paper "Civilian Agency in Conflict Zones" (Paul Macharia).
These scripts are the canonical pipeline as of 9 December 2026. They are
copied verbatim from the working folder
`ConferenceProject/Civilian_Protection_November_2026/code/`. No data, logs or
output are included.

## Scripts and run order

| Script | Purpose | Reads | Writes (main) |
| --- | --- | --- | --- |
| `00_programs.do` | RTF table helpers (`pd_pfmt`, `pd_regtable`, `pd_texttable`) | none | none |
| `01_analysis.do` | Monthly location panel: H1 to H4c of the 11.04 draft, appendix tables | `data/merged/analysis_data_extended.dta` | `output/tables_rtf/*.rtf`, figures |
| `03_civilian_followup.do` | Perpetrator split, H4a by fatality component, pre-2010 hotspot, PPML / winsorized / asinh, burstiness stationarity | panel, `acled_events_clean.dta`, raw ACLED csv | `temp/acled_csv_interaction.dta`, `temp/panel_perpetrator.dta` |
| `04_event_time.do` | Daily event-time design around protests, by perpetrator | panel, events, `temp/acled_csv_interaction.dta` | `temp/et_stacked.dta`, `temp/et_events.dta`, `temp/et_vac_days.dta` |
| `05_coclustering.do` | Co-occurrence shift test, bursty trains, train ordering | `temp/et_events.dta`, `temp/et_vac_days.dta` | `temp/cc_*.dta`, `output/data/cc_trains.csv` |
| `06_nonstate_hotspot.do` | Non-state deaths by hotspot status, window x hotspot tests | `temp/et_stacked.dta` | Tables A5, A6 |
| `07_state_vs_nonstate.do` | Formal non-state vs state test, absolute and relative scales | `temp/et_stacked.dta` | Table A7 |

There is no `02_*.do`. Run 01 (after 00), then 03, 04, 05, 06 and 07 in that
order: 04 needs a file from 03, and 05 to 07 need files from 04.

## Before running elsewhere

Each script sets its root path to `C:/Users/paulo/ConferenceProject`. Change
`CONF_ROOT` (or `PROJECT_ROOT` in 01) to your own copy of the project folder.
The input data (ACLED-derived panel and event files) are not in this repository.

Packages: `ftools`, `reghdfe`, `ppmlhdfe`, `estout`, `rangestat`, `rangejoin`.
Most scripts install a missing package from SSC.

## Provenance

SHA-256 of each file as committed (LF line endings), checked against the laptop
copies on 9 December 2026:

| File | Lines | SHA-256 |
| --- | --- | --- |
| 00_programs.do | 209 | `4c43be365856609c59b4ccb11c063bfd228305a988ec59f3e750a8728f7d4196` |
| 01_analysis.do | 885 | `74eb3d80e46cf5044f49808cf9d22f3d71799a4721a170d0ea4d97fcfc6af9e4` |
| 03_civilian_followup.do | 563 | `7c937d94a877d87815e282dfb5bc9d40a1f5f56041514f9672039e838d3ad51e` |
| 04_event_time.do | 524 | `89d01d7b1f25c56fd8c770775b91b31707394deb1b8ae3e2e73aceecf441d8d7` |
| 05_coclustering.do | 496 | `3e6b2b3cba2f79d8a23081f4f8c49f411662974dd1a51c1bc4620fa6e0229459` |
| 06_nonstate_hotspot.do | 377 | `d724e3b0993d5654e3ce7a435272ca7eb0594ac6113e82850a501da31e52f8c4` |
| 07_state_vs_nonstate.do | 333 | `87bbb06e61b74ecca61761795a6079ca9d9a64f7cca380a9d32f0d38b7f1e343` |

The earlier December 2025 monthly pipeline (`extended_analysis_fixed.do`)
lives on branch `claude/debug-stata-do-file-011Jr7fzuMKV5sozhCL51ToN` and is
superseded by these scripts.
