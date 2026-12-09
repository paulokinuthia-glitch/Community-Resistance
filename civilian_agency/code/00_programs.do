/*==============================================================================
Project:   Civilian Protection (Macharia) - November 2026 pipeline
Script:    code/00_programs.do
Purpose:   Helper programs that write Word-readable RTF tables in the layout of
           tables/table2_h4a_results.rtf (Times New Roman 12, rules above and
           below the header and the stats block, superscript stars, standard
           errors in parentheses, "(.)" for omitted terms).
Programs:  pd_pfmt      format a p-value as text
           pd_regtable  regression table from stored estimates (wraps esttab,
                        which already ran in this project, see isq_revision.log)
           pd_texttable text table written as RTF (descriptives, tests, Granger)
Needs:     estout (esttab). Installed on this machine.
==============================================================================*/

capture which esttab
if _rc != 0 {
    ssc install estout, replace
}

* --- p-value formatter ---
capture program drop pd_pfmt
program define pd_pfmt, rclass
    args p
    if missing(`p') {
        return local str ""
    }
    else if `p' < 0.001 {
        return local str "<0.001"
    }
    else {
        return local str = string(`p', "%5.3f")
    }
end

* --- regression table via esttab ---
* models()   : names of stored estimates, one per column
* terms()    : coefficient names as esttab knows them, quoted list
* labels()   : display labels, same order as terms(), quoted list
* mtitles()  : column titles, quoted list (the "(j)" prefix is added here)
* dec()      : decimals for coefficients and SEs (default 4)
* keep()     : optional override for esttab keep()/order() (e.g. wildcards)
* stats()    : e() scalars shown below the coefficients (e.g. N r2 r2_a)
* stlabels() : labels for stats(), quoted list
* stfmt()    : esttab formats for stats(), e.g. 0 4 4
capture program drop pd_regtable
program define pd_regtable
    syntax , FILE(string) MODels(string) TERMs(string asis) LABels(string asis) ///
        MTitles(string asis) TItle(string) ///
        [DEC(integer 4) KEEP(string) STats(string) STLabels(string asis) STFmt(string) NOTEs(string asis)]

    local nterm = 0
    tokenize `"`terms'"'
    while `"`1'"' != "" {
        local ++nterm
        local term`nterm' `"`1'"'
        macro shift
    }
    local nlab = 0
    tokenize `"`labels'"'
    while `"`1'"' != "" {
        local ++nlab
        local lab`nlab' `"`1'"'
        macro shift
    }
    local nmt = 0
    tokenize `"`mtitles'"'
    while `"`1'"' != "" {
        local ++nmt
        local mt`nmt' `"`1'"'
        macro shift
    }

    local nmod : word count `models'
    if `nlab' != `nterm' {
        display as error "pd_regtable: labels() and terms() differ in length"
        exit 198
    }
    if `nmt' != `nmod' {
        display as error "pd_regtable: mtitles() and models() differ in length"
        exit 198
    }

    local keeplist ""
    local varlabs ""
    forvalues i = 1/`nterm' {
        local keeplist `keeplist' `term`i''
        local varlabs `"`varlabs' `term`i'' "`lab`i''""'
    }
    if `"`keep'"' != "" {
        local keeplist `keep'
    }

    local mtall ""
    forvalues j = 1/`nmt' {
        local mtall `"`mtall' "(`j') `mt`j''""'
    }

    local statopt ""
    if "`stats'" != "" {
        local statopt `"stats(`stats', fmt(`stfmt') labels(`stlabels'))"'
    }
    local noteopt ""
    if `"`notes'"' != "" {
        local noteopt `"addnotes(`notes')"'
    }

    esttab `models' using `"`file'"', rtf replace ///
        b(`dec') se(`dec') star(* 0.1 ** 0.05 *** 0.01) ///
        title(`"`title'"') mtitles(`mtall') ///
        keep(`keeplist') order(`keeplist') varlabels(`varlabs') ///
        `statopt' `noteopt'

    display "  Saved: `file'"
end

* --- text table written as RTF ---
* cells()  : row-major quoted list; use "@" for an empty cell
* widths() : column widths in twips (1440 = 1 inch); default 2800 then 1500
* The first column is left-aligned, the others centred. Rules: above row 1,
* below the header (nheader rows), and under the last row.
capture program drop pd_texttable
program define pd_texttable
    syntax , FILE(string) NCOLs(integer) NHeader(integer) CELLs(string asis) ///
        TItle(string) [WIDTHs(numlist integer >0) NOTEs(string asis) STARs(integer 0)]

    local ncell = 0
    tokenize `"`cells'"'
    while `"`1'"' != "" {
        local ++ncell
        local cell`ncell' `"`1'"'
        macro shift
    }
    if mod(`ncell', `ncols') != 0 {
        display as error "pd_texttable: `ncell' cells do not fill `ncols' columns"
        exit 198
    }
    local nrow = `ncell' / `ncols'
    if `nheader' >= `nrow' {
        display as error "pd_texttable: nheader() must be smaller than the row count"
        exit 198
    }

    * column positions (cumulative widths)
    local pos = 0
    forvalues c = 1/`ncols' {
        if "`widths'" != "" {
            local w : word `c' of `widths'
        }
        else if `c' == 1 {
            local w 2800
        }
        else {
            local w 1500
        }
        local pos = `pos' + `w'
        local cellx`c' = `pos'
    }

    tempname fh
    file open `fh' using `"`file'"', write text replace
    file write `fh' "{\rtf1\ansi\deff0 {\fonttbl\f0\fnil Times New Roman;}" _n
    file write `fh' "\deflang1033\plain\fs24" _n
    file write `fh' `"{\pard\keepn\ql `title'\par}"' _n
    file write `fh' "{" _n

    local k = 0
    forvalues r = 1/`nrow' {
        local defs ""
        local body ""
        forvalues c = 1/`ncols' {
            local ++k
            local txt `"`cell`k''"'
            if `"`txt'"' == "@" {
                local txt ""
            }
            local brd ""
            if `r' == 1 | `r' == `nheader' + 1 {
                local brd "`brd'\clbrdrt\brdrw10\brdrs"
            }
            if `r' == `nrow' {
                local brd "`brd'\clbrdrb\brdrw10\brdrs"
            }
            local defs `"`defs'`brd'\cellx`cellx`c''"'
            if `c' == 1 {
                local al "\ql"
            }
            else {
                local al "\qc"
            }
            local body `"`body'\pard\intbl`al' {`txt'}\cell "'
        }
        file write `fh' `"{\trowd\trgaph108\trleft-108`defs'`body'\row}"' _n
    }

    file write `fh' "{\pard\ql\fs20 Note.\par}" _n
    tokenize `"`notes'"'
    while `"`1'"' != "" {
        file write `fh' `"{\pard\ql\fs20 `1'\par}"' _n
        macro shift
    }
    if `stars' == 1 {
        file write `fh' "{\pard\ql\fs20 {\super *} {\i p} < 0.1, {\super **} {\i p} < 0.05, {\super ***} {\i p} < 0.01\par}" _n
    }
    file write `fh' "}" _n
    file write `fh' "{\pard \par}" _n
    file write `fh' "}" _n
    file close `fh'
    display "  Saved: `file'"
end
