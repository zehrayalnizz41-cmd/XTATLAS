*! Fresh-install acceptance checks. Run from extracted repository root.
*! Clears current data. Installs candidate in the user's Stata package directory.
version 16
set more off
local here "`c(pwd)'"
net describe xtatlas, from("`here'")
net install xtatlas, from("`here'") replace
discard
* Check away from repository root so its local ado cannot mask installation.
cd "`c(tmpdir)'"
capture noisily which xtatlas
local rc=_rc
if `rc' {
    cd "`here'"
    exit `rc'
}
capture noisily do "`here'/examples/xtatlas_synthetic.do"
local rc=_rc
if `rc' {
    cd "`here'"
    exit `rc'
}
capture confirm file "`here'/data/XTATLAS_BOS_PANEL.dta"
if _rc {
    di as text "BOS test not run; put locally constructed panel in data/ first."
}
else {
    capture noisily do "`here'/examples/xtatlas_bos.do" "`here'/data/XTATLAS_BOS_PANEL.dta"
    local rc=_rc
    if `rc' {
        cd "`here'"
        exit `rc'
    }
}
cd "`here'"
di as result "XTATLAS LOCAL CHECKS FINISHED"
