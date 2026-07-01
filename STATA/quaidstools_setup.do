*! quaidstools_setup.do
*! Put the vendored Stata QUAIDS toolkit on the adopath for the current session.
*!
*! Usage:
*!   . do "path/to/STATA/quaidstools_setup.do"                 // if cwd is STATA/
*!   . do "path/to/STATA/quaidstools_setup.do" "path/to/STATA" // pass the STATA root explicitly
*!
*! After running, the commands quaidstools, quaids, quaidsce (and their
*! postestimation) are callable, and the Mata libraries are indexed.

args root
if `"`root'"' == "" local root `"`c(pwd)'"'

* Add the toolkit directories to the front of the adopath.
adopath ++ `"`root'/ado"'
adopath ++ `"`root'/help"'
adopath ++ `"`root'/dlg"'

* Make the compiled Mata libraries (lquaids.mlib, lquaidsce.mlib) discoverable.
adopath ++ `"`root'/mata"'
mata: mata mlib index

* Optional dependency check for the Tauchmann correction (quaidstools_tauch).
foreach pkg in cmp mdraws mvnp matdelrc pcorr {
    capture which `pkg'
    if _rc di as error "note: dependency '`pkg'' not found (needed only for quaidstools_tauch); install via -ssc install `pkg'-"
}

di as result "quaidstools toolkit loaded from `root'"
