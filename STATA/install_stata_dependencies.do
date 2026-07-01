*! install_stata_dependencies.do
*! Fetch the third-party Stata packages the quaidstools toolkit relies on, from
*! their official channels and under their own licenses. These packages are NOT
*! redistributed in this repository (see STATA/README.md and .gitignore).
*!
*! Usage:  . do "STATA/install_stata_dependencies.do"
*!
*! Requires a working internet connection. Existing installs are replaced.

version 15.1
set more off

di as txt "{hline 70}"
di as txt "Installing quaidstools dependencies from official channels..."
di as txt "{hline 70}"

*--------------------------------------------------------------------
* 1. Poi's QUAIDS backend  (Stata Journal st0268 + update up0041)
*    © StataCorp LLC / Brian P. Poi. Provides: quaids, quaids_p,
*    quaids_estat, nlsurquaids, nlsur__quaids, lquaids.mlib.
*--------------------------------------------------------------------
capture net install st0268, from("http://www.stata-journal.com/software/sj12-3") replace
capture net install up0041, from("http://www.stata-journal.com/software/sj13-3") replace

*--------------------------------------------------------------------
* 2. Censored QUAIDS  (Caro, Salgado, Melo & Molina)
*    Provides: quaidsce and its postestimation. If not found on SSC,
*    install from the authors' distribution.
*--------------------------------------------------------------------
capture ssc install quaidsce, replace

*--------------------------------------------------------------------
* 3. Dialog wrappers  (Araar, Olivieri & Rodriguez-Castelan)
*    Provides: wquaids and its dialogs.
*--------------------------------------------------------------------
capture ssc install wquaids, replace

*--------------------------------------------------------------------
* 4. Tauchmann (2010) correction dependencies (quaidstools_tauch only)
*    pcorr is an official Stata command and needs no installation.
*--------------------------------------------------------------------
capture ssc install cmp, replace        // David Roodman (multivariate probit)
capture ssc install mdraws, replace     // Cappellari & Jenkins (GHK draws; provides egen mvnp)
capture ssc install mvnp, replace       // in case egen mvnp ships separately
capture ssc install matdelrc, replace   // dm79 (delete matrix row/col)

*--------------------------------------------------------------------
* Verify
*--------------------------------------------------------------------
di as txt "{hline 70}"
di as txt "Verification:"
foreach c in quaids quaids_p quaids_estat nlsurquaids quaidsce wquaids cmp mdraws matdelrc pcorr {
    capture which `c'
    if _rc  di as error  "  `c' : NOT found  (install manually / check channel)"
    else    di as result "  `c' : ok"
}
di as txt "{hline 70}"
di as txt "Done. If any package is missing, see STATA/README.md for its source."
