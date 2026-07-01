*! quaidstools_tauch : Tauchmann (2010) censored-share correction for quaidstools
*! Dependencies: cmp, mdraws, mvnp, matdelrc, pcorr
capture program drop quaidstools_tauch
program quaidstools_tauch, rclass
	version 15.1
	syntax [varlist] [if] , LNP(varlist) LNEXP(varlist) TAUDEMO(varlist) ///
	                        DRAWS(real) SEED(real) WEIGHT(varlist) RESDIR(string) UID(varlist) ///
							[TAUALPHA_0(real 0.80) BOOT(real 0)]
	/*
	loc varlist shr1 shr2 shr3 shr4 shr5 shr6 shr7 shr8 shr9
	loc lnpr lnPrice1 lnPrice2 lnPrice3 lnPrice4 lnPrice5 lnPrice6 lnPrice7 lnPrice8 lnPrice9
	loc lnexp lnexp
	loc demo Demo7 Demo8 Demo9 Demo10 Demo11 Demo12 Demo13
	loc draws 100
	loc seed 1523
	loc weight Ppoweight
	*/

	tempvar PHI
	sca mv_draws = int(sqrt(`draws')) 
	loc ngood : word count `varlist'
	loc ndemo : word count `taudemo'
	loc zlist `lnexp' `lnp' `taudemo'
	
	loc List_ij
	qui forvalue i=1/`=`ngood''{
		tempvar dx`i'
		loc w`i' : word `i' of `varlist'
		gen `dx`i'' = `w`i'' > 0
		sum `dx`i'' [aw = `weight']
		if `=r(mean)' < `taualpha_0' loc List_ij `List_ij' `w`i''
	}
	
	* sum `List_ij'
	
	loc ngood : word count `List_ij'
	qui forvalue i=1/`=`ngood''{
		tempvar d`i' k`i' v_hat`i' phi`i' PHI_`i'
		loc dx`i' : word `i' of `List_ij'
		gen `d`i'' = `dx`i'' > 0
		gen `k`i''  = 2*`d`i''  - 1
	}
	
	di as error "Estimating multivariate probit regression using simulated maximum likelihood"
	loc MVPRPBIT //Initialize mvprobit	
	loc ind 
	loc PredProb 
	qui forvalues i = 1/`=`ngood'' {
		loc MVPRPBIT `MVPRPBIT' (`d`i'' = `zlist') //update mvprobit
		loc ind `ind' $cmp_probit
		loc PredProb `PredProb' predict(equation(`d`i'') pr)
	}
	cmp `MVPRPBIT' [pw = `weight'], ind(`ind') robust ghkd(`=mv_draws') difficult qui
	qui est save "`resdir'/Mvprobit",replace
	est store Mvprobit
	predict z_pi*, xb
    margins , dydx(*) `PredProb' post // marginal probability of a positive outcome
	qui est save "`resdir'/Mvprobit_dydx",replace
	est restore Mvprobit
	margins , `PredProb' post // marginal probability of a positive outcome
	qui est save "`resdir'/Mvprobit_prob",replace

	est restore Mvprobit
	mat ATRHO = I(`=`ngood'')
	mat SIGMA = I(`=`ngood'')
	forvalues i = 1/`=`ngood'' {
		gen `v_hat`i''  = `d`i''  - z_pi`i'  
		forvalues j = 1/`=`ngood'' {
			if `i' > `j'{
				mat SIGMA[`j', `i'] = (exp(2*_b["atanhrho_`j'`i':_cons"])-1)/(exp(2*_b["atanhrho_`j'`i':_cons"])+1)
				mat ATRHO[`j', `i'] = _b["atanhrho_`j'`i':_cons"]
				mat SIGMA[`i', `j'] = SIGMA[`j', `i']
				mat ATRHO[`i', `j'] = ATRHO[`j', `i']
			}
		}
	}
	mat li ATRHO,noblank nohalf format(%9.3f)
	mat li SIGMA,noblank nohalf format(%9.3f)
	
	di as error "Construct R, Rtilde, and C matrices"
	forvalues j = 1/`=`ngood'' {
		mat R`j' = I(`=`ngood'')                     // Initialize partial conditional correlation matrix
		forvalues i = 1/`=`ngood'' {
			forvalues k = 1/`=`ngood'' {
				cap{
					pcorr `v_hat`i'' `v_hat`k'' `v_hat`j'' [aw = `weight']
					mat PARTIAL = r(p_corr)
					mat R`j'[`i',`k'] = PARTIAL[1,1] 	// cor(i,k|j)
				}
			}
		}
		matdelrc R`j', row(`j') col(`j')
		mat Rtilde`j' = R`j'
		mat C`j' = cholesky(Rtilde`j') 
		gen `phi`j'' = normalden(z_pi`j')
	}
	mat CS = cholesky(SIGMA)  
				
	mat li R1,noblank nohalf format(%9.3f)
	mat li Rtilde1,noblank nohalf format(%9.3f)
	mat li C1,noblank nohalf format(%9.3f)

	di as error "Construct the The Aj's"  
	forvalues j = 1/`=`ngood'' {
		forvalues l = 1/`=`ngood'' {
			if `j' != `l' gen Aj`j'_`l' = `k`l''*(z_pi`l' - SIGMA[`l', `j']*z_pi`j')/((1 - SIGMA[`l', `j']^2))^(1/2)
		}
	}
	
	di as error "Construct the The PHI_j's"
	forvalues j = 1/`=`ngood'' {
		loc A`j'_vector 
		forvalues l = 1/`=`ngood''{
			if `j' != `l' loc A`j'_vector `A`j'_vector' Aj`j'_`l'
		}
		mdraws, neq(`=`ngood'-1') dr(`draws') prefix(Pre) random seed(`seed')
		egen `PHI_`j'' = mvnp(`A`j'_vector'), dr(`draws') chol(C`j') prefix(Pre) adoonly
		drop Pre*
	}

	loc z_pi_List 
	forvalues i = 1/`=`ngood'' {
		loc z_pi_List `z_pi_List' z_pi`i'
	}
	
	di as error "Construct the The PHI"
	mdraws, neq(`=`ngood'') dr(`draws') prefix(Pre) random seed(`seed')
	egen `PHI' = mvnp(z_pi*), dr(`draws') chol(CS) prefix(Pre) adoonly
	drop Pre*

	forvalues i = 1/`=`ngood'' {
		loc dx`i' : word `i' of `List_ij'
		gen Tauch_`dx`i'' = `k`i''*`phi`i''*`PHI_`i''/`PHI'
	}
	preserve
	keep `uid' Tauch_*
	saveold "`resdir'/Tauch_vars",replace ver(12)
	restore
    
	drop z_pi* Aj*

end
