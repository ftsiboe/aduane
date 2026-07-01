*! nlsurquaidstools : nlsur function-evaluator program for quaidstools
capture program drop nlsurquaidstools
program nlsurquaidstools, rclass
	version 15.1
	syntax varlist(min=1 max=100) [if] [in] [aw fw pw iw], at(name) ///
								[LNP(varlist min=2 max=100) ///
								LNEXP(varlist min=1 max=1) ///
								DEMO(varlist) ///
								EXPENDO(varlist) ///
								TAUDEMO(varlist) ///
								WEIGHT(varlist) ///
								ALPHA_0(real 0) ///
								TAUALPHA_0(real 0.80) ///
								RESDIR(passthru) /// 
								PARAMLIST(string) QUA(real 1)]

	loc k : word count `lnp'
	loc ndemo : word count `demo'
	loc nexpendo : word count `expendo'
	loc ntaudemo : word count `taudemo'
	
	* Setting alpha_0 based on (Hovhannisyan and Gould, 2011; Lakkakula et al., 2016)
	qui sum `lnexp' [aw = `weight']
	if `alpha_0' == 0 loc alpha_0 = `=r(min)'*0.90
	
	forvalue i=1/`=`k''{
		loc w`i' : word `i' of `varlist'
		loc lnp`i' : word `i' of `lnp'
		if `ntaudemo' > 0{
			tempvar d`i'
			tempname dx`i'
			loc w`i' : word `i' of `varlist'
			gen `d`i'' = `w`i'' > 0
			qui sum `d`i'' [aw = `weight']
			sca `dx`i'' = `=r(mean)'
			qui  if `dx`i'' >= `taualpha_0' replace `d`i'' = 1
		}
	}
	
	tempvar lnpindex bofp lofp m0z cpz
    forvalue i=1/`=`k''{
		tempname alpha_`i' beta_`i' Exp`i' lambda_`i'
	    forvalue j=1/`=`k''{
			tempname gamma_`i'_`j'
		}
	}
	
	gen double `lnpindex' = `alpha_0'
	gen double `bofp'     = 0
	gen double `lofp'     = 0
	gen double `cpz'      = 1 
	gen double `m0z'      = 1 
	
	sca `alpha_`k'' = 1
	sca `beta_`k'' = 0
	sca `gamma_`k'_`k'' = 0

	forvalue i=1/`=`k'-1'{
		loc pos : list posof "alpha_`i'" in paramlist
	    *di as error "alpha_`i'=`pos'"
		sca `alpha_`i'' = `at'[1,`=`pos'']	
		sca `alpha_`k'' = `alpha_`k'' - `alpha_`i''
	}
	
	forvalue i=1/`=`k'-1'{
	    loc pos : list posof "beta_`i'" in paramlist
		*di as error "beta_`i'=`pos'"
		sca `beta_`i'' = `at'[1,`=`pos'']
		sca `beta_`k'' = `beta_`k'' - `beta_`i''
	}
	
	forvalue i=1/`=`k'-1'{
		sca `gamma_`i'_`k'' = 0
		forvalue j=1/`=`k'-1'{
			if `i'<= `j' {
				loc pos : list posof "gamma_`i'_`j'" in paramlist
				*di as error "gamma_`i'_`j'=`pos'"
				sca `gamma_`i'_`j'' = `at'[1,`=`pos'']
			}
			if `i'> `j' {
				*loc pos : list posof "gamma_`j'_`i'" in paramlist
				*di as error "`pos'"
				*sca `gamma_`i'_`j'' = `at'[1,`=`pos'']
				sca `gamma_`i'_`j'' = `gamma_`j'_`i''
			}
			sca `gamma_`i'_`k'' = `gamma_`i'_`k'' - `gamma_`i'_`j''
			sca `gamma_`k'_`i'' = `gamma_`i'_`k''
		}
		sca `gamma_`k'_`k'' = `gamma_`k'_`k'' - `gamma_`k'_`i''
	}
	
	if `qua' == 1 {
		sca `lambda_`k'' = 0
		forvalue i=1/`=`k'-1'{
			loc pos : list posof "lambda_`i'" in paramlist
			*di as error "lambda_`i'=`pos'"
			sca `lambda_`i'' = `at'[1,`=`pos'']
			sca `lambda_`k'' = `lambda_`k'' - `lambda_`i''	
		}
	}
	
	if `ndemo' > 0{
		forvalue r=1/`=`ndemo''{
		loc z`r' : word `r' of `demo'
		tempname eta_`z`r''_`k'
		sca `eta_`z`r''_`k'' = 0
			forvalue i=1/`=`k'-1'{
				tempname eta_`z`r''_`i'
				loc pos : list posof "eta_`z`r''_`i'" in paramlist
				*di as error "eta_`z`r''_`i'=`pos'"
				sca `eta_`z`r''_`i'' = `at'[1,`=`pos'']	
				sca `eta_`z`r''_`k'' = `eta_`z`r''_`k'' - `eta_`z`r''_`i''
			}
		}
		
	    forvalue r=1/`=`ndemo''{
			loc z`r' : word `r' of `demo'
			tempname rho_`z`r''
			loc pos : list posof "rho_`z`r''" in paramlist
			*di as error "rho_`z`r''=`pos'"
			sca `rho_`z`r''' = `at'[1,`=`pos'']	
		}
	}
    
	if `nexpendo' > 0{
	    tempname endo_x_`k'
		sca `endo_x_`k'' = 0
		forvalue i=1/`=`k'-1'{
		    tempname endo_x_`i'
			loc pos : list posof "endo_x_`i'" in paramlist
			*di as error "endo_x=`pos'"
			sca `endo_x_`i'' = `at'[1,`=`pos'']	
			sca `endo_x_`k'' = `endo_x_`k'' - `endo_x_`i''
		}
	}
    
	if `ntaudemo' > 0{
		
		forvalue r=1/`=`ntaudemo''{
		loc z`r' : word `r' of `taudemo'
		tempname tauch_`z`r''_`k'
		sca `tauch_`z`r''_`k'' = 0
			forvalue i=1/`=`k'-1'{
				tempname tauch_`z`r''_`i'
				loc pos : list posof "tauch_`z`r''_`i'" in paramlist
				*di as error "tauch_`z`r''_`i'=`pos'"
				sca `tauch_`z`r''_`i'' = `at'[1,`=`pos'']	
				sca `tauch_`z`r''_`k'' = `tauch_`z`r''_`k'' - `tauch_`z`r''_`i''
			}
		}
	}
    
	qui {

		* The transcendental logarithm function [ln{⁡a(p)}] 
	    forvalue i=1/`=`k''{
			replace `lnpindex' = `lnpindex' + `alpha_`i''*`lnp`i''
			forvalues j = 1/`=`k''{
				replace `lnpindex' = `lnpindex' + 0.5*`gamma_`i'_`j''*`lnp`i''*`lnp`j''
			}
		}

	   * The Cobb–Douglas price aggregator [b(p)] 
		forvalues i = 1/`=`k''{
			replace `bofp' = `bofp' + `lnp`i''*`beta_`i''
		}
		replace `bofp' = exp(`bofp')
		
		* The λ(p) term 
		if `qua' == 1 {
			forvalue i=1/`=`k''{
				replace `lofp' = `lofp'  + `lambda_`i''*`lnp`i''
			}	

		}
	
		if `ndemo' > 0{
			* Changes in a household expenditure due to changes in z: m0(z)
			forvalue r=1/`=`ndemo''{
				loc z`r' : word `r' of `demo'
				replace `m0z' = `m0z'  + `rho_`z`r'''*`z`r''
			}

			* C expenditure function: c(p,z)
			forvalue i=1/`=`k''{
			  gen double `Exp`i'' = 0 
				forvalue r=1/`=`ndemo''{
					loc z`r' : word `r' of `demo'
					replace `Exp`i'' = `Exp`i'' + `eta_`z`r''_`i''*`z`r''
				}
			  replace `cpz' = `cpz'*(exp(`lnp`i'')^(`Exp`i''))
			}
		}
		
		*noi sum `lnpindex' `bofp' `lofp' `cpz' `m0z' 
		
		if `ndemo' == 0 {
			* Expenditure share equations without demo
			forvalue i=1/`=`k'-1'{
				replace `w`i'' = `alpha_`i'' + `beta_`i''*(`lnexp' - `lnpindex')
				if `qua' == 1 replace `w`i'' = `w`i'' + `lambda_`i''/`bofp'*(`lnexp' - `lnpindex')^2
				forvalues j = 1/`=`k''{
					replace `w`i'' = `w`i'' + `gamma_`i'_`j''*`lnp`j''
				}
			}	
		}
		
		if `ndemo' > 0{
			* Expenditure share equations with demo
			forvalue i=1/`=`k'-1'{
				replace `w`i'' = `alpha_`i'' + (`beta_`i'' + (`Exp`i''))*(`lnexp'-(ln(`m0z')+`lnpindex')) 
				if `qua' == 1 replace `w`i'' = `w`i'' + (`lambda_`i''/(`bofp'*`cpz'))*(((`lnexp'-(ln(`m0z')+`lnpindex')))^2)
					forvalues j = 1/`=`k''{
					replace `w`i'' = `w`i'' + `gamma_`i'_`j''*`lnp`j''
					}	
				} 
			}
		
		* Expenditure endogeneity problem fix by Blundell and Robin (1999)
		if `nexpendo' >  0 {
			forvalue i=1/`=`k'-1'{
				replace `w`i'' = `w`i'' + `endo_x_`i''*`expendo'
			}
		}
		
		* Tauchmann (2010) corection
		if `ntaudemo' > 0 {
			forvalue i=1/`=`k'-1'{
				*replace `w`i'' = `w`i''*`d`i''
				forvalue r=1/`=`ntaudemo''{
					loc z`r' : word `r' of `taudemo'
					replace `w`i'' = `w`i'' + `tauch_`z`r''_`i''*`z`r''
				}
			}
		}
}

end
