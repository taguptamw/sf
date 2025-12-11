* ------------------------------------------------------------------------------
* Quick check of parameter relationships
* ------------------------------------------------------------------------------

// Setting
global main 	"C:\Users\lliu1\Documents\GitHub\MPMS\code\version0\"
global out 		"$main\output\"

global yvars db ph lgd cb ci incshareb f_eta_tilde
global xvars gammab gammai epsl sig_eta theta lambda zeta betab betai nu

* ------------------------------------------------------------------------------

// Load data
import delimited "$main\calib_results.csv", clear

// Plot all vars
	grstyle init
	grstyle set plain, horizontal grid

foreach y in $yvars {
	
	local names 
	
	foreach x in $xvars{
	qui binscatter `y' `x', linetype(none) mcolor(sea) graphregion(color(white)) graphregion(fcolor(white)) aspectratio(1) name(`y'_`x', replace) 
	local names `names' `y'_`x' 
	}
	
	graph combine `names'
	graph export $out\`y'_bivariate.pdf, replace
}

