/**************************************************************/
// arguments
// coefs: NT x NF vector of coefficients of the polynomial
//		  NT is # terms
//		  NF is # functions
// points: D x NP matrix of points at which the polynomial is to be evaluated
//         Note: must lie in the [-1,1] interval
//		   NP is # points
//		   D is # dimensions
// powers: D x NT matrix of powers
// maxpowers: D x 1 vector specifying the largest power for each dimension
//			  Note: each entry must be <= than PMAX
//
// output
// plhs[0]: NF x NP matrix of function values
// plhs[1]: NT x NP matrix of polynomial terms (without coefficients)
/**************************************************************/

#include "mex.h"
#include "matrix.h"
#include <string.h>
#include <math.h>

#define PMAX 20

int D, NT, NP, NF;

double *coefs, *points, *powers, *maxpow;

int deriv;


/* Prototypes */
// init variables
void processArgs(mxArray *plhs[], const mxArray *prhs[]);
// function that computes chebychev monomials at x from degree 0 to deg
// and stores output in array *v
void monocheby(int deg, double x, double *v);
// derivative up to degree deg
void monocheby_deriv(int deg, double x, double *v);


// main function
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
	mxArray *powmat_m;
	double *powmat_base, *powmat, *pi, *tpvec, *fcoefs;
	double *vret_c, *terms;	

	double vi,tt;

	int i,t,d,f, index;

	/* Check for proper number of arguments. */
    if (nrhs != 5)
		mexErrMsgTxt("Arguments (coefs,points,powers,maxpowers,deriv) required"); 

	// process inputs, allocate output
	processArgs(plhs,prhs);
	vret_c=mxGetPr(plhs[0]);
	terms=mxGetPr(plhs[1]);

	// allocate matrix for powers
	powmat_m=mxCreateDoubleMatrix(PMAX,D,mxREAL);
	powmat_base=mxGetPr(powmat_m);


	// loop over points
	for (i=0; i<NP; i++) {
		// point vector
		pi=points+i*D;

		// first compute all monomials at this point
		powmat=powmat_base;
		for (d=0; d<D; d++) {
			if (d==deriv) {
				monocheby_deriv(maxpow[d],pi[d],powmat);
			} else {
				monocheby(maxpow[d],pi[d],powmat);
			}
			powmat+=PMAX;
		}

		// then compute terms of polynomial (without coefficients, same for all functions)
		for (t=0; t<NT; t++) {
			// vector of powers for this term
			tpvec=powers+t*D;

			// product of powers
			tt=1;
			powmat=powmat_base;
			for (d=0; d<D; d++) {
				index=(int)tpvec[d];
				tt*= powmat[index];
				powmat+=PMAX;
			}

			terms[t]=tt;
		}

		// loop over functions
		for (f=0; f<NF; f++) {
			// pointer to coefficient vector for this function
			fcoefs=coefs+f*NT;

			vi=0;
			// loop over terms to sum up
			for (t=0; t<NT; t++) {
				vi+= fcoefs[t]*terms[t];
			}

			// record result
			vret_c[f+i*NF]=vi;
		}

		// shift terms pointer to next point
		terms+=NT;

	}

	mxDestroyArray(powmat_m);
}




void processArgs(mxArray *plhs[], const mxArray *prhs[]) {

	mwSize *ntmp;
	mxArray *coefs_m, *points_m, *powers_m, *maxpow_m, *deriv_m;

	//mexPrintf("\nReading inputs...");
	// read arguments into global vars
	// coeficient vector (NT x NF)
	coefs_m = prhs[0];
	ntmp = mxGetDimensions(coefs_m);
	// number of terms
	NT = ntmp[0];
	// number of functions
	NF = ntmp[1];
	// point matrix (NP x D)
	points_m = prhs[1];
	ntmp = mxGetDimensions(points_m);
	// number of dimensions
	D= ntmp[0];
	// number of points
	NP = ntmp[1];
	// matrix of powers (NT x D)
	powers_m = prhs[2];
	// vector of max. powers
	maxpow_m = prhs[3];
	// derivative in one of the dimensions?
	deriv_m = prhs[4];
	if (!mxIsEmpty(deriv_m)) {
		deriv = (int)mxGetScalar(deriv_m);
	} else {
		deriv = -1;
	}

	// assign to global vars
	coefs=mxGetPr(coefs_m);
	points=mxGetPr(points_m);
	powers=mxGetPr(powers_m);
	maxpow=mxGetPr(maxpow_m);


	// allocate return matrices
	// first output: matrix of function values
	plhs[0] = mxCreateDoubleMatrix(NF,NP,mxREAL);
	// second output: matrix of terms (without coefficients, same for all functions)
	plhs[1] = mxCreateDoubleMatrix(NT,NP,mxREAL);

}


void monocheby(int deg, double x, double *v) {

	double t1, t2, t3;
	int i;

	t1=1;
	v[0]=t1;
	if (deg==0) return;

	t2=x;
	v[1]=t2;

	for (i=2; i<=deg; i++) {
		t3= 2*x*t2-t1;
		v[i]=t3;
		t1=t2;
		t2=t3;
	}
}



void monocheby_deriv(int deg, double x, double *v) {

	double t1, t2, t3;
	int i;

	switch (deg) {
		case 2: v[2]=4*x;
		case 1: v[1]=1;
		case 0: v[0]=0; 
				return;
	}

	v[0]=0;
	v[1]=1;
	v[2]=4*x;
	t1=1;
	t2=2*x;  // only difference to reg.polyn.
	
	for (i=3; i<=deg; i++) {
		t3= 2*x*t2-t1;
		v[i]=i*t3;
		t1=t2;
		t2=t3;
	}	
}
