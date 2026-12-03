/* Physical rollout and quadratic lower-value witness cost.
 * Call: [J,Y]=bmpc_witness_rollout_mex(A,B,Q,R,P,W,y0,N)
 * Inputs are validated real double arrays in MATLAB column-major order.
 * Physical acceptance, KKT and Lyapunov conditions are checked in MATLAB.
 */
#include "mex.h"
#include <math.h>
#include <string.h>
static const double *matrix(const mxArray *a,const char *name){
    if(!mxIsDouble(a)||mxIsComplex(a)||mxIsSparse(a))
       mexErrMsgIdAndTxt("BMPC:MexInput","%s must be full real double",name);
    return mxGetDoubles(a);
}
static double quadratic(const double *Q,const double *x,mwSize n){
    double v=0.0; mwSize i,j;
    for(j=0;j<n;++j){
        double t=0.0;
        for(i=0;i<n;++i)t+=Q[i+n*j]*x[i];
        v+=x[j]*t;
    }
    return 0.5*v;
}
void mexFunction(int nlhs,mxArray **plhs,int nrhs,const mxArray **prhs){
    const double *A,*B,*Q,*R,*P,*W,*y,*nval;
    double *Y,*J; mwSize n,m,N,k,i,j;
    if(nrhs!=8||nlhs!=2)mexErrMsgIdAndTxt("BMPC:MexInput","Expected eight inputs and two outputs");
    A=matrix(prhs[0],"A");B=matrix(prhs[1],"B");Q=matrix(prhs[2],"Q");
    R=matrix(prhs[3],"R");P=matrix(prhs[4],"P");W=matrix(prhs[5],"W");
    y=matrix(prhs[6],"y0");nval=matrix(prhs[7],"N");
    if(mxGetNumberOfElements(prhs[7])!=1||!mxIsFinite(*nval)||*nval<1||floor(*nval)!=*nval)
        mexErrMsgIdAndTxt("BMPC:MexInput","N must be a positive integer");
    N=(mwSize)*nval;n=mxGetM(prhs[0]);m=mxGetN(prhs[1]);
    if(mxGetN(prhs[0])!=n||mxGetM(prhs[1])!=n||
       mxGetM(prhs[2])!=n||mxGetN(prhs[2])!=n||
       mxGetM(prhs[4])!=n||mxGetN(prhs[4])!=n||
       mxGetM(prhs[3])!=m||mxGetN(prhs[3])!=m||
       mxGetNumberOfElements(prhs[5])!=N*m||mxGetNumberOfElements(prhs[6])!=n)
        mexErrMsgIdAndTxt("BMPC:MexDimensions","Inconsistent rollout dimensions");
    plhs[0]=mxCreateDoubleScalar(0.0);J=mxGetDoubles(plhs[0]);
    plhs[1]=mxCreateDoubleMatrix(n,N+1,mxREAL);Y=mxGetDoubles(plhs[1]);
    memcpy(Y,y,n*sizeof(double));
    *J=quadratic(Q,y,n);
    for(k=0;k<N;++k){
        const double *last=Y+n*k,*wk=W+m*k;
        double *next=Y+n*(k+1);
        for(i=0;i<n;++i){
            double v=0.0;
            for(j=0;j<n;++j)v+=A[i+n*j]*last[j];
            for(j=0;j<m;++j)v+=B[i+n*j]*wk[j];
            next[i]=v;
        }
        *J+=quadratic(R,wk,m);
        *J+=quadratic(k==N-1?P:Q,next,n);
    }
}
