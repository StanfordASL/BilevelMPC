/* MATLAB MEX gateway for a dimension-independent ellipsoid feasibility search.
   Rebuild using build_rowmajor_ellipsoid_mex.m, no MATLAB Coder required.
   Search returns a candidate only. The MATLAB audit performs independent
   full physical feasibility and objective certification before acceptance. */
#include "mex.h"
#include "bmpc_guarded_ellipsoid_rowmajor_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _WIN32
#include <windows.h>
#endif

/* Native timing around bmpc_solve_ellipsoid only.
   Windows: wall time via QueryPerformanceCounter.
   Others: portable process CPU time (NOT wall time). */
static double native_now_ms(void)
{
#ifdef _WIN32
    LARGE_INTEGER freq, tick;
    if(QueryPerformanceFrequency(&freq) && QueryPerformanceCounter(&tick))
        return 1000.0*(double)tick.QuadPart/(double)freq.QuadPart;
#endif
    return 1000.0*(double)clock()/(double)CLOCKS_PER_SEC;
}


static const mxArray *field(const mxArray *s,mwIndex index,const char *key)
{
    const mxArray *v=mxGetField(s,index,key);
    if(!v)mexErrMsgIdAndTxt("BMPC:Ellipsoid:MissingField","Missing mpQP piece field %s.",key);
    return v;
}

static void check_real_double(const mxArray *a,const char *name)
{
    if(!a||!mxIsDouble(a)||mxIsComplex(a)||mxIsSparse(a))
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Type","%s must be full real double.",name);
}

static const double *matrix(const mxArray *a,const char *name,mwSize rows,mwSize cols)
{
    check_real_double(a,name);
    if(mxGetM(a)!=rows||mxGetN(a)!=cols)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Shape","%s shape mismatch.",name);
    return mxGetDoubles(a);
}

static const double *vector(const mxArray *a,const char *name,mwSize len)
{
    check_real_double(a,name);
    if(mxGetNumberOfElements(a)!=len)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Shape","%s length mismatch.",name);
    return mxGetDoubles(a);
}

static double scalar(const mxArray *a,const char *name)
{
    double v;
    check_real_double(a,name);
    if(mxGetNumberOfElements(a)!=1)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Shape","%s must be scalar.",name);
    v=mxGetScalar(a);
    if(!isfinite(v))
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Finite","%s must be finite.",name);
    return v;
}

void mexFunction(int nlhs,mxArray **plhs,int nrhs,const mxArray **prhs)
{
    bmpc_problem q;
    bmpc_result r;
    bmpc_piece *pieces;
    const mxArray *pp,*thisPiece;
    mwSize n,m,ny,np,k,mr;
    double *stat,*center,*hist=NULL;
    double native_t0,native_ms;
    int saveHistory;
    if(nrhs!=17 || nlhs<2 || nlhs>3)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Usage", 
            "[center,stats,history] = bmpc_guarded_ellipsoid_rowmajor_mex(A,rhs,rowNorm,F,y0,pieces,P0,xi0,Q0,cap,capTol,linearTol,mapTol,maxIter,saveHistory,deepCut,pairIndex)");
    memset(&q,0,sizeof(q));
    check_real_double(prhs[0],"A");
    m=mxGetM(prhs[0]);n=mxGetN(prhs[0]);
    check_real_double(prhs[3],"F");
    ny=mxGetM(prhs[3]);
    if(n<1||ny<1||mxGetN(prhs[3])!=n||m<1)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Dimension","Expected positive search/state dimensions and compatible constraint matrices.");
    q.n=n;q.m=m;q.ny=ny;
    q.A=matrix(prhs[0],"A",m,n);
    q.pairIndex=vector(prhs[16],"pairIndex",m);
    q.rhs=vector(prhs[1],"rhs",m);
    q.rowNorm=vector(prhs[2],"rowNorm",m);
    q.F=matrix(prhs[3],"F",ny,n);
    q.y0=vector(prhs[4],"y0",ny);
    pp=prhs[5];
    if(mxIsStruct(pp))np=mxGetNumberOfElements(pp);
    else if(mxIsCell(pp))np=mxGetNumberOfElements(pp);
    else mexErrMsgIdAndTxt("BMPC:Ellipsoid:Pieces","pieces must be a struct array or cell array of structs.");
    if(np<1||np>10000)mexErrMsgIdAndTxt("BMPC:Ellipsoid:Pieces","Number of pieces is invalid.");
    pieces=(bmpc_piece*)mxCalloc(np,sizeof(bmpc_piece));
    for(k=0;k<np;k++){
        mwIndex ix=k;
        if(mxIsCell(pp)){
            thisPiece=mxGetCell(pp,k);ix=0;
        }else thisPiece=pp;
        if(!thisPiece||!mxIsStruct(thisPiece)||mxGetNumberOfElements(thisPiece)<=ix)
            mexErrMsgIdAndTxt("BMPC:Ellipsoid:Pieces","Each piece must be a struct.");
        const mxArray *ar=field(thisPiece,ix,"Aregion");
        check_real_double(ar,"piece.Aregion");
        mr=mxGetM(ar);
        if(mr<1 || mxGetN(ar)!=ny)
            mexErrMsgIdAndTxt("BMPC:Ellipsoid:Pieces","Aregion must match the next-state dimension and have at least one row.");
        pieces[k].nr=mr;
        pieces[k].Aregion=matrix(ar,"piece.Aregion",mr,ny);
        pieces[k].bregion=vector(field(thisPiece,ix,"bregion"),"piece.bregion",mr);
        pieces[k].Qvalue=matrix(field(thisPiece,ix,"Qvalue"),"piece.Qvalue",ny,ny);
        pieces[k].pvalue=vector(field(thisPiece,ix,"pvalue"),"piece.pvalue",ny);
        pieces[k].cvalue=scalar(field(thisPiece,ix,"cvalue"),"piece.cvalue");
    }
    q.np=np;q.pieces=pieces;
    q.P0=matrix(prhs[6],"P0",ny,ny);
    q.xi0=vector(prhs[7],"xi0",n);
    q.Q0=matrix(prhs[8],"Q0",n,n);
    q.cap=scalar(prhs[9],"cap");
    q.capTol=scalar(prhs[10],"capTol");
    q.linTol=scalar(prhs[11],"linearTol");
    q.mapTol=scalar(prhs[12],"mapTol");
    {double t=scalar(prhs[13],"maxIter");
     if(t<1||t>10000000||floor(t)!=t)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:MaxIter","maxIter must be integer in [1,1e7].");
     q.maxIter=(size_t)t;}
    {double t=scalar(prhs[14],"saveHistory");
     if(t!=0.0&&t!=1.0)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:History","saveHistory must be 0 or 1.");
     saveHistory=(int)t;}
    q.saveHistory=saveHistory;
    {double t=scalar(prhs[15],"deepCut");
     if(t!=0.0&&t!=1.0)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:DeepCut","deepCut must be 0 or 1.");
     q.deepCut=(int)t;}
    if(!isfinite(q.cap)||q.capTol<0||q.linTol<=0||q.mapTol<0)
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Tol","Invalid cap/tolerance.");
    for(k=0;k<m;k++){
        double z=q.pairIndex[k];
        if(!isfinite(z)||z<0.0||z>=((double)k+1.0)||floor(z)!=z)
            mexErrMsgIdAndTxt("BMPC:Ellipsoid:Pair", "Pair references must be earlier rows (or zero).");
        if(z>0.0){
            size_t row=(size_t)z-1, col;
            if(q.pairIndex[row]!=0.0)
                mexErrMsgIdAndTxt("BMPC:Ellipsoid:Pair", "Pair references must address a representative row.");
            for(col=0;col<n;col++)
                if(q.A[k+m*col]!=-q.A[row+m*col])
                    mexErrMsgIdAndTxt("BMPC:Ellipsoid:Pair", "Paired constraint normals must be exact opposites.");
        }
        if(!isfinite(q.rhs[k])||!isfinite(q.rowNorm[k])||q.rowNorm[k]<1)
            mexErrMsgIdAndTxt("BMPC:Ellipsoid:Upper","Invalid rhs/rowNorm.");
    }
    for(k=0;k<n;k++){
        if(!isfinite(q.xi0[k])||!isfinite(q.Q0[k+n*k])||q.Q0[k+n*k]<=0)
            mexErrMsgIdAndTxt("BMPC:Ellipsoid:Init","Invalid initial ellipsoid.");
    }
    for(k=0;k<n*n;k++) if(!isfinite(q.Q0[k]))
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Init","Nonfinite initial Q0.");
    plhs[0]=mxCreateDoubleMatrix(n,1,mxREAL);
    center=mxGetDoubles(plhs[0]);
    if(nlhs>2 && saveHistory){
        plhs[2]=mxCreateDoubleMatrix(q.maxIter,7,mxREAL);
        hist=mxGetDoubles(plhs[2]);
    }else if(nlhs>2){
        plhs[2]=mxCreateDoubleMatrix(0,7,mxREAL);
    }
    native_t0=native_now_ms();
    if(bmpc_solve_ellipsoid_rowmajor(&q,center,hist,&r)==BMPC_INVALID_INPUT){
        mxFree(pieces);
        mexErrMsgIdAndTxt("BMPC:Ellipsoid:Core","Native kernel failed allocation or input validation.");
    }
    native_ms=native_now_ms()-native_t0;
    plhs[1]=mxCreateDoubleMatrix(1,13,mxREAL);
    stat=mxGetDoubles(plhs[1]);
    stat[0]=r.code;stat[1]=(double)r.iterations;
    stat[2]=(double)r.upperCuts;stat[3]=(double)r.valueCuts;
    stat[4]=(double)r.baseCuts;stat[5]=(double)r.uncoveredQueries;
    stat[6]=(double)r.oracleCalls;stat[7]=(double)r.piece;
    stat[8]=r.value;stat[9]=native_ms;
    stat[10]=(double)r.deepCuts;stat[11]=r.maxDepth;stat[12]=r.meanDepth;
    mxFree(pieces);
}
