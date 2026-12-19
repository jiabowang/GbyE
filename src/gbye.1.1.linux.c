/*
 * GbyE 1.1 Linux CPU single-file build
 * Self-contained source generated from main.c
 */
#define GBYE_LINUX_BUILD 1
#define GBYE_NO_OPENCL 1

//This is a change to the code//
//  main.c
//  GbyE 1.1
//
//  Updata by MG on 11/09/2017.
//  add fast LD_remove function (single thread)
//  renew model selection function
//  Copyright (c) 2017 Jiabo. All rights reserved.
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define UPDATE_DATE "12/15/2026"
#define GBYE_VERSION "1.1"
#define STRING_LEN 1024
#define LONG_STRING_LEN (STRING_LEN*1024)
/* Upper bound on the number of candidate QTNs kept for LD removal in one
 * model-selection step. It prevents integer overflow and infeasible memory /
 * time when the first-iteration p-values are inflated on very large GxE data
 * (e.g. millions of markers below the Bonferroni threshold). Under a correct
 * null, only a handful of markers pass the threshold, so this cap does not
 * affect normal analyses. */
#define MAX_CANDIDATE 1000000
#ifndef GBYE_NO_OPENCL
#define CL_USE_DEPRECATED_OPENCL_1_2_APIS
#ifdef __APPLE__
#include <OpenCL/cl.h>
#else
#include <CL/cl.h>
#endif
#endif

int read_UUID(){
    
    char date_start[10]={"20180125"}, date_end[10]={"20301231"};//time setting by registation
    char PSN[100]={"C02R701VGG7L"};//OS serial NO. setting by registation
    int length_PSN=12;//serial NO. length setting by registation
    
    FILE *stream=NULL;
    int i=0, date1=0, date2=0,date3=0;
    char buf[100]={0},date_test[20]={0};
    stream = popen( "date +%Y%m%d", "r" );
    fread( date_test, sizeof(char), sizeof(date_test), stream);
    date1=atoi(date_start);
    date2=atoi(date_end);
    date3=atoi(date_test);
    if(date3>date2 || date3<date1){
        printf("The license is expired! Please email wangjiaboyifeng@163.com to renew it.\n");
        pclose(stream);
        return 1;
    }
    
    #if defined(GBYE_LINUX_BUILD) || defined(__linux__)
    stream = popen( "sh -c 'cat /etc/machine-id 2>/dev/null || cat /sys/class/dmi/id/product_uuid 2>/dev/null || hostname 2>/dev/null'", "r" );
    #else
    stream = popen( "ioreg -l | awk '/IOPlatformSerialNumber/ { print $4; }'", "r" );
    #endif
    fread( buf, sizeof(char), sizeof(buf), stream);
    for(i=0; i<length_PSN; i++){
        if(PSN[i]!=buf[i+1]){
            //            printf("The current computer hasn't been registed! Please change to the right one or email jiabo.wang@wsu.edu to renew license.\n");
            //            pclose(stream);
            //            return 1;
        }
    }
    pclose(stream);
    printf("The license is valid!\n");
    return 0;
}

unsigned long long int ref_64[64] = {
    0x8000000000000000,
    0x4000000000000000,
    0x2000000000000000,
    0x1000000000000000,
    0x800000000000000,
    0x400000000000000,
    0x200000000000000,
    0x100000000000000,
    0x80000000000000,
    0x40000000000000,
    0x20000000000000,
    0x10000000000000,
    0x8000000000000,
    0x4000000000000,
    0x2000000000000,
    0x1000000000000,
    0x800000000000,
    0x400000000000,
    0x200000000000,
    0x100000000000,
    0x80000000000,
    0x40000000000,
    0x20000000000,
    0x10000000000,
    0x8000000000,
    0x4000000000,
    0x2000000000,
    0x1000000000,
    0x800000000,
    0x400000000,
    0x200000000,
    0x100000000,
    0x80000000,
    0x40000000,
    0x20000000,
    0x10000000,
    0x8000000,
    0x4000000,
    0x2000000,
    0x1000000,
    0x800000,
    0x400000,
    0x200000,
    0x100000,
    0x80000,
    0x40000,
    0x20000,
    0x10000,
    0x8000,
    0x4000,
    0x2000,
    0x1000,
    0x800,
    0x400,
    0x200,
    0x100,
    0x80,
    0x40,
    0x20,
    0x10,
    0x8,0x4,0x2,0x1};

struct hapmap{
    char rs[100];
    char alleles[10];
    int chr;
    long pos;
    char strand[10];
    char assembly[100];
    char center[100];
    char protLSID[100];
    char assayLSID[100];
    char panel[100];
    char QCcode[100];
};
struct vcf{
    int chr;
    long pos;
    char rs[100];
    char ref[2];
    char alt[2];
    char qual[100];
    char filter[100];
    char info[100];
    char format[100];
};

int get_yy(double *y, const int row, double *yy){
    int i;
    for (i = 0; i < row; i++) {
        yy[0] += y[i] * y[i];
    }
    return 0;
}

int get_yw_ww(double *y, const int q0, const int row, double *w, double *yw, double *ww){
    int i, j, k, temp;
    for (i = 0; i < q0; i++) {
        temp = i*row;
        for (j = 0; j < row; j++) {
            yw[i] += y[j] * w[temp + j];
        }
    }
    for (i = 0; i < q0; i++) {
        for (j = 0; j < q0; j++) {
            for (k = 0; k < row; k++) {
                ww[i * q0 + j] += w[i * row + k] * w[j * row + k];
            }
        }
    }
    return 0;
}

int get_wwi(double *p,int n){
    void swap(double *a,double *b);
    int *is,*js,i,j,k;
    double temp,fmax;
    is=(int *)malloc(n*sizeof(int));
    js=(int *)malloc(n*sizeof(int));
    for(k=0;k<n;k++)
    {
        fmax=0.0;
        for(i=k;i<n;i++)
            for(j=k;j<n;j++)
            { temp=fabs(*(p+i*n+j));
                if(temp>fmax)
                { fmax=temp;
                    is[k]=i;js[k]=j;
                }
            }
        if((fmax+1.0)==1.0)
        {  free(is);free(js);
            //            printf("\nno inv");
            return(-1);
        }
        if((i=is[k])!=k)
            for(j=0;j<n;j++)
                swap((p+k*n+j),(p+i*n+j));
        if((j=js[k])!=k)
            for(i=0;i<n;i++)
                swap((p+i*n+k),(p+i*n+j));
        p[k*n+k]=1.0/p[k*n+k];
        for(j=0;j<n;j++)
            if(j!=k)
                p[k*n+j]*=p[k*n+k];
        for(i=0;i<n;i++)
            if(i!=k)
                for(j=0;j<n;j++)
                    if(j!=k)
                        p[i*n+j]=p[i*n+j]-p[i*n+k]*p[k*n+j];
        for(i=0;i<n;i++)
            if(i!=k)
                p[i*n+k]*=-p[k*n+k];
    }
    for(k=n-1;k>=0;k--)
    {
        if((j=js[k])!=k)
            for(i=0;i<n;i++)
                swap((p+j*n+i),(p+k*n+i));
        if((i=is[k])!=k)
            for(j=0;j<n;j++)
                swap((p+j*n+i),(p+j*n+k));
    }
    free(is);
    free(js);
    return 0;
}
void swap(double *a,double *b){
    double c;
    c=*a;
    *a=*b;
    *b=c;
}

int get_xw_xy(int *genotype, double *y, double *w, const int q0, const int row, const int n, double *xw, double *xy){
    int i, j, k;
    for (k = 0; k < n; k++) {
        for (i = 0; i < row; i++) {
            //            if (genotype[k*row +i] != 0)
            xy[k] += (double)genotype[k*row + i] * y[i];
        }
        for (i = 0; i < q0; i++) {
            for (j = 0; j < row; j++) {
                //                if (genotype[k*row +j] != 0)
                xw[k*q0+i] += (double)genotype[k*row + j] * w[i*row + j];
            }
        }
    }
    return 0;
}

int popCount(unsigned long long int i)
{
    i = i - ((i >> 1) & 0x5555555555555555);
    i = (i & 0x3333333333333333) + ((i >> 2) & 0x3333333333333333);
    i = (i + (i >> 4)) & 0x0f0f0f0f0f0f0f0f;
    i = i + (i >> 8);
    i = i + (i >> 16);
    i = i + (i >> 32);
    return (int)i & 0x7f;
}

int get_xw(unsigned long long int *a1, unsigned long long int *a0, unsigned long long int *w1, unsigned long long int *w0, const int n_row, const int q0, int *xw){
    int i=0, j=0, temp=0;
    for (i = 0; i < q0; i++) {
        temp = n_row*i;
        for (j = 0; j < n_row; j++) {
            xw[i] += popCount(a1[j] & w1[temp+j])*4 + popCount((a1[j] ^ w1[temp+j]) & (a0[j] ^ w0[temp+j]))*2 + popCount(a0[j] & w0[temp+j]);
        }
    }
    return 0;
}

int get_sum_x(unsigned long long int *a1, unsigned long long int *a0, const int n_row, double *sum_x){
    int j=0;
    sum_x[0]=0;
    for (j = 0; j < n_row; j++) {
        sum_x[0] += popCount(a1[j])*2 + popCount(a0[j]);
    }
    return 0;
}

int get_xx_fast(unsigned long long int *a1, unsigned long long int *a0, const int n_row, const int m, int *xx){
    /*m is marker number*/
    int i=0, j=0, k=0;
    for(i = 0; i < m; i++){
        k =i*n_row;
        xx[i]=0;
        for (j = 0; j < n_row; j++) {
            xx[i] += popCount(a1[k+j]) * 4 + popCount(a0[k+j]);
        }
    }
    return 0;
}

int get_xx(unsigned long long int *a1, unsigned long long int *a0, const int n_row, const int m, int *xx){
    /*m is marker number*/
    int i, j, k;
    for(i = 0; i < m; i++){
        k =i*n_row;
        for (j = 0; j < n_row; j++) {
            xx[i] += popCount(a1[k+j] & a1[k+j]) * 4 + popCount((a1[k+j] ^ a1[k+j]) & (a0[k+j] ^ a0[k+j])) * 2 + popCount(a0[k+j] & a0[k+j]);
        }
    }
    return 0;
}

int get_min(double *a, int n){
    int min_position = 0, i=0;
    double min=a[0];
    for(i=1;i<n;i++) {
        if(min>a[i]){
            min=a[i];
            min_position = i;
        }
    }
    return min_position;
}

int get_pvalue(int xx, double xy, double *xw, double *yw, double *wwi, double *yy, const int q0, const int row, double *t_value, double *p_value){
    int i, j;
    int q1 = (q0+1)*(q0+1);
    int df = row-q0-1;
    double t, invB22, t2, ve, diag_ixx, se;
    double *B21;
    double *NeginvB22B21;
    double *B21B21;
    double *ixx;
    double *rhs;
    double *beta;
    
    t_value[0] = 0;
    p_value[0] = 1;
    if (df <= 0) {
        return -1;
    }
    
    B21 = (double*)calloc(q0, sizeof(double));
    for (i = 0; i < q0; i++) {
        for (j = 0; j < q0; j++) {
            B21[i] += xw[j] * wwi[i*q0 + j];//notice direction
        }
    }
    for (t = 0, i = 0; i < q0; i++) {
        t += B21[i] * xw[i];
    }
    if (!isfinite((double)xx - t) || fabs((double)xx - t) < 1.0e-12) {
        free(B21);
        return -1;
    }
    invB22 = 1/((double)xx - t);
    NeginvB22B21 = (double*)calloc(q0, sizeof(double));
    for (i = 0; i < q0; i++) {
        NeginvB22B21[i] = (-invB22) * B21[i];
    }
    B21B21 = (double*)calloc(q0*q0, sizeof(double));
    for (i = 0; i < q0; i++) {
        for (j = 0; j < q0; j++) {
            B21B21[i*q0+j] = B21[i]*B21[j]*invB22;
        }
    }
    ixx = (double*)calloc(q1, sizeof(double));
    for (i = 0; i < q0; i++) {
        for (j = 0; j < q0; j++) {
            ixx[i*(q0+1)+j] = wwi[i*q0+j] + B21B21[i*q0+j];
        }
    }
    for (i = 0; i < q0; i++) {
        ixx[(i+1)*q0+i] = NeginvB22B21[i];
    }
    for (i = 0; i < q0; i++) {
        ixx[q0*(q0+1)+i] = NeginvB22B21[i];
    }
    ixx[q1-1] = invB22;
    rhs = (double*)calloc(q0+1, sizeof(double));
    for (i = 0; i < q0; i++) {
        rhs[i] = yw[i];
    }
    rhs[q0] = xy;
    beta = (double*)calloc(q0+1, sizeof(double));
    for (i = 0; i < q0+1; i++) {
        for (j = 0; j < q0+1; j++) {
            beta[i] += ixx[i+j*(q0+1)] * rhs[j];
        }
    }
    for (t2=0, i = 0; i < q0+1; i++) {
        t2 += beta[i]*rhs[i];
    }
    ve = (yy[0] - t2) / df;
    diag_ixx = ixx[q0*(q0+1)+q0];
    if (!isfinite(ve) || ve <= 0 || !isfinite(diag_ixx) || diag_ixx <= 0) {
        free(B21);
        free(NeginvB22B21);
        free(B21B21);
        free(ixx);
        free(rhs);
        free(beta);
        return -1;
    }
    se = sqrt(diag_ixx * ve);
    if (!isfinite(se) || se <= 0) {
        free(B21);
        free(NeginvB22B21);
        free(B21B21);
        free(ixx);
        free(rhs);
        free(beta);
        return -1;
    }
    t_value[0] = beta[q0] / se;
    if (!isfinite(t_value[0])) {
        free(B21);
        free(NeginvB22B21);
        free(B21B21);
        free(ixx);
        free(rhs);
        free(beta);
        t_value[0] = 0;
        return -1;
    }
    
    /* get p_value */
    double a = 0.5*df, b = 0.5, x = df/(df + t_value[0] * t_value[0]);
    double bt;
    double a1 = a, b1 = b, x1 = x;
    int m,m2;
    double aa,c,d,del,h,qab,qam,qap,betacf1,betacf2;
    qab=a1+b1;
    qap=a1+1.0;
    qam=a1-1.0;
    c=1.0;
    d=1.0-qab*x1/qap;
    if (fabs(d) < 1.0e-30)
        d=1.0e-30;
    d=1.0/d;
    h=d;
    for (m=1;m<=100;m++) {
        m2=2*m;
        aa=m*(b1-m)*x1/((qam+m2)*(a1+m2));
        d=1.0+aa*d; // One step (the even one) of the recurrence.
        if (fabs(d) < 1.0e-30) d=1.0e-30;
        c=1.0+aa/c;
        if (fabs(c) < 1.0e-30) c=1.0e-30;
        d=1.0/d;
        h *= d*c;
        aa = -(a1+m)*(qab+m)*x1/((a1+m2)*(qap+m2));
        d=1.0+aa*d; // Next step of the recurrence (the odd one).
        if (fabs(d) < 1.0e-30) d=1.0e-30;
        c=1.0+aa/c;
        if (fabs(c) < 1.0e-30) c=1.0e-30;
        d=1.0/d;
        del=d*c;
        h *= del;
        if (fabs(del-1.0) < 3.0e-7) break; // Are we done?
    }
    betacf1 = h;
    
    double a2 = b, b2 = a, x2 = 1.0-x;
    qab=a2+b2;
    qap=a2+1.0;
    qam=a2-1.0;
    c=1.0;
    d=1.0-qab*x2/qap;
    if (fabs(d) < 1.0e-30)
        d=1.0e-30;
    d=1.0/d;
    h=d;
    for (m=1;m<=100;m++) {
        m2=2*m;
        aa=m*(b2-m)*x2/((qam+m2)*(a2+m2));
        d=1.0+aa*d; // One step (the even one) of the recurrence.
        if (fabs(d) < 1.0e-30) d=1.0e-30;
        c=1.0+aa/c;
        if (fabs(c) < 1.0e-30) c=1.0e-30;
        d=1.0/d;
        h *= d*c;
        aa = -(a2+m)*(qab+m)*x2/((a2+m2)*(qap+m2));
        d=1.0+aa*d; // Next step of the recurrence (the odd one).
        if (fabs(d) < 1.0e-30) d=1.0e-30;
        c=1.0+aa/c;
        if (fabs(c) < 1.0e-30) c=1.0e-30;
        d=1.0/d;
        del=d*c;
        h *= del;
        if (fabs(del-1.0) < 3.0e-7) break; // Are we done?
    }
    betacf2 = h;
    
    double gammln_ab, gammln_a, gammln_b;
    double tmpx,tmpy,tmp,ser;
    static double cof[6]={76.18009172947146,-86.50532032941677,24.01409824083091,-1.231739572450155,0.1208650973866179e-2,-0.5395239384953e-5};
    //int j;
    tmpy=tmpx=a+b;
    tmp=tmpx+5.5;
    tmp -= (tmpx+0.5)*log(tmp);
    ser=1.000000000190015;
    for (j=0;j<=5;j++) ser += cof[j]/++tmpy;
    gammln_ab= -tmp+log(2.5066282746310005*ser/tmpx);
    
    tmpy=tmpx=a;
    tmp=tmpx+5.5;
    tmp -= (tmpx+0.5)*log(tmp);
    ser=1.000000000190015;
    for (j=0;j<=5;j++) ser += cof[j]/++tmpy;
    gammln_a= -tmp+log(2.5066282746310005*ser/tmpx);
    
    tmpy=tmpx=b;
    tmp=tmpx+5.5;
    tmp -= (tmpx+0.5)*log(tmp);
    ser=1.000000000190015;
    for (j=0;j<=5;j++) ser += cof[j]/++tmpy;
    gammln_b= -tmp+log(2.5066282746310005*ser/tmpx);
    
    if (x == 0.0 || x == 1.0)
        bt=0.0;
    else // Factors in front of the continued fraction.
        bt=exp(gammln_ab-gammln_a-gammln_b+a*log(x)+b*log(1.0-x));
    if (x < (a+1.0)/(a+b+2.0)) // Use continued fraction directly.
        p_value[0] = bt*betacf1/a;
    else // Use continued fraction after making the sym
        p_value[0] = 1.0-bt*betacf2/b; // metry transformation
    
    free(B21);
    free(NeginvB22B21);
    free(B21B21);
    free(ixx);
    free(rhs);
    free(beta);
    return 0;
}

int get_pvalue_all(int xx, double xy, double *xw, double *yw, double *wwi, double *yy, const int q0, const int row, double *t_value, double *p_value){
    
    int i=0, j=0;
    int q1 = (q0+1)*(q0+1);
    int df = row-q0-1;
    double t=0, invB22=0, t2=0, ve=0;
    double *B21;
    double *NeginvB22B21;
    double *B21B21;
    double *ixx;
    double *rhs;
    double *beta;
    double *diag_ixx;
    double *se;
    
    for (i = 0; i < (q0+1); i++) {
        t_value[i] = 0;
        p_value[i] = 1;
    }
    if (df <= 0) {
        return -1;
    }
    
    B21 = (double*)calloc(q0, sizeof(double));
    for (i = 0; i < q0; i++) {
        for (j = 0; j < q0; j++) {
            B21[i] += xw[j] * wwi[i*q0 + j];//notice direction
        }
    }
    for (t = 0, i = 0; i < q0; i++) {
        t += B21[i] * xw[i];
    }
    
    if (!isfinite((double)xx - t) || fabs((double)xx - t) < 1.0e-12) {
        free(B21);
        return -1;
    }
    invB22 = 1/((double)xx - t);
    NeginvB22B21 = (double*)calloc(q0, sizeof(double));
    for (i = 0; i < q0; i++) {
        NeginvB22B21[i] = (-invB22) * B21[i];
    }
    B21B21 = (double*)calloc(q0*q0, sizeof(double));
    for (i = 0; i < q0; i++) {
        for (j = 0; j < q0; j++) {
            B21B21[i*q0+j] = B21[i]*B21[j]*invB22;
        }
    }
    
    
    ixx = (double*)calloc(q1, sizeof(double));
    for (i = 0; i < q0; i++) {
        for (j = 0; j < q0; j++) {
            ixx[i*(q0+1)+j] = wwi[i*q0+j] + B21B21[i*q0+j];
        }
    }
    for (i = 0; i < q0; i++) {
        ixx[(i+1)*q0+i] = NeginvB22B21[i];
    }
    for (i = 0; i < q0; i++) {
        ixx[q0*(q0+1)+i] = NeginvB22B21[i];
    }
    ixx[q1-1] = invB22;
    rhs = (double*)calloc(q0+1, sizeof(double));
    for (i = 0; i < q0; i++) {
        rhs[i] = yw[i];
    }
    rhs[q0] = xy;
    beta = (double*)calloc(q0+1, sizeof(double));
    for (i = 0; i < q0+1; i++) {
        for (j = 0; j < q0+1; j++) {
            beta[i] += ixx[i+j*(q0+1)] * rhs[j];
        }
    }
    for (t2=0, i = 0; i < q0+1; i++) {
        t2 += beta[i]*rhs[i];
    }
    ve = (yy[0] - t2) / df;
    if (!isfinite(ve) || ve <= 0) {
        free(B21);
        free(NeginvB22B21);
        free(B21B21);
        free(ixx);
        free(rhs);
        free(beta);
        return -1;
    }
    diag_ixx = (double*)calloc(q0+1, sizeof(double));
    for (i = 1; i < q0+1; i++) {
        diag_ixx[i] = ixx[i*(q0+1)+i];
    }
    se = (double*)calloc(q0+1, sizeof(double));
    for (i = 1; i < q0+1; i++) {
        if (!isfinite(diag_ixx[i]) || diag_ixx[i] <= 0) {
            se[i] = 0;
            continue;
        }
        se[i] = sqrt(diag_ixx[i]*ve);
    }
    
    for (i = 1; i < (q0+1); i++) {
        if (!isfinite(se[i]) || se[i] <= 0) {
            t_value[i] = 0;
            p_value[i] = 1;
            continue;
        }
        t_value[i] = beta[i] / se[i];
        if (!isfinite(t_value[i])) {
            t_value[i] = 0;
            p_value[i] = 1;
        }
    }
    
    /* get p_value */
    for (i = 1; i < (q0+1); i++) {
        double a = 0.5*df, b = 0.5, x = df/(df + t_value[i] * t_value[i]);
        double bt;
        if (!isfinite(x)) {
            p_value[i] = 1;
            continue;
        }
        
        double a1 = a, b1 = b, x1 = x;
        int m,m2;
        double aa,c,d,del,h,qab,qam,qap,betacf1,betacf2;
        qab=a1+b1;
        qap=a1+1.0;
        qam=a1-1.0;
        c=1.0;
        d=1.0-qab*x1/qap;
        if (fabs(d) < 1.0e-30)
            d=1.0e-30;
        d=1.0/d;
        h=d;
        for (m=1;m<=100;m++) {
            m2=2*m;
            aa=m*(b1-m)*x1/((qam+m2)*(a1+m2));
            d=1.0+aa*d; // One step (the even one) of the recurrence.
            if (fabs(d) < 1.0e-30) d=1.0e-30;
            c=1.0+aa/c;
            if (fabs(c) < 1.0e-30) c=1.0e-30;
            d=1.0/d;
            h *= d*c;
            aa = -(a1+m)*(qab+m)*x1/((a1+m2)*(qap+m2));
            d=1.0+aa*d; // Next step of the recurrence (the odd one).
            if (fabs(d) < 1.0e-30) d=1.0e-30;
            c=1.0+aa/c;
            if (fabs(c) < 1.0e-30) c=1.0e-30;
            d=1.0/d;
            del=d*c;
            h *= del;
            if (fabs(del-1.0) < 3.0e-7) break;
        }
        betacf1 = h;
        
        double a2 = b, b2 = a, x2 = 1.0-x;
        qab=a2+b2;
        qap=a2+1.0;
        qam=a2-1.0;
        c=1.0;
        d=1.0-qab*x2/qap;
        if (fabs(d) < 1.0e-30)
            d=1.0e-30;
        d=1.0/d;
        h=d;
        for (m=1;m<=100;m++) {
            m2=2*m;
            aa=m*(b2-m)*x2/((qam+m2)*(a2+m2));
            d=1.0+aa*d; // One step (the even one) of the recurrence.
            if (fabs(d) < 1.0e-30) d=1.0e-30;
            c=1.0+aa/c;
            if (fabs(c) < 1.0e-30) c=1.0e-30;
            d=1.0/d;
            h *= d*c;
            aa = -(a2+m)*(qab+m)*x2/((a2+m2)*(qap+m2));
            d=1.0+aa*d; // Next step of the recurrence (the odd one).
            if (fabs(d) < 1.0e-30) d=1.0e-30;
            c=1.0+aa/c;
            if (fabs(c) < 1.0e-30) c=1.0e-30;
            d=1.0/d;
            del=d*c;
            h *= del;
            if (fabs(del-1.0) < 3.0e-7) break;
        }
        betacf2 = h;
        
        double gammln_ab, gammln_a, gammln_b;
        double tmpx,tmpy,tmp,ser;
        static double cof[6]={76.18009172947146,-86.50532032941677,24.01409824083091,-1.231739572450155,0.1208650973866179e-2,-0.5395239384953e-5};
        //int j;
        tmpy=tmpx=a+b;
        tmp=tmpx+5.5;
        tmp -= (tmpx+0.5)*log(tmp);
        ser=1.000000000190015;
        for (j=0;j<=5;j++) ser += cof[j]/++tmpy;
        gammln_ab= -tmp+log(2.5066282746310005*ser/tmpx);
        
        tmpy=tmpx=a;
        tmp=tmpx+5.5;
        tmp -= (tmpx+0.5)*log(tmp);
        ser=1.000000000190015;
        for (j=0;j<=5;j++) ser += cof[j]/++tmpy;
        gammln_a= -tmp+log(2.5066282746310005*ser/tmpx);
        
        tmpy=tmpx=b;
        tmp=tmpx+5.5;
        tmp -= (tmpx+0.5)*log(tmp);
        ser=1.000000000190015;
        for (j=0;j<=5;j++) ser += cof[j]/++tmpy;
        gammln_b= -tmp+log(2.5066282746310005*ser/tmpx);
        
        
        if (x == 0.0 || x == 1.0)
            bt=0.0;
        else // Factors in front of the continued fraction.
            bt=exp(gammln_ab-gammln_a-gammln_b+a*log(x)+b*log(1.0-x));
        if (x < (a+1.0)/(a+b+2.0)) // Use continued fraction directly.
            p_value[i] = bt*betacf1/a;
        else // Use continued fraction after making the sym
            p_value[i] = 1.0-bt*betacf2/b; // metry transformation
    }
    
    free(B21);
    free(NeginvB22B21);
    free(B21B21);
    free(ixx);
    free(rhs);
    free(beta);
    free(diag_ixx);
    free(se);
    return 0;
}

int bin_specify(double *bin_size, int *gm, int n_marker, int *bin_p) {
    double maxBin = 1e10;
    double distance = 0, start = gm[1]+maxBin;
    int length_bin_p = 0;
    bin_p[0] = 0;
    int i = 2, j = 1;
    
    while (i < n_marker+1) {
        distance = gm[2*i-1]+maxBin*gm[2*i-2] - start;
        
        if(distance >= bin_size[0]*1e6){
            bin_p[j] = i-1;
            start = gm[2*i-1]+maxBin*gm[2*i-2];
            j++;
            
        }
        i++;
    }
    length_bin_p = j;
    
    if (bin_p[length_bin_p-1] != n_marker-1) {
        bin_p[length_bin_p] = n_marker-1;
        length_bin_p = j+1;
    }
    printf("Number of Bin = %d\n",length_bin_p-1);
    return length_bin_p;
}

double pearson(int n, double ax, double ay, int xx, int yy, int xy){
    
    double TINY = 1.0e-20;
    double r=0;
    double syy=0, sxy=0, sxx=0;
    
    sxx = xx-ax*ax/n;
    syy = yy-ay*ay/n;
    sxy = xy-ax*ay/n;
    
    r = sxy/(sqrt(sxx*syy)+TINY);
    return r;
}

int unique(int *array_new, int *array_old, int *array_unique, int array_new_length, int array_old_length) {
    int i=0, j=0, indicator = 0;
    for (i=0; i<array_new_length; i++) {
        for (j=0; j < array_old_length; j++) {
            if(array_new[i]==array_old[j]){
                array_new[i] = -1;
            }
        }
    }
    
    for (i=0; i<array_new_length; i++) {
        if(array_new[i]>0){
            array_unique[indicator] = array_new[i];//renew possible QTN genome-position for recaculate w1 and w0
            indicator++;
        }
    }
    return indicator;
}//use to compare two int array (one dim) and back unique array and length comparing with old one


void quick_sort(double *a, int *b, int i, int j) {
    /*To be sorted area of array a is start from element i and end at j*/
    /*b is position record of array a*/
    int m, n;
    double k, temp;
    int temp1;
    m=i;
    n=j;
    k=a[(i+j)/2]; /*set reference*/
    do {
        while(a[m]<k&&m<j) m++; /* search the element greater than k from left to right*/
        while(a[n]>k&&n>i) n--; /* search the element less than k from right to left*/
        if(m<=n) { /*if so, switch*/
            temp=a[m];
            a[m]=a[n];
            a[n]=temp;
            temp1=b[m];
            b[m]=b[n];
            b[n]=temp1;
            m++;
            n--;
        }
    }while(m<=n);
    if(m<j) quick_sort(a,b,m,j); /*recursion*/
    if(n>i) quick_sort(a,b,i,n);
}

void quick_sort_int(int *a, int i, int j) {
    /*To be sorted area of array a is start from element i and end at j*/
    /*b is position record of array a*/
    int m, n;
    int k, temp;
    m=i;
    n=j;
    k=a[(i+j)/2]; /*set reference*/
    do {
        while(a[m]<k&&m<j) m++; /* search the element greater than k from left to right*/
        while(a[n]>k&&n>i) n--; /* search the element less than k from right to left*/
        if(m<=n) { /*if so, switch*/
            temp=a[m];
            a[m]=a[n];
            a[n]=temp;
            m++;
            n--;
        }
    }while(m<=n);
    if(m<j) quick_sort_int(a,m,j); /*recursion*/
    if(n>i) quick_sort_int(a,i,n);
}

int remove_LD(int *w_position, int *xx, double *sumx, unsigned long long int *w1, unsigned long long int *w0, int row, int n_row, int length_w, int limit) {
    /*Function: Remove the candidate possible QTN with high correlation that has lower -log Pvalue;
     Input: the pointer of candidate possible QTN genotype vectors (double *w);
     the pointer of candidate possible QTN order in w (double *w_position);
     the pointer of candidate possible QTN p_value (double *top_min_pvalue);
     the float of correlation cutoff (double cutoff);
     the integer of the number of individuals (int row);
     the integer of the number of candidate possible QTN (int length_w);
     Output: function will return new integer of the number of candidate possible QTN (int length_w);
     NOTE: top_min_pvalue should including unit vector as first element;*/
    
    double *r = (double*)calloc(length_w, sizeof(double));
    int i=0, j=0, k=0, xy=0;
    long long temp1=0, temp2=0;
    double cutoff=0.9;
    printf("\nLD_cutoff is %lf\n",cutoff);
    
    for (i=0; i< length_w; i++) {
        w_position[i] = i;
    }
    
    i=1;//start comparsion from 2th element
    while (i<(limit-1)){
        temp1 = (long long)w_position[i]*n_row;
        k=i+1;
        for (j=i+1; j<length_w; j++) {
            temp2 = (long long)w_position[j]*n_row;
            xy=0;
            get_xw(&w1[temp1], &w0[temp1], &w1[temp2], &w0[temp2], n_row, 1, &xy);
            r[j] = pearson(row, sumx[w_position[i]], sumx[w_position[j]], xx[w_position[i]], xx[w_position[j]], xy);
            
            if (fabs(r[j]) <= cutoff) {
                //                printf("r=%lf, %d,   %d==%d\n",r[j], w_position[j],w_position[k-1],k-1);
                w_position[k] = w_position[j];
                k++;
            }
        }
        length_w = k;
        i++;
        if (length_w<(limit-1)) {
            limit=length_w+1;
        }
    }
    
    free(r);
    if(length_w>limit)
        length_w=limit;
    return length_w;
}


//int remove_LD_fast(int *w_position, unsigned long long int *w1, unsigned long long int *w0, int row, int n_row, int length_w, int limit) {
//    /*Function: Remove the candidate possible QTN with high correlation that has lower -log Pvalue;
//     Input: the pointer of candidate possible QTN genotype vectors (double *w);
//     the pointer of candidate possible QTN order in w (double *w_position);
//     the pointer of candidate possible QTN p_value (double *top_min_pvalue);
//     the float of correlation cutoff (double cutoff);
//     the integer of the number of individuals (int row);
//     the integer of the number of candidate possible QTN (int length_w);
//     Output: function will return new integer of the number of candidate possible QTN (int length_w);
//     NOTE: top_min_pvalue should including unit vector as first element;*/
//
//    double *r = (double*)calloc(length_w, sizeof(double));
//    int i=0, j=0, k=0, temp1=0, temp2=0, xy=0, xx1=0, xx2=0;
//    double cutoff=0.7, sumx1=0, sumx2=0;
//    printf("\nLD_cutoff is %lf\n",cutoff);
//
//    for (i=0; i< length_w; i++) {
//        w_position[i] = i;
//    }
//
//    i=1;//start comparsion from 2th element
////    length_w=100;
//    while (i<(limit-1)){
//        temp1 = w_position[i]*n_row;
//
//        k=i+1;
//        xx1=0, sumx1=0;
//        get_xx_fast(&w1[temp1], &w0[temp1], n_row, 1, &xx1);
//        get_sum_x(&w1[temp1], &w0[temp1], n_row, &sumx1);
//        for (j=i+1; j<length_w; j++) {
//            temp2 = w_position[j]*n_row;
//            xy=0, xx2=0, sumx2=0;
//            get_xw(&w1[temp1], &w0[temp1], &w1[temp2], &w0[temp2], n_row, 1, &xy);
//            get_xx_fast(&w1[temp2], &w0[temp2], n_row, 1, &xx2);
//            get_sum_x(&w1[temp2], &w0[temp2], n_row, &sumx2);
////            printf("%lf, %lf, %d, %d, %d\n",sumx1, sumx2, xx1, xx2,xy);
//            r[j] = pearson(row, sumx1, sumx2, xx1, xx2, xy);
////            printf("r=%lf, %d\n",r[j], w_position[j]);
//            if (fabs(r[j]) <= cutoff) {
////                printf("r=%lf, %d\n",r[j], w_position[j]);
//                w_position[k] = w_position[j];
//                k++;
//
//            }
//        }
//        length_w = k;
//        i++;
//    }
////    printf("=====%d\n",length_w);
//    free(r);
//    if(length_w>limit)
//        length_w=limit;
//    return length_w;
//}


double get_ll(double *y, unsigned long long int *w1, unsigned long long int *w0, double yy, double *yw, double *ww, int q0, int row, int n_row, int n_residue){
    int i=0, j=0, k=0, temp1=0;
    double ll=0, sse=0;
    //    for (i = 0; i < q0; i++){
    //        for (j = 0; j < q0; j++) {
    //            printf("%lf,",ww[i*q0+j]);
    //        }
    //    }
    //    printf("\n%d\n",q0);
    if(get_wwi(ww, q0)!=0){
        printf("Cannot get wwi in get_ll!\n");
        return 1e10;
    }
    //    printf("\nend get_wwi\n");
    double *beta = (double*)calloc(q0, sizeof(double));
    double *ssd = (double*)calloc(row, sizeof(double));
    for (i = 0; i < q0; i++) {
        for (j = 0; j < q0; j++) {
            beta[i] += ww[i*q0+j] * yw[j];
        }
    }
    for (j=0; j<(n_row-1); j++) {
        for (i=0; i<64; i++) {
            for (k=0; k<q0; k++) {
                if ((w0[k*n_row+j]&ref_64[i])>0)
                    ssd[j*64+i] += beta[k];
                else if ((w1[k*n_row+j]&ref_64[i])>0)
                    ssd[j*64+i] += beta[k]*2;
            }
        }
    }
    temp1=64-n_residue;
    for (i=0; i<n_residue; i++) {
        for (k=0; k<q0; k++) {
            if ((w0[k*n_row+j]&ref_64[temp1+i])>0)
                ssd[(n_row-1)*64+i] += beta[k];
            else if ((w1[k*n_row+j]&ref_64[temp1+i])>0)
                ssd[(n_row-1)*64+i] += beta[k]*2;
        }
    }
    for (i = 0; i < row; i++) {
        sse += (y[i] - ssd[i]) * (y[i] - ssd[i]);
    }
    ll = row + row * log(2*3.1415926) + row * log(sse/row);
    free(beta);
    free(ssd);
    return ll;
}


int get_top(int n_marker, double *p_value, int *bin_min, double *top_pvalue, double bon){
    /*bon is bonferroni cutoff, bin_min are the SNP subscript of top SNP in each bin, top_pvalue are their pvalue */
    /*k is the new length of bin_min*/
    int i=0, k=0;
    for (i=0; i < n_marker; i++) {
        
        if (p_value[i]<bon) {
            bin_min[k] = i;
            top_pvalue[k] = p_value[i];
            k++;
        }
    }
    //    printf("Number of top SNPs = %d\n", k);
    return k;
}

int modelSelection_new(FILE *fp_xy, FILE *fp_xx, FILE *fp_sumx, FILE *fp_a1, FILE *fp_a0, double *p_value, int row, int n_marker, double *yy, double *y, double yw_0, int *bin_min_save, double bon){
    /*w, yw, top_pvalue should include unit vector!!*/
    /*length_bin_min should include the number of unit vector!!*/
    /*bin_min don't include unit vector*/
    int i=0, j=0, k=0, indicator = -1, length_bin_min_removed=0, q0=0, n_row=0;
    int length_bin_min=0, temp3=0, temp4=0, temp5=0, length_setp=10;
    long long temp1=0, temp2=0;
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    int n_residue = row-(n_row-1)*64;
    double reml=0, reml_save=1e10, ll=0, step=0;
    
    int *bin_min = (int*)calloc(n_marker, sizeof(int));//all the top snp's position before LD remove
    int *bin_min_temp = (int*)calloc(n_marker, sizeof(int));
    double *top_pvalue = (double*)calloc(n_marker, sizeof(double));
    int *w_position = (int*)calloc(n_marker, sizeof(int));
    int *xx = (int*)calloc(n_marker, sizeof(int));
    double *sumx = (double*)calloc(n_marker, sizeof(double));
    xx[0] = row;
    sumx[0] = row;
    top_pvalue[0]=-1;
    length_bin_min = get_top(n_marker, p_value, bin_min, &top_pvalue[1], bon);
    printf("length_bin_min=%d\n",length_bin_min);
    for (i=0; i< length_bin_min+1; i++) {
        w_position[i] =i;
    }
    if (length_bin_min > 0) {
        quick_sort(&top_pvalue[1], w_position, 0, length_bin_min-1);
    }
    if (length_bin_min > MAX_CANDIDATE) {
        length_bin_min = MAX_CANDIDATE;
    }
    q0=length_bin_min+1;
    for (i = 0; i < (q0-1); i++) {
        bin_min_temp[i]=bin_min[w_position[i+1]];
    }
    
    unsigned long long int *w1 = (unsigned long long int*)calloc((size_t)q0*(size_t)n_row, sizeof(unsigned long long int));
    unsigned long long int *w0 = (unsigned long long int*)calloc((size_t)q0*(size_t)n_row, sizeof(unsigned long long int));
    for (i = 0; i < n_row; i++) {
        w1[i] = 0;
        w0[i] = 0xFFFFFFFFFFFFFFFF;
    }
    for (i = 0; i < (q0-1); i++) {
        temp1 = (long long)bin_min_temp[i]*n_row;
        temp2 = (long long)(i+1)*n_row;
        fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
        fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
        fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
        fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
        fseek(fp_xx, bin_min_temp[i]*sizeof(int), SEEK_SET);
        fseek(fp_sumx, bin_min_temp[i]*sizeof(double), SEEK_SET);
        fread(&xx[i+1], sizeof(int), 1, fp_xx);
        fread(&sumx[i+1], sizeof(double), 1, fp_sumx);
    }
    
    if (q0 > row/log(row)) {
        q0 = row/log(row);
    }
    
    length_bin_min_removed=remove_LD(w_position, xx, sumx, w1, w0, row, n_row, length_bin_min+1, q0);
    q0 = length_bin_min_removed;//final q0, including unit vector
    //q0=200;
    printf("Number of all the candidate QTNs is %d\n",q0-1);
    for (i = 0; i < (q0-1); i++) {
        bin_min[i]=bin_min_temp[w_position[i+1]-1];
        for (j=0; j<n_row; j++) {
            w1[(i+1)*n_row+j]=w1[w_position[i+1]*n_row+j];
            w0[(i+1)*n_row+j]=w0[w_position[i+1]*n_row+j];
        }
    }
    
    double *ww = (double*)calloc(q0*q0, sizeof(double));
    double *ww_temp = (double*)calloc(q0*q0, sizeof(double));
    double *yw = (double*)calloc(q0, sizeof(double));
    yw[0]=yw_0;
    for (i = 0; i < (q0-1); i++) {
        fseek(fp_xy, bin_min[i]*sizeof(double), SEEK_SET);
        fread(&yw[i+1], sizeof(double), 1, fp_xy);
        //        printf("=%d,   %d\n",bin_min[i],i);
    }
    ww_temp[0]=row;
    
    
    /*set selected ponits for get_ll*/
    length_setp=sqrt(q0-1)+1;
    int *bin_selection_temp = (int*)calloc(length_setp, sizeof(int));
    step=(q0-1)/length_setp;
    if ((q0-1-step*length_setp)>=(0.5*length_setp)) {
        step++;
    }
    if (length_setp>(q0-1)) {
        length_setp=q0-1;
        step=1;
    }
    for (i=0; i< length_setp; i++) {
        bin_selection_temp[i]=step*(i+1);
    }
    bin_selection_temp[length_setp-1] = q0-1;
    indicator = 0;
    temp5=0;
    i=1;
    
    while (i< q0) {
        if (i>1) {
            for (j=i-1; j > 0; j--) {
                for (k = i-1; k > -1; k--) {
                    ww_temp[(i+1)*j+k] = ww_temp[i*j+k];
                }
            }
        }
        
        for (j=0; j < i+1; j++) {
            ww_temp[(i+1)*j+i] = 0;
            temp1=j*n_row;
            temp2=i*n_row;
            temp4=0;
            get_xw(&w1[temp1], &w0[temp1], &w1[temp2], &w0[temp2], n_row, 1, &temp4);
            ww_temp[(i+1)*j+i] = (double)temp4;
        }
        for (j=0; j < i; j++) {
            ww_temp[(i+1)*i+j] = ww_temp[(i+1)*j+i];
        }
        for (j=0; j < (i+1)*(i+1); j++) {
            ww[j]=ww_temp[j];
        }
        
        if (i==bin_selection_temp[temp5]) {//when i hit bin_selection, calculate ll
            ll = get_ll(y, w1, w0, yy[0], yw, ww, i+1, row, n_row, n_residue);
            reml = ll+2*i*log(row);
            //            printf("===%d\n",bin_min[i]);
            if (reml<reml_save) {
                reml_save = reml;
                indicator=i;
            }
            temp5++;
            
        }
        i++;
    }
    
    if (indicator>0) {
        for (i=0; i< indicator; i++) {
            bin_min_save[i] = bin_min[i];
        }
        temp1=indicator;
    }else {
        temp1=0;
    }
    if (temp1>0) {
        temp3=temp1;
    }
    
    free(bin_min);
    free(bin_min_temp);
    free(top_pvalue);
    free(yw);
    free(w1);
    free(w0);
    free(ww_temp);
    free(ww);
    free(bin_selection_temp);
    free(w_position);
    free(xx);
    free(sumx);
    return temp3;//length of final bin_min (length_bin_min)
}

//int modelSelection_forward(FILE *fp_xy, FILE *fp_xx, FILE *fp_sumx, FILE *fp_a1, FILE *fp_a0, double *p_value, int *length_bin_p, int *bin_p, int length_bin_size, int *bin_selection_storage, int length_bin_selection, int row, int n_marker, double *yy, double *y, double yw_0, int *bin_min_save, double bon){
//
//    /*w, yw, top_pvalue should include unit vector!!*/
//    /*length_bin_min should include the number of unit vector!!*/
//    int i=0, j=0, k=0, l=0, bin_selection_max=0, indicator = -1, length_bin_min_removed=0, q0=0, n_row=0;
//    int length_bin_min=0, temp1=0, temp2=0, temp3=0, temp4=0, temp5=0, temp6=0, length_setp=10, sample_size_cutoff=200, sample_size=200;
//    q0=(bin_selection_storage[length_bin_selection-1]+1);
//    if ((row/64 * 64) != row) {
//        n_row = (row/64) + 1;
//    }
//    else {
//        n_row = row/64;
//    }
//    int n_residue = row-(n_row-1)*64;
//    double reml=0, reml_save=1e10, ll=0, step=0;
//
//    double *temp = (double*)calloc(n_marker, sizeof(double));
//    int *bin_min = (int*)calloc(n_marker, sizeof(int));//top snp position of each bin
//    int *bin_min_temp = (int*)calloc(n_marker, sizeof(int));
//    double *top_pvalue = (double*)calloc(n_marker, sizeof(double));
//    double *yw = (double*)calloc(n_marker, sizeof(double));
//    unsigned long long int *w1 = (unsigned long long int*)calloc(q0*n_row, sizeof(unsigned long long int));
//    unsigned long long int *w0 = (unsigned long long int*)calloc(q0*n_row, sizeof(unsigned long long int));
//    double *ww_temp = (double*)calloc(q0*q0, sizeof(double));
//    double *ww = (double*)calloc(q0*q0, sizeof(double));
//    int *bin_selection_temp = (int*)calloc(length_setp, sizeof(int));
//    int *xx = (int*)calloc(n_marker, sizeof(int));
//    double *sumx = (double*)calloc(n_marker, sizeof(double));
//    int *w_position = (int*)calloc(n_marker, sizeof(int));
//
//    top_pvalue[0]=-1;
//    yw[0]=yw_0;
//    for (i = 0; i < n_row; i++) {
//        w1[i] = 0;
//        w0[i] = 0xFFFFFFFFFFFFFFFF;
//    }
//
//    xx[0] = row;
//    sumx[0] = row;
//
//    for (l = 0; l < length_bin_size; l++) {//change here
//        length_bin_min = get_top(n_marker, p_value, bin_min, &top_pvalue[1], bon);
//        temp6 += length_bin_p[l];
//        printf("length_bin_min=%d\n",length_bin_min);
////        if (length_bin_min>q0) {
////            yw = (double*)realloc(yw, (length_bin_min+1)*sizeof(double));
////            w1 = (unsigned long long int*)realloc(w1, (length_bin_min+1)*n_row*sizeof(unsigned long long int));
////            w0 = (unsigned long long int*)realloc(w0, (length_bin_min+1)*n_row*sizeof(unsigned long long int));
////            ww_temp = (double*)realloc(ww_temp, (length_bin_min+1)*(length_bin_min+1)*sizeof(double));
////            ww = (double*)realloc(ww, (length_bin_min+1)*(length_bin_min+1)*sizeof(double));
////            xx = (int*)realloc(xx, (length_bin_min+1)*sizeof(int));
////            sumx = (double*)realloc(sumx, (length_bin_min+1)*sizeof(double));
////        }
//
//        for (i=0; i< length_bin_min+1; i++) {
//            w_position[i] =i;
//        }
//        quick_sort(&top_pvalue[1], w_position, 0, length_bin_min-1);
//
//        q0=length_bin_min+1;
//
//        for (i = 0; i < (q0-1); i++) {
//            bin_min_temp[i]=bin_min[w_position[i]];
//
//        }
//
//        int step_filter=0, n_window=0;
//        if(row>sample_size_cutoff){
//            step_filter = (row/sample_size)-1;
//            n_window = n_row/(step_filter+1);
//            temp1=n_window;
//        }else{
//            temp1=n_row;
//        }
//        w1 = (unsigned long long int*)realloc(w1, 1+q0*temp1*sizeof(unsigned long long int));
//        w0 = (unsigned long long int*)realloc(w0, 1+q0*temp1*sizeof(unsigned long long int));
//        if (row<sample_size_cutoff) {
//            for (i = 0; i < (q0-1); i++) {
//                temp1 = bin_min_temp[i]*n_row;
//                temp2 = (i+1)*n_row;
//                fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
//                fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
//                fseek(fp_xx, bin_min_temp[i]*sizeof(int), SEEK_SET);
//                fseek(fp_sumx, bin_min_temp[i]*sizeof(double), SEEK_SET);
//                fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
//                fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
//                fread(&xx[i+1], sizeof(int), 1, fp_xx);
//                fread(&sumx[i+1], sizeof(double), 1, fp_sumx);
//            }
////            length_bin_min_removed=remove_LD(w_position, xx, sumx, w1, w0, row, n_row, q0);
//        }else{
//            for (i = 0; i < (q0-1); i++) {
//                temp1 = bin_min_temp[i]*n_row;
//                temp2 = (i+1)*n_window;
//                fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
//                fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
//                for(j=0; j<n_window; j++){
//                    fread(&w1[temp2+j], sizeof(unsigned long long int), 1, fp_a1);
//                    fread(&w0[temp2+j], sizeof(unsigned long long int), 1, fp_a0);
//                    fseek(fp_a1, step_filter*sizeof(unsigned long long int), SEEK_CUR);
//                    fseek(fp_a0, step_filter*sizeof(unsigned long long int), SEEK_CUR);
//                }
//            }
////            length_bin_min_removed=remove_LD_fast(w_position, w1, w0, n_window*64, n_window, q0);
//        }
//
//
//        q0 = length_bin_min_removed;//final q0, including unit vector
//
//
//        ww = (double*)realloc(ww, 1+q0*q0*sizeof(double));
//        ww_temp = (double*)realloc(ww_temp, 1+q0*q0*sizeof(double));
//        if(row>sample_size_cutoff){
//            w1 = (unsigned long long int*)realloc(w1, 1+q0*n_row*sizeof(unsigned long long int));
//            w0 = (unsigned long long int*)realloc(w0, 1+q0*n_row*sizeof(unsigned long long int));
//            for (i = 0; i < (q0-1); i++) {
//                bin_min[i]=bin_min_temp[w_position[i+1]-1];
////                printf("%d,  ",bin_min[i]);
//                temp1 = bin_min[i]*n_row;
//                temp2 = (i+1)*n_row;
//                fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
//                fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
//                fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
//                fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
//            }
//        }else{
//            for (i = 0; i < (q0-1); i++) {
//                bin_min[i]=bin_min_temp[w_position[i+1]-1];
//                for (j=0; j<n_row; j++) {
//                    w1[(i+1)*n_row+j]=w1[(w_position[i+1])*n_row+j];
//                    w0[(i+1)*n_row+j]=w0[(w_position[i+1])*n_row+j];
//                }
//            }
//        }
//
//        yw = (double*)realloc(yw, 1+q0*sizeof(double));
//        for (i = 0; i < (q0-1); i++) {
//            fseek(fp_xy, bin_min[i]*sizeof(double), SEEK_SET);
//            fread(&yw[i+1], sizeof(double), 1, fp_xy);
//        }
//        if (q0 > row/log(row)) {
//            q0 = row/log(row);
//        }
//        printf("Number of all the candidate QTNs is %d\n",q0-1);
//        ww_temp[0]=row;
//        bin_selection_max=0;
//
//        /*set 10 ponit for get_ll*/
//        length_setp=sqrt(q0-1)+1;
////        printf("length_setp=%d\n",length_setp);
//        bin_selection_temp = (int*)realloc(bin_selection_temp, length_setp*sizeof(int));
//
//        step=(q0-1)/length_setp;
//
//        if ((q0-1-step*length_setp)>=(0.5*length_setp)) {
//            step++;
//        }
//        if (length_setp>(q0-1)) {
//            length_setp=q0-1;
//            step=1;
//        }
//        for (i=0; i< length_setp; i++) {
//            bin_selection_temp[i]=step*(i+1);
//        }
////        printf("step=%lf\n",step);
//        bin_selection_temp[length_setp-1] = q0-1;
//        /*set log step with sqrt(q0-1) point*/
//
//
//        /////////
//
//        indicator = 0;
//        temp5=0;
//        i=1;
//
////        for (i=1; i< bin_selection_temp[bin_selection_max]+1; i++){
//        while (i< q0) {
//            if (i>1) {
//                for (j=i-1; j > 0; j--) {
//                    for (k = i-1; k > -1; k--) {
//                        ww_temp[(i+1)*j+k] = ww_temp[i*j+k];
//                    }
//                }
//            }
//
//            for (j=0; j < i+1; j++) {
//                ww_temp[(i+1)*j+i] = 0;
//                temp1=j*n_row;
//                temp2=i*n_row;
//                temp4=0;
//                get_xw(&w1[temp1], &w0[temp1], &w1[temp2], &w0[temp2], n_row, 1, &temp4);
//                ww_temp[(i+1)*j+i] = (double)temp4;
//            }
//            for (j=0; j < i; j++) {
//                ww_temp[(i+1)*i+j] = ww_temp[(i+1)*j+i];
//            }
//            for (j=0; j < (i+1)*(i+1); j++) {
//                ww[j]=ww_temp[j];
//            }
//
//            if (i==bin_selection_temp[temp5]) {//when i hit bin_selection, calculate ll
//                ll = get_ll(y, w1, w0, yy[0], yw, ww, i+1, row, n_row, n_residue);
//                reml = ll+2*i*log(row);
//                printf("===%lf\n",reml);
//                if (reml<reml_save) {
//                    reml_save = reml;
//                    indicator=i;
//                }
//                temp5++;
//
//            }
//            i++;
//        }
//
//        if (indicator>0) {
//            for (i=0; i< indicator; i++) {
//                bin_min_save[i] = bin_min[i];
//            }
//            temp1=indicator;
//        }else {
//            temp1=0;
//        }
//        if (temp1>0) {
//            temp3=temp1;
//        }
//    }
//    free(temp);
//    free(bin_min);
//    free(bin_min_temp);
//    free(top_pvalue);
//    free(yw);
//    free(w1);
//    free(w0);
//    free(ww_temp);
//    free(ww);
//    free(bin_selection_temp);
//    free(xx);
//    free(sumx);
//    free(w_position);
//    return temp3;//length of final bin_min (length_bin_min)
//}

int get_length(int *a, int length_a, int b){
    int i=0, j=0;
    for (i=0; i<length_a; i++) {
        if (a[i]<b) {
            j++;
        }
    }
    return j;
}

int uncompress_bit(int m, int n_row, int row, int *w, unsigned long long int *w1, unsigned long long int *w0){
    int i=0, j=0, k=0, temp1=0, temp2=0;
    for (k=0; k<m; k++) {
        temp1 = k*n_row;
        temp2 = k*row;
        for (j=0; j<n_row-1; j++) {
            for (i=63; i > -1; i--) {
                w[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                w1[temp1+j] >>= 1;
                w0[temp1+j] >>= 1;
            }
        }
        if ((row/64 * 64) == row){
            j = n_row-1;
            for (i=63; i > -1; i--) {
                w[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                w1[temp1+j] >>= 1;
                w0[temp1+j] >>= 1;
            }
        }
        else {
            j = n_row-1;
            for (i=row-64*(n_row-1)-1; i > -1; i--) {
                w[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                w1[temp1+j] >>= 1;
                w0[temp1+j] >>= 1;
            }
        }
    }
    return 0;
}

int reading_trait1(char *input, int *row_mt, int file_type) {
    //read one of all traits for different scenario
    /*int trait gives the position of chosen traits, the 1th trait is 1*/
    /*mt is the total number of traits*/
    /*na_position save the missing value position in single column, na_length is length of na_position*/
    int j=0, mt=0, err=1, row=0, filled=-1;
    double temp_y=0;
    long filesize=0;
    char ch=0, temp[1000]={0}, fileName_temp[STRING_LEN] = "";
    FILE *fp_y=NULL, *fp_y_b=NULL, *fp_y_na=NULL;
    strcpy (fileName_temp,input);
    if (file_type==1) {
        strcat (fileName_temp,"_1");
        strcat (fileName_temp,".txt");
    }else if (file_type==2){
        strcat (fileName_temp,".fam");
    }
    
    if((fp_y=fopen(fileName_temp,"r"))==NULL){
        printf("The phenotype file doesn't exist!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    if (file_type==1) strcat (fileName_temp,"_1");
    strcat (fileName_temp,".ptb");
    if((fp_y_b=fopen(fileName_temp,"wb+"))==NULL){
        printf("The new file .ptb can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    if (file_type==1) strcat (fileName_temp,"_1");
    strcat (fileName_temp,".pna");
    if((fp_y_na=fopen(fileName_temp,"wb+"))==NULL){
        printf("The new file .pna can't be created!\n");
        return -1;
    }
    
    fseek(fp_y,0,SEEK_END);
    filesize=ftell(fp_y);
    fseek(fp_y,0,SEEK_SET);
    while (ch!=0x0a&&ch!=0x0d) {
        fscanf(fp_y,"%s", temp);
        ch=fgetc(fp_y);
        fseek(fp_y,-1,SEEK_CUR);
        mt++;
    }
    mt--;
    //printf("\nThe number of traits = %d\n",mt);
    
    
    while(err>0){
        err=fscanf(fp_y, "%s", temp);
        
        for (j=0; j<mt; j++){
            err=fscanf(fp_y, "%lf", &temp_y);
            if (temp_y/1==temp_y) {
                fwrite(&filled, sizeof(int), 1, fp_y_na);
                
            }else {
                fwrite(&row, sizeof(int), 1, fp_y_na);
                //                err=fscanf(fp_y, "%s", temp);
            }
            
            fwrite(&temp_y, sizeof(double), 1, fp_y_b);
        }
        row++;
    }
    row--;
    row_mt[0]=row;
    row_mt[1]=mt;
    if (fp_y) fclose(fp_y);
    fclose(fp_y_b);
    fclose(fp_y_na);
    return 0;
}

int reading_trait2(char *input, double *y, int trait, int mt, int row, int *na_position){
    //read one of all traits for different scenario
    /*int trait gives the position of chosen traits, the 1th trait is 1*/
    /*mt is the total number of traits*/
    /*na_position save the missing value position in single column, na_length is length of na_position*/
    int i=0, j=0, k=0, temp_y=0, temp1=0;
    char fileName_temp[STRING_LEN] = "";
    
    FILE *fp_y_b=NULL, *fp_y_na=NULL;
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_1");
    strcat (fileName_temp,".ptb");
    if((fp_y_b=fopen(fileName_temp,"rb"))==NULL){
        printf("The new file .ptb can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_1");
    strcat (fileName_temp,".pna");
    if((fp_y_na=fopen(fileName_temp,"rb"))==NULL){
        printf("The new file .pna can't be opened!\n");
        return -1;
    }
    
    temp1=mt-1;
    fseek(fp_y_b, (trait-1)*sizeof(double), SEEK_CUR);
    fseek(fp_y_na, (trait-1)*sizeof(int), SEEK_CUR);
    for (i=0; i<row; i++){
        fread(&temp_y, sizeof(int), 1,fp_y_na);
        if(temp_y>=0){
            na_position[j] = temp_y;
            j++;
            
            fseek(fp_y_b, sizeof(double), SEEK_CUR);
        }else {
            fread(&y[k],sizeof(double),1,fp_y_b);
            k++;
        }
        fseek(fp_y_b, temp1*sizeof(double), SEEK_CUR);
        fseek(fp_y_na, temp1*sizeof(int), SEEK_CUR);
    }
    
    fclose(fp_y_b);
    fclose(fp_y_na);
    return j;//j is na_length
}

int reading_trait3(char *input, int *row_mt,int file_type) {
    //read one of all traits for different scenario
    /*int trait gives the position of chosen traits, the 1th trait is 1*/
    /*mt is the total number of traits*/
    /*na_position save the missing value position in single column, na_length is length of na_position*/
    int i,j=0, mt=0, err=1, row=0;
    double temp_y=0;
    long filesize=0;
    char ch=0, temp[1000]={0}, fileName_temp[STRING_LEN] = "";
    FILE *fp_y=NULL, *fp_y_b=NULL;
    strcpy (fileName_temp,input);
    if (file_type==1) {
        strcat (fileName_temp,".txt");
    }else if (file_type==2){
        strcat (fileName_temp,".fam");
    }
    
    if((fp_y=fopen(fileName_temp,"r"))==NULL){
        printf("The phenotype file doesn't exist!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_1");
    strcat (fileName_temp,".txt");
    if((fp_y_b=fopen(fileName_temp,"wb+"))==NULL){
        printf("The new file .txt can't be created!\n");
        return -1;
    }
    fseek(fp_y,0,SEEK_END);
    filesize=ftell(fp_y);
    fseek(fp_y,0,SEEK_SET);
    while (ch!=0x0a&&ch!=0x0d) {
        fscanf(fp_y,"%s", temp);
        ch=fgetc(fp_y);
        fseek(fp_y,-1,SEEK_CUR);
        mt++;
    }
    mt--;
    printf("\nThe number of traits or environments = %d\n",mt);
    
    fseek(fp_y,0,SEEK_SET);
    fprintf(fp_y_b, "taxa GbyE\n");
    
    for(i=0;i<mt;i++)
    {
        ch=0;
        fseek(fp_y,0,SEEK_SET);
        while (ch!=0x0a&&ch!=0x0d) {
            fscanf(fp_y,"%s", temp);
            ch=fgetc(fp_y);
            fseek(fp_y,-1,SEEK_CUR);
        }
        
        row=0;
        err=1;
        
        while(err>0){
            err=fscanf(fp_y, "%s", temp);
            //fwrite(&temp, sizeof(temp), 1, fp_y_b);
            //fwrite("\t", sizeof("\t"), 1, fp_y_b);
            if(err<=0) break;
            for (j=0; j<mt; j++){
                //fseek(fp_y,i*sizeof(double),SEEK_CUR);
                err=fscanf(fp_y, "%lf", &temp_y);
                
                if(j==i)
                {
                    //fwrite(&temp_y, sizeof(temp_y), 1, fp_y_b);
                    //fwrite("\n", sizeof("\n"), 1, fp_y_b);
                    fprintf(fp_y_b, "%s %lf\n",temp,temp_y);
                }
                //if(err<=0) break;
                //err=fscanf(fp_y, "%s", temp);
                //fseek(fp_y,(mt-i)*sizeof(double),SEEK_CUR);
            }//end j
            
            row++;
        }
    }//end i
    
    row--;
    row_mt[0]=row;
    row_mt[1]=mt;
    fclose(fp_y);
    fclose(fp_y_b);
    //fclose(fp_y_na);
    return 0;
}

int reading_cov(FILE *fp, int q0, int row, double *w,int num_enviro){
    //num_cov is the index of which cov will be added into model
    //mt is number of cov in total
    int i=0, j=0, k=1;
    char temp[1000]={0};
    
    if (q0>0) {
        //for(k=0;k<num_enviro;k++)
        //{
        for(i=0; i<(row/num_enviro); i++){
            fscanf(fp, "%s", temp);
            for (j=1; j<q0+1; j++){
                fscanf(fp, "%lf", &w[i+j*row]);
                for(k=1;k<num_enviro;k++)
                {
                    
                    w[i+j*row+(row/num_enviro)*k]= w[i+j*row];
                }
            }
        }
        //}
    }else {
        printf("The covariates file is empty!\n");
    }
    return 0;
}
int reading_map(char *input){
    int err=1, temp1=0, n_marker=0;
    char temp[1000]={0}, fileName_temp[STRING_LEN] = "";
    FILE *fp=NULL;
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".map");
    if((fp=fopen(fileName_temp,"r"))==NULL){
        printf("The map file doesn't exist!\n");
        return -1;
    }
    while(err>0){
        err=fscanf(fp, "%s", temp);
        temp1++;
    }
    n_marker = (temp1-1)/3;
    if (temp1 == (n_marker*3)+1) {
        // printf("\nThe number of marker = %d\n", n_marker-1);
    }else {
        printf("\nThe .map file have unwanted charactor or the length of certain marker ID is longer than 1000 charactor!\n");
    }
    n_marker--;
    
    //fclose(fm);
    fclose(fp);
    return n_marker;
}

int gwas_biogpu(char *input, int m, int max_loop, int *bin_selection_storage, int length_bin_selection, int bin_selection, int *bin_p, int *length_bin_p, double *bin_size, int length_bin_size, int *prior, int prior_index, int row, double *y, int n_marker, int *gm, int q0, double *w, int function_index, double cutoff_bon) {
    
    clock_t start1, finish1, start2, finish2, start3, finish3, start4, finish4;
    double duration1, duration2, duration3, duration4;
    
    int i=0, j=0, k=0, temp1=0, temp2=0, n_row=0, n_residue=0, q0_1th=0, q0_2th=0;
    
    char fileName_temp[STRING_LEN];
    
    FILE *fp_a1=NULL, *fp_a0=NULL, *fp_xx=NULL, *fp_xy=NULL, *fp_p=NULL, *fp_sumx=NULL, *fp_xw_dou=NULL;
    
    /*setting bin*/
    //    int limited = sqrt((double)row)/sqrt(log10((double)row))+1;
    //    if (bin_selection > limited) {
    //        bin_selection = limited;
    //    }
    if (bin_selection > length_bin_p[0]-1) {
        bin_selection = length_bin_p[0]-1;
    }
    /*set variable*/
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    n_residue = 128*(n_row-1);
    
    ///////////start here//////////////
    unsigned long long int *a1 = (unsigned long long int*)calloc(n_row*m, sizeof(unsigned long long int));
    unsigned long long int *a0 = (unsigned long long int*)calloc(n_row*m, sizeof(unsigned long long int));
    int *xx = (int*)calloc(m, sizeof(int));
    double *xy = (double*)calloc(n_marker, sizeof(double));
    double *xw_double = (double*)calloc(m*q0, sizeof(double));
    double *ww = (double*)calloc(q0*q0, sizeof(double));
    
    int *genotype = (int*)calloc(m*row, sizeof(int));
    double *yw = (double*)calloc(q0, sizeof(double));
    double yw_0=0;
    for (i=0; i< row; i++) {
        yw_0 += y[i];
    }
    double yy[1]={0};
    
    double *p_value = (double*)calloc(n_marker*(q0+1), sizeof(double));
    double *xw_double_temp = (double*)calloc(q0, sizeof(double));
    double t_value_temp[1]={0};
    double p_value_temp[1]={0};
    
    /* get yy, yw, ww, wwi */
    if(get_yy(y, row, yy)==0){
        printf("Get yy!");
    }
    else {
        printf("\nCannot get yy!");
    }
    if(get_yw_ww(y, q0, row, w, yw, ww)==0){
        printf("\nGet yw and ww!");
    }
    else {
        printf("\nCannot get yw and ww!");
    }
    if(get_wwi(ww, q0)==0){
        printf("\nGet wwi!\n");// ww convert to wwi
    }
    else {
        printf("\nCannot get wwi!\n");
        return -1;
    }
    
    /* set output files */
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".pre");
    if((fp_a1=fopen(fileName_temp,"rb"))==NULL){
        printf("The file pre can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".pos");
    if((fp_a0=fopen(fileName_temp,"rb"))==NULL){
        printf("The file pos can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".val");
    if((fp_xx=fopen(fileName_temp,"rb"))==NULL){
        printf("The file xx can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xy");
    if((fp_xy=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xy can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_Pvalue_iteration");
    if((fp_p=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file Pvalue_iteration can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_sumx");
    if((fp_sumx=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file sumx can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw_double");
    if((fp_xw_dou=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xw_double can't be created!\n");
        return -1;
    }
    
    int loop=0, n_loop=0, n_loop_residue=0;
    if (m!=0) {
        n_loop = n_marker/m;
        n_loop_residue = n_marker - m*n_loop;
    }
    
    start1 = clock();
    
    /*start first iteration loop*/
    for (loop = 0; loop < n_loop; loop++) {
        fread(a1, sizeof(unsigned long long int), n_row*m, fp_a1);
        fread(a0, sizeof(unsigned long long int), n_row*m, fp_a0);
        fread(xx, sizeof(int), m, fp_xx);
        uncompress_bit(m, n_row, row, genotype, a1, a0);
        
        /* convert char to int */
        for (i = 0; i < m; i++) {
            xy[i] = 0;
        }
        for (i = 0; i < m*q0; i++) {
            xw_double[i] = 0;
        }
        //printf("\n genotype is %lf\n",y[100]);
        get_xw_xy(genotype, y, w, q0, row, m, xw_double, xy);
        
        fwrite(xy, sizeof(double), m, fp_xy);
        
        for (i = 0; i < m; i++) {
            fwrite(&xw_double[q0*i], sizeof(double), 1, fp_sumx);
            fwrite(&xw_double[q0*i+1], sizeof(double), q0-1, fp_xw_dou);
            
        }
        
        /* get P value */
        for (i=0; i<m; i++) {
            for (j=0; j<q0; j++) {
                xw_double_temp[j] = xw_double[i*q0+j];
            }
            //printf("\n %f \n",yy);
            get_pvalue(xx[i], xy[i], xw_double_temp, yw, ww, yy, q0, row, &t_value_temp[0], &p_value_temp[0]);
            if(p_value_temp[0] >= 0){
                p_value[i] = p_value_temp[0];
            }
            else {p_value[i] = 1;}
            
        }
        fwrite(p_value, sizeof(double), m, fp_p);
        
    }
    if(n_loop_residue != 0){
        fread(a1, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a1);
        fread(a0, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a0);
        fread(xx, sizeof(int), n_loop_residue, fp_xx);
        
        uncompress_bit(n_loop_residue, n_row, row, genotype, a1, a0);
        
        /* convert char to int */
        for (i = 0; i < n_loop_residue; i++) {
            xy[i] = 0;
        }
        for (i = 0; i < n_loop_residue*q0; i++) {
            xw_double[i] = 0;
        }
        get_xw_xy(genotype, y, w, q0, row, n_loop_residue, xw_double, xy);
        fwrite(xy, sizeof(double), n_loop_residue, fp_xy);
        for (i = 0; i < n_loop_residue; i++) {
            
            fwrite(&xw_double[q0*i], sizeof(double), 1, fp_sumx);
            fwrite(&xw_double[q0*i+1], sizeof(double), q0-1, fp_xw_dou);
        }
        
        /* get P value */
        for (i=0; i<n_loop_residue; i++) {
            for (j=0; j<q0; j++) {
                xw_double_temp[j] = xw_double[i*q0+j];
            }
            get_pvalue(xx[i], xy[i], xw_double_temp, yw, ww, yy, q0, row, &t_value_temp[0], &p_value_temp[0]);
            if(p_value_temp[0] >= 0){
                p_value[i] = p_value_temp[0];
            }
            else {p_value[i] = 1;}
        }
        fwrite(p_value, sizeof(double), n_loop_residue, fp_p);
    }
    
    /* end loop */
    free(genotype);
    free(xw_double_temp);
    /* choose possible QTN */
    fseek(fp_p,0,SEEK_SET);
    fread(p_value, sizeof(double), n_marker, fp_p);
    finish1 = clock();
    duration1 = (double)(finish1 - start1) / CLOCKS_PER_SEC;
    printf( "Time consumption of first get pvalue = %f seconds\n", duration1);
    start2 = clock();
    if (prior_index > 0) {/*change pvalue of prior here*/
        for (i = 0; i < prior_index; i++) {
            temp1=prior[i]-1;
            p_value[temp1]=1e-100;
        }
    }
    
    ////////////////////
    int length_bin_min = 0;
    int *bin_min_save = (int*)calloc(n_marker, sizeof(int));
    unsigned long long int *w1 = (unsigned long long int*)calloc((size_t)(q0+1)*n_row, sizeof(unsigned long long int));
    unsigned long long int *w0 = (unsigned long long int*)calloc((size_t)(q0+1)*n_row, sizeof(unsigned long long int));
    double *w_2th = (double*)calloc(q0*row+1, sizeof(double));
    double bon=0.01/n_marker;
    
    length_bin_min = modelSelection_new(fp_xy, fp_xx, fp_sumx, fp_a1, fp_a0, p_value, row, n_marker, yy, y, yw_0, bin_min_save, bon);
    /*judge whether the power is big enough to continue*/
    temp2=0;
    for (i=0; i < length_bin_min; i++) {
        temp1=bin_min_save[i];
        if (p_value[temp1] < bon) {
            temp2++;
        }
    }
    
    if (temp2==0 || function_index==1) {
        
        fclose(fp_p);
        fclose(fp_a1);
        fclose(fp_a0);
        fclose(fp_xx);
        fclose(fp_xy);
        fclose(fp_sumx);
        fclose(fp_xw_dou);
        
        strcpy (fileName_temp,input);
        strcat (fileName_temp,"_xy");
        remove(fileName_temp);
        
        if (temp2==0) {
            printf("\nThe signal from LM is too weak!\n");
        }else {
            printf("\nGWAS is finished using Genral Linear Model!\n");
        }
        
        free(a1);
        free(a0);
        
        free(w1);
        free(w0);
        free(w_2th);
        free(ww);
        free(xx);
        free(xy);
        free(p_value);
        free(xw_double);
        free(yw);
        
        free(bin_min_save);
        return 0;
    }
    /*end judge*/
    if (length_bin_min>bin_selection) {
        temp1=length_bin_min;
    }else {
        temp1=bin_selection;
    }
    int *top_min = (int*)calloc(temp1, sizeof(int));
    
    for (i=0; i < length_bin_min; i++) {
        top_min[i] = bin_min_save[i];
    }
    q0_1th = q0;
    q0 = length_bin_min+1;
    
    printf("\nindicator=0, q0=%d\n", q0-1);
    printf("iteration 1 successful!\n\n");
    for (i=0; i<q0-1; i++) {
        printf("%d, ", top_min[i]+1);
    }
    
    /*second iteration start*/
    int indicator = 0;
    
    int *xw = (int*)calloc(m*q0, sizeof(int));
    double *xw_temp = (double*)calloc(q0, sizeof(double));
    unsigned long long int *a1_temp = (unsigned long long int*)calloc(n_row, sizeof(unsigned long long int));
    unsigned long long int *a0_temp = (unsigned long long int*)calloc(n_row, sizeof(unsigned long long int));
    double *pvalue_temp = (double*)calloc(q0+1, sizeof(double));
    double *possibleQTN_pvalue = (double*)calloc(q0+1, sizeof(double));
    double *t_value = (double*)calloc(q0+1, sizeof(double));
    
    int *top_min_old = (int*)calloc(q0, sizeof(int));
    int *top_min_renew = (int*)calloc(q0, sizeof(int));
    
    
    FILE *fp_xw=NULL, *fp_xw1=NULL, *fp_temp1 = NULL, *fp_temp2 = NULL;
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw");
    if((fp_xw=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xw can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw1");
    if((fp_xw1=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xw can't be created!\n");
        return -1;
    }
    
    /*start iteration loop*/
    int iteration = 0;
    bon=cutoff_bon/n_marker;
    //    bon=0.01;
    printf("\ncutoff_pvalue is %e\n",bon);
    do{
        start3 = clock();
        w1 = (unsigned long long int*)realloc(w1, q0*n_row*sizeof(unsigned long long int));
        w0 = (unsigned long long int*)realloc(w0, q0*n_row*sizeof(unsigned long long int));
        xw = (int*)realloc(xw, m*q0*sizeof(int));
        xw_temp = (double*)realloc(xw_temp, q0*sizeof(double));
        possibleQTN_pvalue = (double*)realloc(possibleQTN_pvalue, (q0+1)*sizeof(double));
        t_value = (double*)realloc(t_value, (q0+1)*sizeof(double));
        pvalue_temp = (double*)realloc(pvalue_temp, (q0+1)*sizeof(double));
        p_value = (double*)realloc(p_value, m*sizeof(double));
        w_2th = (double*)realloc(w_2th, (q0*row+1)*sizeof(double));
        yw = (double*)realloc(yw, q0*sizeof(double));
        ww = (double*)realloc(ww, q0*q0*sizeof(double));
        
        start2 = clock();
        /*get w1 and w0 (bit)*/
        fseek(fp_p, 0, SEEK_SET);
        for (i = 0; i < q0+1; i++) {
            possibleQTN_pvalue[i] = 1;
        }
        for (i = 0; i < n_row; i++) {
            w1[i] = 0;
            w0[i] = 0xFFFFFFFFFFFFFFFF;
        }
        for (i = 0; i < (q0-1); i++) {
            temp1 = top_min[i]*n_row;
            temp2 = (i+1)*n_row;
            fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
            fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
            fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
            fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
        }
        
        for (k=0; k<q0; k++) {
            temp1 = k*n_row;
            temp2 = k*row;
            for (j=0; j<n_row-1; j++) {
                for (i=63; i > -1; i--) {
                    w_2th[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                    w1[temp1+j] >>= 1;
                    w0[temp1+j] >>= 1;
                }
            }
            if ((row/64 * 64) == row){
                j = n_row-1;
                for (i=63; i > -1; i--) {
                    w_2th[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                    w1[temp1+j] >>= 1;
                    w0[temp1+j] >>= 1;
                }
            }
            else {
                j = n_row-1;
                for (i=row-64*(n_row-1)-1; i > -1; i--) {
                    w_2th[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                    w1[temp1+j] >>= 1;
                    w0[temp1+j] >>= 1;
                }
            }
        }
        /*add w of 1th iteration into w_2th*/
        q0_2th=q0;
        if (function_index == 3){
            q0_2th = q0+q0_1th-1;
            w_2th = (double*)realloc(w_2th, (q0_2th*row+1)*sizeof(double));
            yw = (double*)realloc(yw, q0_2th*sizeof(double));
            ww = (double*)realloc(ww, q0_2th*q0_2th*sizeof(double));
            t_value = (double*)realloc(t_value, (q0_2th+1)*sizeof(double));
            pvalue_temp = (double*)realloc(pvalue_temp, (q0_2th+1)*sizeof(double));
            xw_temp = (double*)realloc(xw_temp, q0_2th*sizeof(double));
            for (i=0; i<q0_1th-1; i++) {
                for (j=0; j<row; j++) {
                    w_2th[q0*row+i*row+j] = w[row*(i+1)+j];
                }
            }
            
        }
        
        /*get yw, ww, wwi*/
        for (i=0; i<q0_2th; i++) {
            yw[i] = 0;
        }
        for (i=0; i<q0_2th*q0_2th; i++) {
            ww[i] = 0;
        }
        if(get_yw_ww(y, q0_2th, row, w_2th, yw, ww)==0){
            printf("\nGet yw and ww!\n");
        }
        else {
            printf("\nCannot get yw and ww!");
        }
        
        if(get_wwi(ww, q0_2th)==0){
            printf("Get wwi!\n");// ww convert to wwi
            
        }
        else {
            printf("Cannot get wwi!");
            return -1;
        }
        finish2 = clock();
        duration2 = (double)(finish2 - start2) / CLOCKS_PER_SEC;
        //        printf( "Time consumption of get_ww = %f seconds\n", duration2);
        /*get xw(bit) and pvalue */
        fseek(fp_a1, 0, SEEK_SET);
        fseek(fp_a0, 0, SEEK_SET);
        fseek(fp_xx, 0, SEEK_SET);
        fseek(fp_xy, 0, SEEK_SET);
        fseek(fp_xw_dou, 0, SEEK_SET);//add this
        
        if(indicator == 0){
            for (i = 0; i < n_row; i++) {
                w1[i] = 0;
                w0[i] = 0xFFFFFFFFFFFFFFFF;
            }
            for (i = 0; i < q0-1; i++) {
                temp1 = top_min[i]*n_row;
                temp2 = (i+1)*n_row;
                fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
                fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
                fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
                fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
            }
            fseek(fp_a1, 0, SEEK_SET);
            fseek(fp_a0, 0, SEEK_SET);
            for (loop = 0; loop < n_loop; loop++) {
                fread(a1, sizeof(unsigned long long int), n_row*m, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row*m, fp_a0);
                fread(xx, sizeof(int), m, fp_xx);
                fread(xy, sizeof(double), m, fp_xy);
                for (j=0; j<m; j++) {
                    temp1 = j*n_row;
                    for (i=0; i<n_row; i++) {
                        a1_temp[i] = a1[temp1+i];
                        a0_temp[i] = a0[temp1+i];
                    }
                    for (i=0; i<q0; i++) {
                        xw[j*q0+i] = 0;//change here
                    }
                    get_xw(a1_temp, a0_temp, w1, w0, n_row, q0, &xw[j*q0]);//change here
                    
                }
                fwrite(xw, sizeof(int), m*q0, fp_xw);
                
                for (i=0; i<m; i++) {
                    
                    for (j=0; j<q0; j++) {
                        xw_temp[j] = xw[i*q0+j];
                    }
                    if (function_index == 3)
                        fread(&xw_temp[j], sizeof(double), q0_1th-1, fp_xw_dou);//add this
                    
                    get_pvalue_all(xx[i], xy[i], xw_temp, yw, ww, yy, q0_2th, row, t_value, pvalue_temp);//change int to double
                    
                    for (j=0; j<q0; j++) {
                        if (m*loop+i == top_min[j]) {
                            for (k=1; k<q0; k++) {
                                pvalue_temp[k] = 1;
                            }
                        }
                    }
                    for (j=1; j<q0; j++) {
                        if(pvalue_temp[j] > 0 && pvalue_temp[j] < possibleQTN_pvalue[j]){
                            possibleQTN_pvalue[j] = pvalue_temp[j];
                        }
                    }
                    if (pvalue_temp[q0_2th] >= 0) {
                        p_value[i] = pvalue_temp[q0_2th];
                    }
                    else {p_value[i] = 1;}
                    
                }
                fwrite(p_value, sizeof(double), m, fp_p);
            }
            
            if(n_loop_residue != 0){
                fread(a1, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a0);
                fread(xx, sizeof(int), n_loop_residue, fp_xx);
                fread(xy, sizeof(double), n_loop_residue, fp_xy);
                for (j=0; j<n_loop_residue; j++) {
                    temp1 = j*n_row;
                    for (i=0; i<n_row; i++) {
                        a1_temp[i] = a1[temp1+i];
                        a0_temp[i] = a0[temp1+i];
                    }
                    for (i=0; i<q0; i++) {
                        xw[j*q0+i] = 0;
                    }
                    get_xw(a1_temp, a0_temp, w1, w0, n_row, q0, &xw[j*q0]);
                    
                }
                fwrite(xw, sizeof(int), n_loop_residue*q0, fp_xw);
                for (i=0; i<n_loop_residue; i++) {
                    for (j=0; j<q0; j++) {
                        xw_temp[j] = xw[i*q0+j];
                    }
                    if (function_index == 3)
                        fread(&xw_temp[j], sizeof(double), q0_1th-1, fp_xw_dou);//add this
                    get_pvalue_all(xx[i], xy[i], xw_temp, yw, ww, yy, q0_2th, row, t_value, pvalue_temp);
                    for (j=0; j<q0; j++) {
                        if (m*n_loop+i == top_min[j]) {
                            for (k=1; k<q0; k++) {
                                pvalue_temp[k] = 1;
                            }
                        }
                    }
                    for (j=1; j<q0; j++) {
                        if(pvalue_temp[j] > 0 && pvalue_temp[j] < possibleQTN_pvalue[j]){
                            possibleQTN_pvalue[j] = pvalue_temp[j];
                        }
                    }
                    if (pvalue_temp[q0_2th] >= 0) {
                        p_value[i] = pvalue_temp[q0_2th];
                    }
                    else {p_value[i] = 1;}
                }
                fwrite(p_value, sizeof(double), n_loop_residue, fp_p);
            }
        }
        
        if(indicator != 0) {
            if (iteration/2 *2 != iteration) {
                fp_temp1 = fp_xw;
                fp_temp2 = fp_xw1;
                fseek(fp_xw, 0, SEEK_SET);
                fseek(fp_xw1, 0, SEEK_SET);
            }
            else {
                fp_temp1 = fp_xw1;
                fp_temp2 = fp_xw;
                fseek(fp_xw1, 0, SEEK_SET);
                fseek(fp_xw, 0, SEEK_SET);
            }
            
            for (i = 0; i < indicator; i++) {
                temp1 = top_min_renew[i]*n_row;
                temp2 = i*n_row;
                fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
                fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
                fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
                fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
            }
            
            fseek(fp_a1, 0, SEEK_SET);
            fseek(fp_a0, 0, SEEK_SET);
            
            for (loop = 0; loop < n_loop; loop++) {
                fread(a1, sizeof(unsigned long long int), n_row*m, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row*m, fp_a0);
                fread(xx, sizeof(int), m, fp_xx);
                fread(xy, sizeof(double), m, fp_xy);
                for (j=0; j<m; j++) {
                    fread(&xw[j*q0], sizeof(int), (q0-indicator), fp_temp1);
                    temp1 = j*n_row;
                    for (i=0; i<n_row; i++) {
                        a1_temp[i] = a1[temp1+i];
                        a0_temp[i] = a0[temp1+i];
                    }
                    for (i=0; i<indicator; i++) {
                        temp2 = (j+1)*q0-indicator+i;
                        xw[temp2] = 0;
                    }
                    get_xw(a1_temp, a0_temp, w1, w0, n_row, indicator, &xw[(j+1)*q0-indicator]);
                    
                }
                fwrite(xw, sizeof(int), m*q0, fp_temp2);
                for (i=0; i<m; i++) {
                    for (j=0; j<q0; j++) {
                        xw_temp[j] = xw[i*q0+j];
                    }
                    if (function_index == 3)
                        fread(&xw_temp[j], sizeof(double), q0_1th-1, fp_xw_dou);//add this
                    get_pvalue_all(xx[i], xy[i], xw_temp, yw, ww, yy, q0_2th, row, t_value, pvalue_temp);
                    
                    for (j=0; j<q0; j++) {
                        if (m*loop+i == top_min[j]) {
                            for (k=1; k<q0; k++) {
                                pvalue_temp[k] = 1;
                            }
                        }
                    }
                    for (j=1; j<q0; j++) {
                        if(pvalue_temp[j] > 0 && pvalue_temp[j] < possibleQTN_pvalue[j]){
                            possibleQTN_pvalue[j] = pvalue_temp[j];
                        }
                    }
                    if (pvalue_temp[q0_2th] >= 0) {
                        p_value[i] = pvalue_temp[q0_2th];
                    }
                    else {p_value[i] = 1;}
                }
                fwrite(p_value, sizeof(double), m, fp_p);
            }
            
            if(n_loop_residue != 0){
                fread(a1, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a0);
                fread(xx, sizeof(int), n_loop_residue, fp_xx);
                fread(xy, sizeof(double), n_loop_residue, fp_xy);
                
                for (j=0; j<n_loop_residue; j++) {
                    fread(&xw[j*q0], sizeof(int), (q0-indicator), fp_temp1);
                    temp1 = j*n_row;
                    for (i=0; i<n_row; i++) {
                        a1_temp[i] = a1[temp1+i];
                        a0_temp[i] = a0[temp1+i];
                    }
                    for (i=0; i<indicator; i++) {
                        temp2 = (j+1)*q0-indicator+i;
                        xw[temp2] = 0;
                    }
                    get_xw(a1_temp, a0_temp, w1, w0, n_row, indicator, &xw[(j+1)*q0-indicator]);
                    
                }
                fwrite(xw, sizeof(int), n_loop_residue*q0, fp_temp2);
                for (i=0; i<n_loop_residue; i++) {
                    for (j=0; j<q0; j++) {
                        xw_temp[j] = xw[i*q0+j];
                    }
                    if (function_index == 3)
                        fread(&xw_temp[j], sizeof(double), q0_1th-1, fp_xw_dou);//add this
                    get_pvalue_all(xx[i], xy[i], xw_temp, yw, ww, yy, q0_2th, row, t_value, pvalue_temp);
                    for (j=0; j<q0; j++) {
                        if (m*n_loop+i == top_min[j]) {
                            for (k=1; k<q0; k++) {
                                pvalue_temp[k] = 1;
                            }
                        }
                    }
                    for (j=1; j<q0; j++) {
                        if(pvalue_temp[j] > 0 && pvalue_temp[j] < possibleQTN_pvalue[j]){
                            possibleQTN_pvalue[j] = pvalue_temp[j];
                        }
                    }
                    if (pvalue_temp[q0_2th] >= 0) {
                        p_value[i] = pvalue_temp[q0_2th];
                    }
                    else {p_value[i] = 1;}
                }
                fwrite(p_value, sizeof(double), n_loop_residue, fp_p);
            }
        }
        
        /*get pvalue of covariance (this part is useless) */
        p_value = (double*)realloc(p_value, (n_marker+1)*sizeof(double));
        
        //        temp1 = top_min[q0-2]*q0;
        //        temp2 = top_min[q0-2];
        //        if (iteration==0 || iteration/2 *2 == iteration) {
        //            fseek(fp_xw, temp1*sizeof(int), SEEK_SET);
        //            fread(&xw_temp[0], sizeof(int), q0-1, fp_xw);
        //        }
        //        if (iteration/2 *2 != iteration) {
        //            fseek(fp_xw1, temp1*sizeof(int), SEEK_SET);
        //            fread(&xw_temp[0], sizeof(int), q0-1, fp_xw1);
        //        }
        //        fseek(fp_xx, temp2*sizeof(int), SEEK_SET);
        //        fread(xx, sizeof(int), 1, fp_xx);
        //        fseek(fp_xy, temp2*sizeof(double), SEEK_SET);
        //        fread(xy, sizeof(double), 1, fp_xy);
        //        for (i=0; i<q0; i++) {
        //            yw[i] = 0;
        //        }
        //        for (i=0; i<q0*q0; i++) {
        //            ww[i] = 0;
        //        }
        //        temp1=q0-1;
        //        get_yw_ww(y, temp1, row, w_2th, yw, ww);
        //        get_wwi(ww, temp1);
        //
        //        get_pvalue_all(xx[0], xy[0], xw_temp, yw, ww, yy, temp1, row, t_value, pvalue_temp);
        //        for (j=1; j<q0; j++) {
        //            if(pvalue_temp[j] >0 && pvalue_temp[j] < possibleQTN_pvalue[j]){
        //                possibleQTN_pvalue[j] = pvalue_temp[j];
        //            }
        //            //        else {pvalue_temp[j] = 1;}
        //        }
        
        
        fseek(fp_p,0,SEEK_SET);
        fread(p_value, sizeof(double), n_marker, fp_p);
        
        for (i=0; i<q0-1; i++) {
            temp2 = top_min[i];
            p_value[temp2] = possibleQTN_pvalue[i+1];
        }
        
        fseek(fp_p,0,SEEK_SET);
        fwrite(p_value, sizeof(double), n_marker, fp_p);
        finish3 = clock();
        duration3 = (double)(finish3 - start3) / CLOCKS_PER_SEC;
        printf( "Time consumption of get pvalue in iteration %d = %f seconds\n", iteration+2, duration3);
        start4 = clock();
        /*get new possible QTN position */
        for (i=0; i < (q0-1); i++) {
            top_min_old[i] = top_min[i];
        }
        
        length_bin_min = modelSelection_new(fp_xy, fp_xx, fp_sumx, fp_a1, fp_a0, p_value, row, n_marker, yy, y, yw_0, bin_min_save, bon);
        top_min = (int*)realloc(top_min, length_bin_min*sizeof(int));
        for (i=0; i < length_bin_min; i++) {
            top_min[i] = bin_min_save[i];
            //                printf("%d, ", top_min[i]);
        }
        
        
        /*get new xw(bit) and pvalue */
        bin_selection = length_bin_min;
        top_min = (int*)realloc(top_min, bin_selection*sizeof(int));
        top_min_renew = (int*)realloc(top_min_renew, bin_selection*sizeof(int));
        for (i=0; i<bin_selection; i++) {
            for (j=0; j < (q0-1); j++) {
                if(top_min[i]==top_min_old[j]){
                    top_min[i] = -1;
                }
            }
        }
        
        indicator = 0;
        for (i=0; i<bin_selection; i++) {
            if(top_min[i]>0){
                top_min_renew[indicator] = top_min[i];//renew possible QTN genome-position for recaculate w1 and w0
                indicator++;
            }
        }
        
        q0 = q0 + indicator;
        top_min = (int*)realloc(top_min, q0*sizeof(int));
        
        for (i=0; i < (q0-1-indicator); i++) {
            top_min[i] = top_min_old[i];
        }
        
        top_min_old = (int*)realloc(top_min_old, q0*sizeof(int));
        for (i=0; i<indicator; i++) {
            top_min[q0-1-indicator+i] = top_min_renew[i];
        }
        
        printf("\nindicator=%d, q0=%d\n", indicator, q0-1);
        iteration++;
        printf("iteration %d successful!\n\n", iteration+1);
        
        for (i=0; i<q0-1; i++) {
            printf("%d, ", top_min[i]+1);
        }
        /*end second iteration here */
        finish4 = clock();
        duration4 = (double)(finish4 - start4) / CLOCKS_PER_SEC;
        //        printf( "Time consumption of model_selection in iteration %d = %f seconds\n", iteration+1, duration4);
        //    } while (indicator !=0 && iteration < max_loop-1 && indicator>(q0-1)*0.05);
    } while (indicator !=0 && iteration < max_loop-1);
    
    
    /* release and close everything*/
    fclose(fp_p);
    fclose(fp_a1);
    fclose(fp_a0);
    fclose(fp_xx);
    fclose(fp_xy);
    fclose(fp_xw);
    fclose(fp_xw1);
    fclose(fp_sumx);
    fclose(fp_xw_dou);
    
    /* remove all the temple files */
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xy");
    remove(fileName_temp);
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw");
    remove(fileName_temp);
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw1");
    remove(fileName_temp);
    
    free(xw_double);
    free(xw_temp);
    free(a1_temp);
    free(a0_temp);
    free(a1);
    free(a0);
    free(possibleQTN_pvalue);
    free(top_min);
    free(top_min_old);
    free(top_min_renew);
    free(w1);
    free(w0);
    free(ww);
    free(xw);
    free(xx);
    free(xy);
    free(t_value);
    free(p_value);
    free(w_2th);
    free(yw);
    free(pvalue_temp);
    free(bin_min_save);
    return 0;
}

#ifndef GBYE_NO_OPENCL
int gwas_gpu(char *input, int m, int max_loop, int *bin_selection_storage, int length_bin_selection, int bin_selection, int *bin_p, int *length_bin_p, double *bin_size, int length_bin_size, int *prior, int prior_index, int row, double *y, int n_marker, int *gm, int q0, double *w, int host, int device, int function_index, double cutoff_bon) {
    
    long start1, finish1, start2, finish2, start3, finish3, start4, finish4, duration1, duration2, duration3, duration4;
    start1 = time((time_t*)NULL);
    int i=0, j=0, k=0, temp1=0, temp2=0, n_row=0, n_residue=0, q0_1th=0, q0_2th=0;
    
    char fileName_temp[STRING_LEN];
    
    FILE *fp_a1=NULL, *fp_a0=NULL, *fp_xx=NULL, *fp_xy=NULL, *fp_p=NULL, *fp_sumx=NULL, *fp_xw_dou=NULL;
    ////////////////
    /*declare opencl variable*/
    cl_platform_id platform_id = NULL;
    cl_device_id device_id[20];
    cl_context context = NULL;
    cl_command_queue command_queue = NULL;
    
    cl_mem xx_mobj = NULL;
    cl_mem xy_mobj = NULL;
    cl_mem xw_double_mobj = NULL;
    cl_mem yw_mobj = NULL;
    cl_mem wwi_mobj = NULL;
    cl_mem p_value_mobj = NULL;
    cl_mem B21_mobj = NULL;
    cl_mem NeginvB22B21_mobj = NULL;
    cl_mem B21B21_mobj = NULL;
    cl_mem ixx_mobj = NULL;
    cl_mem rhs_mobj = NULL;
    cl_mem beta_mobj = NULL;
    cl_mem diag_ixx_mobj = NULL;
    cl_mem se_mobj = NULL;
    cl_mem t_value_mobj = NULL;
    cl_mem a1_mobj = NULL;
    cl_mem a0_mobj = NULL;
    cl_mem w1_mobj = NULL;
    cl_mem w0_mobj = NULL;
    cl_mem genotype_mobj = NULL;
    cl_mem y_mobj = NULL;
    cl_mem w_mobj = NULL;
    
    cl_program program_xw = NULL;
    cl_kernel kernel_xw = NULL;
    cl_program program_pvalue = NULL;
    cl_kernel kernel_pvalue = NULL;
    cl_program program_xw_xy = NULL;
    cl_kernel kernel_xw_xy = NULL;
    cl_program program_pvalue_1th = NULL;
    cl_kernel kernel_pvalue_1th = NULL;
    
    cl_uint ret_num_devices;
    cl_uint ret_num_platforms;
    cl_int ret;
    
    FILE *fp_xw_cl=NULL, *fp_pvalue_cl=NULL;
    size_t source_size_xw;
    char *source_str_xw;
    int MAX_SOURCE_SIZE=0x10000000;
    size_t source_size_pvalue;
    char *source_str_pvalue;
    int device_index=0;
    size_t global_item_size = m;
    size_t local_item_size = 1;
    
    source_str_xw = (char *)malloc(MAX_SOURCE_SIZE);
    source_str_pvalue = (char *)malloc(MAX_SOURCE_SIZE);
    /////////////////
    
    /*setting bin*/
    //    int limited = sqrt((double)row)/sqrt(log10((double)row))+1;
    //    if (bin_selection > limited) {
    //        bin_selection = limited;
    //    }
    if (bin_selection > length_bin_p[0]-1) {
        bin_selection = length_bin_p[0]-1;
    }
    /*set variable*/
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    n_residue = 128*(n_row-1);
    
    ///////////start here//////////////
    unsigned long long int *a1 = (unsigned long long int*)calloc(n_row*m, sizeof(unsigned long long int));
    unsigned long long int *a0 = (unsigned long long int*)calloc(n_row*m, sizeof(unsigned long long int));
    int *xx = (int*)calloc(m, sizeof(int));
    double *xy = (double*)calloc(n_marker, sizeof(double));
    double *xw_double = (double*)calloc(m*q0, sizeof(double));
    double *ww = (double*)calloc(q0*q0, sizeof(double));
    
    int *genotype = (int*)calloc(m*row, sizeof(int));
    double *yw = (double*)calloc(q0, sizeof(double));
    double yw_0=0;
    for (i=0; i< row; i++) {
        yw_0 += y[i];
    }
    double yy[1]={0};
    
    double *p_value = (double*)calloc(n_marker*(q0+1), sizeof(double));
    double *p_value_temp = (double*)calloc(m, sizeof(double));
    
    /* get yy, yw, ww, wwi */
    if(get_yy(y, row, yy)==0){
        printf("Get yy!");
    }
    else {
        printf("\nCannot get yy!");
    }
    if(get_yw_ww(y, q0, row, w, yw, ww)==0){
        printf("\nGet yw and ww!");
    }
    else {
        printf("\nCannot get yw and ww!");
    }
    if(get_wwi(ww, q0)==0){
        printf("\nGet wwi!\n");// ww convert to wwi
    }
    else {
        printf("\nCannot get wwi!\n");
        return -1;
    }
    
    /* set output files */
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".pre");
    if((fp_a1=fopen(fileName_temp,"rb"))==NULL){
        printf("The file pre can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".pos");
    if((fp_a0=fopen(fileName_temp,"rb"))==NULL){
        printf("The file pos can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".val");
    if((fp_xx=fopen(fileName_temp,"rb"))==NULL){
        printf("The file xx can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xy");
    if((fp_xy=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xy can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_Pvalue_iteration");
    if((fp_p=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file Pvalue_iteration can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_sumx");
    if((fp_sumx=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file sumx can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw_double");
    if((fp_xw_dou=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xw_double can't be created!\n");
        return -1;
    }
    
    int loop=0, n_loop=0, n_loop_residue=0;
    
    if (m!=0) {
        n_loop = n_marker/m;
        n_loop_residue = n_marker - m*n_loop;
    }
    ///////////
    //read kernel file
    fp_xw_cl = fopen("get_xw_xy.cl", "r");
    if (!fp_xw_cl) {
        fprintf(stderr, "Failed to load kernel of get_xw_xy.cl!\n");
        exit(1);
    }
    source_size_xw = fread(source_str_xw, 1, MAX_SOURCE_SIZE, fp_xw_cl);
    fclose(fp_xw_cl);
    fp_pvalue_cl = fopen("get_pvalue.cl", "r");
    if (!fp_pvalue_cl) {
        fprintf(stderr, "Failed to load kernel of get_pvalue.cl!\n");
        exit(1);
    }
    source_size_pvalue = fread(source_str_pvalue, 1, MAX_SOURCE_SIZE, fp_pvalue_cl);
    fclose(fp_pvalue_cl);
    
    /* Get Platform/Device Information*/
    ret = clGetPlatformIDs(1, &platform_id, &ret_num_platforms);
    if (host==1) {
        device_index=device;
        ret = clGetDeviceIDs(platform_id, CL_DEVICE_TYPE_CPU, 20, device_id, &ret_num_devices);
    }else if (host==0){
        device_index=device;
        ret = clGetDeviceIDs(platform_id, CL_DEVICE_TYPE_GPU, 20, device_id, &ret_num_devices);
    }
    /* Create OpenCL Context */
    context = clCreateContext(NULL, 1, &device_id[device_index], NULL, NULL, &ret);
    
    /* Create command queue */
    command_queue = clCreateCommandQueue(context, device_id[device_index], 0, &ret);
    
    /* Create Buffer Object */
    a1_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, n_row*m*sizeof(unsigned long int), NULL, &ret);
    a0_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, n_row*m*sizeof(unsigned long int), NULL, &ret);
    genotype_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, row*m*sizeof(int), NULL, &ret);
    y_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, row*sizeof(double), NULL, &ret);
    w_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, row*q0*sizeof(double), NULL, &ret);
    xw_double_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0*sizeof(double), NULL, &ret);
    xy_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*sizeof(double), NULL, &ret);
    xx_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*sizeof(int), NULL, &ret);
    yw_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, q0*sizeof(double), NULL, &ret);
    wwi_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, q0*q0*sizeof(double), NULL, &ret);
    B21_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0*sizeof(double), NULL, &ret);
    NeginvB22B21_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0*sizeof(double), NULL, &ret);
    B21B21_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0*q0*sizeof(double), NULL, &ret);
    ixx_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0+1)*(q0+1)*sizeof(double), NULL, &ret);
    rhs_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0+1)*sizeof(double), NULL, &ret);
    beta_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0+1)*sizeof(double), NULL, &ret);
    t_value_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*sizeof(double), NULL, &ret);
    p_value_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*sizeof(double), NULL, &ret);
    
    /* Create kernel program from source file*/
    program_xw_xy = clCreateProgramWithSource(context, 1, (const char **)&source_str_xw, (const size_t *)&source_size_xw, &ret);
    if (!program_xw_xy){
        printf("Error: Failed to create compute program of program_xw_xy!\n");
        return EXIT_FAILURE;
    }
    ret = clBuildProgram(program_xw_xy, 1, &device_id[device_index], NULL, NULL, NULL);
    if (ret != CL_SUCCESS){
        size_t len;
        char buffer[10824];
        
        printf("Error: Failed to build program executable!\n");
        clGetProgramBuildInfo(program_xw_xy, device_id[device_index], CL_PROGRAM_BUILD_LOG, sizeof(buffer), buffer, &len);
        printf("%s\n", buffer);
        exit(1);
    }
    program_pvalue_1th = clCreateProgramWithSource(context, 1, (const char **)&source_str_pvalue, (const size_t *)&source_size_pvalue, &ret);
    if (!program_pvalue_1th){
        printf("Error: Failed to create compute program of program_pvalue_1th!\n");
        return EXIT_FAILURE;
    }
    ret = clBuildProgram(program_pvalue_1th, 1, &device_id[device_index], NULL, NULL, NULL);
    if (ret != CL_SUCCESS){
        size_t len;
        char buffer[10824];
        
        printf("Error: Failed to build program executable!\n");
        clGetProgramBuildInfo(program_pvalue_1th, device_id[device_index], CL_PROGRAM_BUILD_LOG, sizeof(buffer), buffer, &len);
        printf("%s\n", buffer);
        exit(1);
    }
    
    /* Create data parallel OpenCL kernel */
    kernel_pvalue_1th = clCreateKernel(program_pvalue_1th, "get_pvalue", &ret);
    if (!kernel_pvalue_1th){
        printf("Error: Failed to create data parallel OpenCL kernel of kernel_pvalue_1th!\n");
        return EXIT_FAILURE;
    }
    /* Set OpenCL kernel arguments */
    ret = clSetKernelArg(kernel_pvalue_1th, 0, sizeof(cl_mem), (void *)&xx_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 1, sizeof(cl_mem), (void *)&xy_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 2, sizeof(cl_mem), (void *)&xw_double_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 3, sizeof(cl_mem), (void *)&yw_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 4, sizeof(cl_mem), (void *)&wwi_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 5, sizeof(double), (void *)&yy);
    ret = clSetKernelArg(kernel_pvalue_1th, 6, sizeof(int), (void *)&q0);
    ret = clSetKernelArg(kernel_pvalue_1th, 7, sizeof(int), (void *)&row);
    ret = clSetKernelArg(kernel_pvalue_1th, 8, sizeof(cl_mem), (void *)&p_value_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 9, sizeof(cl_mem), (void *)&B21_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 10, sizeof(cl_mem), (void *)&NeginvB22B21_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 11, sizeof(cl_mem), (void *)&B21B21_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 12, sizeof(cl_mem), (void *)&ixx_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 13, sizeof(cl_mem), (void *)&rhs_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 14, sizeof(cl_mem), (void *)&beta_mobj);
    ret = clSetKernelArg(kernel_pvalue_1th, 15, sizeof(cl_mem), (void *)&t_value_mobj);
    /* Create data parallel OpenCL kernel */
    kernel_xw_xy = clCreateKernel(program_xw_xy, "get_xw_xy", &ret);
    if (!kernel_xw_xy)
    {
        printf("Error: Failed to create data parallel OpenCL kernel of kernel_xw_xy!\n");
        return EXIT_FAILURE;
    }
    /* Set OpenCL kernel arguments */
    ret = clSetKernelArg(kernel_xw_xy, 0, sizeof(cl_mem), (void *)&a1_mobj);
    ret = clSetKernelArg(kernel_xw_xy, 1, sizeof(cl_mem), (void *)&a0_mobj);
    ret = clSetKernelArg(kernel_xw_xy, 2, sizeof(cl_mem), (void *)&genotype_mobj);
    ret = clSetKernelArg(kernel_xw_xy, 3, sizeof(cl_mem), (void *)&y_mobj);
    ret = clSetKernelArg(kernel_xw_xy, 4, sizeof(cl_mem), (void *)&w_mobj);
    ret = clSetKernelArg(kernel_xw_xy, 5, sizeof(int), (void *)&n_row);
    ret = clSetKernelArg(kernel_xw_xy, 6, sizeof(int), (void *)&q0);
    ret = clSetKernelArg(kernel_xw_xy, 7, sizeof(int), (void *)&row);
    ret = clSetKernelArg(kernel_xw_xy, 8, sizeof(cl_mem), (void *)&xw_double_mobj);
    ret = clSetKernelArg(kernel_xw_xy, 9, sizeof(cl_mem), (void *)&xy_mobj);
    ///////////
    
    /*start first iteration loop*/
    for (loop = 0; loop < n_loop; loop++) {
        fread(a1, sizeof(unsigned long long int), n_row*m, fp_a1);
        fread(a0, sizeof(unsigned long long int), n_row*m, fp_a0);
        fread(xx, sizeof(int), m, fp_xx);
        ///////////
        /* Execute OpenCL kernel as data parallel */
        ret = clEnqueueWriteBuffer(command_queue, a1_mobj, CL_TRUE, 0, n_row*m*sizeof(unsigned long int), a1, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, a0_mobj, CL_TRUE, 0, n_row*m*sizeof(unsigned long int), a0, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, w_mobj, CL_TRUE, 0, row*q0*sizeof(double), w, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, y_mobj, CL_TRUE, 0, row*sizeof(double), y, 0, NULL, NULL);
        ret = clEnqueueNDRangeKernel(command_queue, kernel_xw_xy, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
        /* Transfer result to host */
        ret = clEnqueueReadBuffer(command_queue, xw_double_mobj, CL_TRUE, 0, m*q0*sizeof(double), xw_double, 0, NULL, NULL);
        ret = clEnqueueReadBuffer(command_queue, xy_mobj, CL_TRUE, 0, m*sizeof(double), xy, 0, NULL, NULL);
        ///////////////
        fwrite(xy, sizeof(double), m, fp_xy);
        for (i = 0; i < m; i++) {
            fwrite(&xw_double[q0*i], sizeof(double), 1, fp_sumx);
            fwrite(&xw_double[q0*i+1], sizeof(double), q0-1, fp_xw_dou);
        }
        
        ////////////
        ret = clEnqueueWriteBuffer(command_queue, yw_mobj, CL_TRUE, 0, q0*sizeof(double), yw, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, wwi_mobj, CL_TRUE, 0, q0*q0*sizeof(double), ww, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, xx_mobj, CL_TRUE, 0, m*sizeof(int), xx, 0, NULL, NULL);
        /* Execute OpenCL kernel as data parallel */
        ret = clEnqueueNDRangeKernel(command_queue, kernel_pvalue_1th, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
        /* Transfer result to host */
        ret = clEnqueueReadBuffer(command_queue, p_value_mobj, CL_TRUE, 0, m*sizeof(double), p_value_temp, 0, NULL, NULL);
        /* get P value */
        for (i=0; i<m; i++) {
            if(p_value_temp[i] >= 0){
                p_value[i] = p_value_temp[i];
            }
            else {p_value[i] = 1;}
        }
        ///////////////
        fwrite(p_value, sizeof(double), m, fp_p);
    }
    if(n_loop_residue != 0){
        fread(a1, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a1);
        fread(a0, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a0);
        fread(xx, sizeof(int), n_loop_residue, fp_xx);
        
        ///////////
        global_item_size = n_loop_residue;
        /* Execute OpenCL kernel as data parallel */
        ret = clEnqueueWriteBuffer(command_queue, a1_mobj, CL_TRUE, 0, n_row*n_loop_residue*sizeof(unsigned long int), a1, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, a0_mobj, CL_TRUE, 0, n_row*n_loop_residue*sizeof(unsigned long int), a0, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, w_mobj, CL_TRUE, 0, row*q0*sizeof(double), w, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, y_mobj, CL_TRUE, 0, row*sizeof(double), y, 0, NULL, NULL);
        ret = clEnqueueNDRangeKernel(command_queue, kernel_xw_xy, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
        /* Transfer result to host */
        ret = clEnqueueReadBuffer(command_queue, xw_double_mobj, CL_TRUE, 0, n_loop_residue*q0*sizeof(double), xw_double, 0, NULL, NULL);
        ret = clEnqueueReadBuffer(command_queue, xy_mobj, CL_TRUE, 0, n_loop_residue*sizeof(double), xy, 0, NULL, NULL);
        ///////////////
        fwrite(xy, sizeof(double), n_loop_residue, fp_xy);
        for (i = 0; i < n_loop_residue; i++) {
            fwrite(&xw_double[q0*i], sizeof(double), 1, fp_sumx);
            fwrite(&xw_double[q0*i+1], sizeof(double), q0-1, fp_xw_dou);
        }
        
        ////////////
        ret = clEnqueueWriteBuffer(command_queue, yw_mobj, CL_TRUE, 0, q0*sizeof(double), yw, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, wwi_mobj, CL_TRUE, 0, q0*q0*sizeof(double), ww, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, xx_mobj, CL_TRUE, 0, n_loop_residue*sizeof(int), xx, 0, NULL, NULL);
        /* Execute OpenCL kernel as data parallel */
        ret = clEnqueueNDRangeKernel(command_queue, kernel_pvalue_1th, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
        /* Transfer result to host */
        ret = clEnqueueReadBuffer(command_queue, p_value_mobj, CL_TRUE, 0, n_loop_residue*sizeof(double), p_value_temp, 0, NULL, NULL);
        /* get P value */
        for (i=0; i<n_loop_residue; i++) {
            if(p_value_temp[i] >= 0){
                p_value[i] = p_value_temp[i];
            }
            else {p_value[i] = 1;}
        }
        ///////////////
        fwrite(p_value, sizeof(double), n_loop_residue, fp_p);
    }
    /* end loop */
    free(genotype);
    free(p_value_temp);
    /////////
    /* Finalization */
    ret = clFlush(command_queue);
    ret = clFinish(command_queue);
    ret = clReleaseCommandQueue(command_queue);
    ret = clReleaseContext(context);
    ret = clReleaseKernel(kernel_pvalue_1th);
    ret = clReleaseProgram(program_pvalue_1th);
    ret = clReleaseKernel(kernel_xw_xy);
    ret = clReleaseProgram(program_xw_xy);
    ret = clReleaseMemObject(xx_mobj);
    ret = clReleaseMemObject(xy_mobj);
    ret = clReleaseMemObject(a1_mobj);
    ret = clReleaseMemObject(a0_mobj);
    ret = clReleaseMemObject(xw_double_mobj);
    ret = clReleaseMemObject(yw_mobj);
    ret = clReleaseMemObject(wwi_mobj);
    ret = clReleaseMemObject(p_value_mobj);
    ret = clReleaseMemObject(B21_mobj);
    ret = clReleaseMemObject(NeginvB22B21_mobj);
    ret = clReleaseMemObject(B21B21_mobj);
    ret = clReleaseMemObject(ixx_mobj);
    ret = clReleaseMemObject(rhs_mobj);
    ret = clReleaseMemObject(beta_mobj);
    ret = clReleaseMemObject(t_value_mobj);
    ret = clReleaseMemObject(y_mobj);
    ret = clReleaseMemObject(w_mobj);
    ret = clReleaseMemObject(genotype_mobj);
    ///////////
    /* choose possible QTN */
    fseek(fp_p,0,SEEK_SET);
    fread(p_value, sizeof(double), n_marker, fp_p);
    finish1 = time((time_t*)NULL);
    duration1 = finish1 - start1;
    printf( "Time consumption of first get pvalue = %ld seconds\n", duration1);
    start2 = time((time_t*)NULL);
    if (prior_index > 0) {/*change pvalue of prior here*/
        for (i = 0; i < prior_index; i++) {
            temp1=prior[i]-1;
            p_value[temp1]=1e-100;
        }
    }
    
    ////////////////////
    int length_bin_min = 0;
    int *bin_min_save = (int*)calloc(n_marker, sizeof(int));
    unsigned long long int *w1 = (unsigned long long int*)calloc((size_t)(q0+1)*n_row, sizeof(unsigned long long int));
    unsigned long long int *w0 = (unsigned long long int*)calloc((size_t)(q0+1)*n_row, sizeof(unsigned long long int));
    double *w_2th = (double*)calloc(q0*row+1, sizeof(double));
    double bon=0.01/n_marker;
    
    start2 = time((time_t*)NULL);
    length_bin_min = modelSelection_new(fp_xy, fp_xx, fp_sumx, fp_a1, fp_a0, p_value, row, n_marker, yy, y, yw_0, bin_min_save, bon);
    finish2 = time((time_t*)NULL);
    duration2 = finish2 - start2;
    printf( "\nTime consumption of modelSelection_forward = %ld seconds\n", duration2);
    /*judge whether the power is big enough to continue*/
    temp2=0;
    for (i=0; i < length_bin_min; i++) {
        temp1=bin_min_save[i];
        if (p_value[temp1] < bon) {
            temp2++;
        }
    }
    if (temp2==0 || function_index==1) {
        free(source_str_pvalue);
        free(source_str_xw);
        fclose(fp_p);
        fclose(fp_a1);
        fclose(fp_a0);
        fclose(fp_xx);
        fclose(fp_xy);
        fclose(fp_sumx);
        fclose(fp_xw_dou);
        strcpy (fileName_temp,input);
        strcat (fileName_temp,"_xy");
        remove(fileName_temp);
        if (temp2==0) {
            printf("\nThe signal from LM is too weak!\n");
        }else {
            printf("\nGWAS is finished using Genral Linear Model!\n");
        }
        free(a1);
        free(a0);
        free(w1);
        free(w0);
        free(w_2th);
        free(ww);
        free(xx);
        free(xy);
        free(p_value);
        free(yw);
        free(bin_min_save);
        free(xw_double);
        /////////
        /* Finalization */
        ret = clReleaseMemObject(diag_ixx_mobj);
        ret = clReleaseMemObject(se_mobj);
        ret = clReleaseMemObject(w1_mobj);
        ret = clReleaseMemObject(w0_mobj);
        ///////////
        return 0;
    }
    /*end judge*/
    if (length_bin_min>bin_selection) {
        temp1=length_bin_min;
    }else {
        temp1=bin_selection;
    }
    int *top_min = (int*)calloc(temp1, sizeof(int));
    
    for (i=0; i < length_bin_min; i++) {
        top_min[i] = bin_min_save[i];
    }
    q0_1th = q0;
    q0 = length_bin_min+1;
    
    printf("\nindicator=0, q0=%d\n", q0-1);
    printf("iteration 1 successful!\n\n");
    for (i=0; i<q0-1; i++) {
        printf("%d, ", top_min[i]+1);
    }
    
    /*second iteration start*/
    int indicator = 0;
    
    int *xw = (int*)calloc(m*q0, sizeof(int));
    int *xw_temp = (int*)calloc(q0, sizeof(int));
    unsigned long long int *a1_temp = (unsigned long long int*)calloc(n_row, sizeof(unsigned long long int));
    unsigned long long int *a0_temp = (unsigned long long int*)calloc(n_row, sizeof(unsigned long long int));
    double *pvalue_temp = (double*)calloc(q0+1, sizeof(double));
    double *possibleQTN_pvalue = (double*)calloc(q0+1, sizeof(double));
    double *t_value = (double*)calloc(q0+1, sizeof(double));
    
    int *top_min_old = (int*)calloc(q0, sizeof(int));
    int *top_min_renew = (int*)calloc(q0, sizeof(int));
    
    
    FILE *fp_xw=NULL, *fp_xw1=NULL, *fp_temp1 = NULL, *fp_temp2 = NULL;
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw");
    if((fp_xw=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xw can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw1");
    if((fp_xw1=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xw can't be created!\n");
        return -1;
    }
    
    /////////////
    cl_mem xw_mobj = NULL;
    //read kernel file
    fp_xw_cl = fopen("get_xw.cl", "r");
    if (!fp_xw_cl) {
        fprintf(stderr, "Failed to load kernel of get_xw.cl!\n");
        exit(1);
    }
    source_size_xw = fread(source_str_xw, 1, MAX_SOURCE_SIZE, fp_xw_cl);
    fclose(fp_xw_cl);
    fp_pvalue_cl = fopen("get_pvalue_all.cl", "r");
    if (!fp_pvalue_cl) {
        fprintf(stderr, "Failed to load kernel get_pvalue_all.cl!\n");
        exit(1);
    }
    source_size_pvalue = fread(source_str_pvalue, 1, MAX_SOURCE_SIZE, fp_pvalue_cl);
    fclose(fp_pvalue_cl);
    
    /* Get Platform/Device Information*/
    ret = clGetPlatformIDs(1, &platform_id, &ret_num_platforms);
    if (host==1) {
        device_index=device;
        ret = clGetDeviceIDs(platform_id, CL_DEVICE_TYPE_CPU, 20, device_id, &ret_num_devices);
    }else if (host==0){
        device_index=device;
        ret = clGetDeviceIDs(platform_id, CL_DEVICE_TYPE_GPU, 20, device_id, &ret_num_devices);
    }
    
    /* Create OpenCL Context */
    context = clCreateContext(NULL, 1, &device_id[device_index], NULL, NULL, &ret);
    
    /* Create command queue */
    command_queue = clCreateCommandQueue(context, device_id[device_index], 0, &ret);
    
    /* Create Buffer Object */
    a1_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, n_row*m*sizeof(unsigned long long int), NULL, &ret);
    a0_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, n_row*m*sizeof(unsigned long long int), NULL, &ret);
    xx_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*sizeof(int), NULL, &ret);
    xy_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*sizeof(double), NULL, &ret);
    
    /* Create kernel program from source file*/
    program_pvalue = clCreateProgramWithSource(context, 1, (const char **)&source_str_pvalue, (const size_t *)&source_size_pvalue, &ret);
    if (!program_pvalue)
    {
        printf("Error: Failed to create compute program!\n");
        return EXIT_FAILURE;
    }
    ret = clBuildProgram(program_pvalue, 1, &device_id[device_index], NULL, NULL, NULL);
    if (ret != CL_SUCCESS)
    {
        size_t len;
        char buffer[10824];
        
        printf("Error: Failed to build program executable!\n");
        clGetProgramBuildInfo(program_pvalue, device_id[device_index], CL_PROGRAM_BUILD_LOG, sizeof(buffer), buffer, &len);
        printf("%s\n", buffer);
        exit(1);
    }
    /* Create data parallel OpenCL kernel */
    kernel_pvalue = clCreateKernel(program_pvalue, "get_pvalue_all", &ret);
    if (!kernel_pvalue)
    {
        printf("Error: Failed to create compute program!\n");
        return EXIT_FAILURE;
    }
    /* Set OpenCL kernel arguments */
    ret = clSetKernelArg(kernel_pvalue, 0, sizeof(cl_mem), (void *)&xx_mobj);
    ret = clSetKernelArg(kernel_pvalue, 1, sizeof(cl_mem), (void *)&xy_mobj);
    
    /* Create kernel program from source file*/
    program_xw = clCreateProgramWithSource(context, 1, (const char **)&source_str_xw, (const size_t *)&source_size_xw, &ret);
    if (!program_xw)
    {
        printf("Error: Failed to create compute program!\n");
        return EXIT_FAILURE;
    }
    ret = clBuildProgram(program_xw, 1, &device_id[device_index], NULL, NULL, NULL);
    if (ret != CL_SUCCESS)
    {
        size_t len;
        char buffer[10824];
        
        printf("Error: Failed to build program executable!\n");
        clGetProgramBuildInfo(program_xw, device_id[device_index], CL_PROGRAM_BUILD_LOG, sizeof(buffer), buffer, &len);
        printf("%s\n", buffer);
        exit(1);
    }
    /* Create data parallel OpenCL kernel */
    kernel_xw = clCreateKernel(program_xw, "get_xw", &ret);
    if (!kernel_xw)
    {
        printf("Error: Failed to create compute program!\n");
        return EXIT_FAILURE;
    }
    /* Set OpenCL kernel arguments */
    ret = clSetKernelArg(kernel_xw, 0, sizeof(cl_mem), (void *)&a1_mobj);
    ret = clSetKernelArg(kernel_xw, 1, sizeof(cl_mem), (void *)&a0_mobj);
    ret = clSetKernelArg(kernel_xw, 2, sizeof(cl_mem), (void *)&w1_mobj);
    ret = clSetKernelArg(kernel_xw, 3, sizeof(cl_mem), (void *)&w0_mobj);
    ret = clSetKernelArg(kernel_xw, 4, sizeof(int), (void *)&n_row);
    ret = clSetKernelArg(kernel_xw, 5, sizeof(int), (void *)&q0);
    ret = clSetKernelArg(kernel_xw, 6, sizeof(cl_mem), (void *)&xw_mobj);
    
    ////////////////
    
    /*start iteration loop*/
    int iteration = 0;
    bon=cutoff_bon/n_marker;
    //    bon=0.01;
    printf("\ncutoff_pvalue is %e\n",bon);
    do{
        q0_2th=q0;
        if (function_index == 3){
            q0_2th = q0+q0_1th-1;
        }
        
        start3 = time((time_t*)NULL);
        w1 = (unsigned long long int*)realloc(w1, q0*n_row*sizeof(unsigned long long int));
        w0 = (unsigned long long int*)realloc(w0, q0*n_row*sizeof(unsigned long long int));
        xw = (int*)realloc(xw, m*q0*sizeof(int));
        xw_temp = (int*)realloc(xw_temp, m*q0*sizeof(int));
        possibleQTN_pvalue = (double*)realloc(possibleQTN_pvalue, (q0+1)*sizeof(double));
        t_value = (double*)realloc(t_value, (q0+1)*sizeof(double));
        pvalue_temp = (double*)realloc(pvalue_temp, m*(q0+1)*sizeof(double));
        p_value = (double*)realloc(p_value, m*sizeof(double));
        w_2th = (double*)realloc(w_2th, (q0*row+1)*sizeof(double));
        yw = (double*)realloc(yw, q0*sizeof(double));
        ww = (double*)realloc(ww, q0*q0*sizeof(double));
        
        ///////////////////
        w1_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, n_row*q0*sizeof(unsigned long long int), NULL, &ret);
        w0_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, n_row*q0*sizeof(unsigned long long int), NULL, &ret);
        xw_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0*sizeof(int), NULL, &ret);
        yw_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, q0_2th*sizeof(double), NULL, &ret);
        wwi_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, q0_2th*q0_2th*sizeof(double), NULL, &ret);
        p_value_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0_2th+1)*sizeof(double), NULL, &ret);
        B21_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0_2th*sizeof(double), NULL, &ret);
        NeginvB22B21_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0_2th*sizeof(double), NULL, &ret);
        B21B21_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0_2th*q0_2th*sizeof(double), NULL, &ret);
        ixx_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0_2th+1)*(q0_2th+1)*sizeof(double), NULL, &ret);
        rhs_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0_2th+1)*sizeof(double), NULL, &ret);
        beta_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0_2th+1)*sizeof(double), NULL, &ret);
        diag_ixx_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0_2th+1)*sizeof(double), NULL, &ret);
        se_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0_2th+1)*sizeof(double), NULL, &ret);
        t_value_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*(q0_2th+1)*sizeof(double), NULL, &ret);
        xw_double_mobj = clCreateBuffer(context, CL_MEM_READ_WRITE, m*q0_2th*sizeof(double), NULL, &ret);
        
        ret = clSetKernelArg(kernel_pvalue, 2, sizeof(cl_mem), (void *)&xw_double_mobj);
        ret = clSetKernelArg(kernel_pvalue, 3, sizeof(cl_mem), (void *)&yw_mobj);
        ret = clSetKernelArg(kernel_pvalue, 4, sizeof(cl_mem), (void *)&wwi_mobj);
        ret = clSetKernelArg(kernel_pvalue, 5, sizeof(double), (void *)&yy);
        ret = clSetKernelArg(kernel_pvalue, 6, sizeof(int), (void *)&q0_2th);
        ret = clSetKernelArg(kernel_pvalue, 7, sizeof(int), (void *)&row);
        ret = clSetKernelArg(kernel_pvalue, 8, sizeof(cl_mem), (void *)&p_value_mobj);
        ret = clSetKernelArg(kernel_pvalue, 9, sizeof(cl_mem), (void *)&B21_mobj);
        ret = clSetKernelArg(kernel_pvalue, 10, sizeof(cl_mem), (void *)&NeginvB22B21_mobj);
        ret = clSetKernelArg(kernel_pvalue, 11, sizeof(cl_mem), (void *)&B21B21_mobj);
        ret = clSetKernelArg(kernel_pvalue, 12, sizeof(cl_mem), (void *)&ixx_mobj);
        ret = clSetKernelArg(kernel_pvalue, 13, sizeof(cl_mem), (void *)&rhs_mobj);
        ret = clSetKernelArg(kernel_pvalue, 14, sizeof(cl_mem), (void *)&beta_mobj);
        ret = clSetKernelArg(kernel_pvalue, 15, sizeof(cl_mem), (void *)&diag_ixx_mobj);
        ret = clSetKernelArg(kernel_pvalue, 16, sizeof(cl_mem), (void *)&se_mobj);
        ret = clSetKernelArg(kernel_pvalue, 17, sizeof(cl_mem), (void *)&t_value_mobj);
        
        ret = clSetKernelArg(kernel_xw, 2, sizeof(cl_mem), (void *)&w1_mobj);
        ret = clSetKernelArg(kernel_xw, 3, sizeof(cl_mem), (void *)&w0_mobj);
        ret = clSetKernelArg(kernel_xw, 4, sizeof(int), (void *)&n_row);
        ret = clSetKernelArg(kernel_xw, 5, sizeof(int), (void *)&q0);
        ret = clSetKernelArg(kernel_xw, 6, sizeof(cl_mem), (void *)&xw_mobj);
        ////////////
        
        
        /*get w1 and w0 (bit)*/
        fseek(fp_p, 0, SEEK_SET);
        for (i = 0; i < q0+1; i++) {
            possibleQTN_pvalue[i] = 1;
        }
        for (i = 0; i < n_row; i++) {
            w1[i] = 0;
            w0[i] = 0xFFFFFFFFFFFFFFFF;
        }
        for (i = 0; i < (q0-1); i++) {
            temp1 = top_min[i]*n_row;
            temp2 = (i+1)*n_row;
            fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
            fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
            fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
            fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
        }
        for (k=0; k<q0; k++) {
            temp1 = k*n_row;
            temp2 = k*row;
            for (j=0; j<n_row-1; j++) {
                for (i=63; i > -1; i--) {
                    w_2th[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                    w1[temp1+j] >>= 1;
                    w0[temp1+j] >>= 1;
                }
            }
            if ((row/64 * 64) == row){
                j = n_row-1;
                for (i=63; i > -1; i--) {
                    w_2th[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                    w1[temp1+j] >>= 1;
                    w0[temp1+j] >>= 1;
                }
            }
            else {
                j = n_row-1;
                for (i=row-64*(n_row-1)-1; i > -1; i--) {
                    w_2th[temp2+64*j+i] = (w1[temp1+j] & 1)*2 + (w0[temp1+j] & 1);
                    w1[temp1+j] >>= 1;
                    w0[temp1+j] >>= 1;
                }
            }
        }
        
        /*add w of 1th iteration into w_2th*/
        if (function_index == 3){
            w_2th = (double*)realloc(w_2th, (q0_2th*row+1)*sizeof(double));
            yw = (double*)realloc(yw, q0_2th*sizeof(double));
            ww = (double*)realloc(ww, q0_2th*q0_2th*sizeof(double));
            t_value = (double*)realloc(t_value, (q0_2th+1)*sizeof(double));
            pvalue_temp = (double*)realloc(pvalue_temp, (q0_2th+1)*m*sizeof(double));
            xw_double = (double*)realloc(xw_double, q0_2th*m*sizeof(double));
            for (i=0; i<q0_1th-1; i++) {
                for (j=0; j<row; j++) {
                    w_2th[q0*row+i*row+j] = w[row*(i+1)+j];
                }
            }
        }
        
        /*get yw, ww, wwi*/
        for (i=0; i<q0_2th; i++) {
            yw[i] = 0;
        }
        for (i=0; i<q0_2th*q0_2th; i++) {
            ww[i] = 0;
        }
        if(get_yw_ww(y, q0_2th, row, w_2th, yw, ww)==0){
            printf("\nGet yw and ww!\n");
        }
        else {
            printf("\nCannot get yw and ww!");
        }
        
        if(get_wwi(ww, q0_2th)==0){
            printf("Get wwi!\n");// ww convert to wwi
            
        }
        else {
            printf("Cannot get wwi!");
            return -1;
        }
        
        /*get xw(bit) and pvalue */
        fseek(fp_a1, 0, SEEK_SET);
        fseek(fp_a0, 0, SEEK_SET);
        fseek(fp_xx, 0, SEEK_SET);
        fseek(fp_xy, 0, SEEK_SET);
        fseek(fp_xw_dou, 0, SEEK_SET);
        
        //////////
        ret = clEnqueueWriteBuffer(command_queue, yw_mobj, CL_TRUE, 0, q0_2th*sizeof(double), yw, 0, NULL, NULL);
        ret = clEnqueueWriteBuffer(command_queue, wwi_mobj, CL_TRUE, 0, q0_2th*q0_2th*sizeof(double), ww, 0, NULL, NULL);
        //////////
        
        if(indicator == 0){
            for (i = 0; i < n_row; i++) {
                w1[i] = 0;
                w0[i] = 0xFFFFFFFFFFFFFFFF;
            }
            for (i = 0; i < q0-1; i++) {
                temp1 = top_min[i]*n_row;
                temp2 = (i+1)*n_row;
                fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
                fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
                fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
                fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
            }
            fseek(fp_a1, 0, SEEK_SET);
            fseek(fp_a0, 0, SEEK_SET);
            
            ///////////
            ret = clEnqueueWriteBuffer(command_queue, w1_mobj, CL_TRUE, 0, n_row*q0*sizeof(unsigned long long int), w1, 0, NULL, NULL);
            ret = clEnqueueWriteBuffer(command_queue, w0_mobj, CL_TRUE, 0, n_row*q0*sizeof(unsigned long long int), w0, 0, NULL, NULL);
            global_item_size = m;
            ////////////
            
            for (loop = 0; loop < n_loop; loop++) {
                fread(a1, sizeof(unsigned long long int), n_row*m, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row*m, fp_a0);
                fread(xx, sizeof(int), m, fp_xx);
                fread(xy, sizeof(double), m, fp_xy);
                
                /////////////
                ret = clEnqueueWriteBuffer(command_queue, a1_mobj, CL_TRUE, 0, n_row*m*sizeof(unsigned long long int), a1, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, a0_mobj, CL_TRUE, 0, n_row*m*sizeof(unsigned long long int), a0, 0, NULL, NULL);
                ret = clEnqueueNDRangeKernel(command_queue, kernel_xw, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
                /* Transfer result to host */
                ret = clEnqueueReadBuffer(command_queue, xw_mobj, CL_TRUE, 0, m*q0*sizeof(int), xw, 0, NULL, NULL);
                /////////////
                
                fwrite(xw, sizeof(int), m*q0, fp_xw);
                
                for (i=0; i<m; i++) {
                    for (j=0; j<q0; j++) {
                        xw_double[i*q0_2th+j]=xw[i*q0+j];
                    }
                    if (function_index == 3)
                        fread(&xw_double[i*q0_2th+j], sizeof(double), q0_1th-1, fp_xw_dou);
                    
                }
                
                //////////////
                /* Copy input data to the memory buffer */
                ret = clEnqueueWriteBuffer(command_queue, xw_double_mobj, CL_TRUE, 0, m*q0_2th*sizeof(double), xw_double, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, xx_mobj, CL_TRUE, 0, m*sizeof(int), xx, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, xy_mobj, CL_TRUE, 0, m*sizeof(double), xy, 0, NULL, NULL);
                
                /* Execute OpenCL kernel as data parallel */
                ret = clEnqueueNDRangeKernel(command_queue, kernel_pvalue, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
                /* Transfer result to host */
                ret = clEnqueueReadBuffer(command_queue, p_value_mobj, CL_TRUE, 0, m*(q0_2th+1)*sizeof(double), pvalue_temp, 0, NULL, NULL);
                /////////////////
                
                /////////////////
                for (i=0; i<m; i++) {
                    for (j=0; j<q0; j++) {
                        if (m*loop+i == top_min[j]) {//modified in gwas_gpu
                            for (k=1; k<q0; k++) {
                                pvalue_temp[i*(q0_2th+1)+k] = 1;
                            }
                        }
                    }
                    for (j=1; j<q0; j++) {
                        if(pvalue_temp[i*(q0_2th+1)+j] > 0 && pvalue_temp[i*(q0_2th+1)+j] < possibleQTN_pvalue[j]){
                            possibleQTN_pvalue[j] = pvalue_temp[i*(q0_2th+1)+j];
                        }
                    }
                    if (pvalue_temp[i*(q0_2th+1)+q0_2th] >= 0) {
                        p_value[i] = pvalue_temp[i*(q0_2th+1)+q0_2th];
                    }
                    else {p_value[i] = 1;}
                }
                /////////////////
                fwrite(p_value, sizeof(double), m, fp_p);
            }
            
            if(n_loop_residue != 0){
                fread(a1, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a0);
                fread(xx, sizeof(int), n_loop_residue, fp_xx);
                fread(xy, sizeof(double), n_loop_residue, fp_xy);
                
                /////////////////
                global_item_size = n_loop_residue;
                /* Execute OpenCL kernel as data parallel */
                ret = clEnqueueWriteBuffer(command_queue, a1_mobj, CL_TRUE, 0, n_row*n_loop_residue*sizeof(unsigned long long int), a1, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, a0_mobj, CL_TRUE, 0, n_row*n_loop_residue*sizeof(unsigned long long int), a0, 0, NULL, NULL);
                ret = clEnqueueNDRangeKernel(command_queue, kernel_xw, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
                /* Transfer result to host */
                ret = clEnqueueReadBuffer(command_queue, xw_mobj, CL_TRUE, 0, n_loop_residue*q0*sizeof(int), xw, 0, NULL, NULL);
                /////////////////
                fwrite(xw, sizeof(int), n_loop_residue*q0, fp_xw);
                for (i=0; i<n_loop_residue; i++) {
                    for (j=0; j<q0; j++) {
                        xw_double[i*q0_2th+j]=xw[i*q0+j];
                    }
                    if (function_index == 3)
                        fread(&xw_double[i*q0_2th+j], sizeof(double), q0_1th-1, fp_xw_dou);
                }
                /////////////////
                /* Copy input data to the memory buffer */
                ret = clEnqueueWriteBuffer(command_queue, xw_double_mobj, CL_TRUE, 0, n_loop_residue*q0_2th*sizeof(double), xw_double, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, xx_mobj, CL_TRUE, 0, n_loop_residue*sizeof(int), xx, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, xy_mobj, CL_TRUE, 0, n_loop_residue*sizeof(double), xy, 0, NULL, NULL);
                /* Execute OpenCL kernel as data parallel */
                ret = clEnqueueNDRangeKernel(command_queue, kernel_pvalue, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
                /* Transfer result to host */
                ret = clEnqueueReadBuffer(command_queue, p_value_mobj, CL_TRUE, 0, n_loop_residue*(q0_2th+1)*sizeof(double), pvalue_temp, 0, NULL, NULL);
                for (i=0; i<n_loop_residue; i++) {
                    for (j=0; j<q0; j++) {
                        if (m*loop+i == top_min[j]) {
                            for (k=1; k<q0; k++) {
                                pvalue_temp[i*(q0_2th+1)+k] = 1;
                            }
                        }
                    }
                    for (j=1; j<q0; j++) {
                        if(pvalue_temp[i*(q0_2th+1)+j] >= 0 && pvalue_temp[i*(q0_2th+1)+j] < possibleQTN_pvalue[j]){
                            possibleQTN_pvalue[j] = pvalue_temp[i*(q0_2th+1)+j];
                        }
                    }
                    if (pvalue_temp[i*(q0_2th+1)+q0_2th] >= 0) {
                        p_value[i] = pvalue_temp[i*(q0_2th+1)+q0_2th];
                    }
                    else {p_value[i] = 1;}
                }
                /////////////////
                fwrite(p_value, sizeof(double), n_loop_residue, fp_p);
            }
        }
        
        if(indicator != 0) {
            if (iteration/2 *2 != iteration) {
                fp_temp1 = fp_xw;
                fp_temp2 = fp_xw1;
                fseek(fp_xw, 0, SEEK_SET);
                fseek(fp_xw1, 0, SEEK_SET);
            }
            else {
                fp_temp1 = fp_xw1;
                fp_temp2 = fp_xw;
                fseek(fp_xw1, 0, SEEK_SET);
                fseek(fp_xw, 0, SEEK_SET);
            }
            
            for (i = 0; i < indicator; i++) {
                temp1 = top_min_renew[i]*n_row;
                temp2 = i*n_row;
                fseek(fp_a1, temp1*sizeof(unsigned long long int), SEEK_SET);
                fseek(fp_a0, temp1*sizeof(unsigned long long int), SEEK_SET);
                fread(&w1[temp2], sizeof(unsigned long long int), n_row, fp_a1);
                fread(&w0[temp2], sizeof(unsigned long long int), n_row, fp_a0);
            }
            
            fseek(fp_a1, 0, SEEK_SET);
            fseek(fp_a0, 0, SEEK_SET);
            
            ///////////
            ret = clSetKernelArg(kernel_xw, 5, sizeof(int), (void *)&indicator);
            ret = clEnqueueWriteBuffer(command_queue, w1_mobj, CL_TRUE, 0, n_row*indicator*sizeof(unsigned long long int), w1, 0, NULL, NULL);
            ret = clEnqueueWriteBuffer(command_queue, w0_mobj, CL_TRUE, 0, n_row*indicator*sizeof(unsigned long long int), w0, 0, NULL, NULL);
            global_item_size = m;
            ///////////
            for (loop = 0; loop < n_loop; loop++) {
                fread(a1, sizeof(unsigned long long int), n_row*m, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row*m, fp_a0);
                fread(xx, sizeof(int), m, fp_xx);
                fread(xy, sizeof(double), m, fp_xy);
                ///////////
                /* Execute OpenCL kernel as data parallel */
                ret = clEnqueueWriteBuffer(command_queue, a1_mobj, CL_TRUE, 0, n_row*m*sizeof(unsigned long long int), a1, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, a0_mobj, CL_TRUE, 0, n_row*m*sizeof(unsigned long long int), a0, 0, NULL, NULL);
                ret = clEnqueueNDRangeKernel(command_queue, kernel_xw, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
                /* Transfer result to host */
                ret = clEnqueueReadBuffer(command_queue, xw_mobj, CL_TRUE, 0, m*indicator*sizeof(int), xw_temp, 0, NULL, NULL);
                for (j=0; j<m; j++) {
                    fread(&xw[j*q0], sizeof(int), (q0-indicator), fp_temp1);
                    temp1 = j*indicator;
                    for (i=0; i<indicator; i++) {
                        temp2 = (j+1)*q0-indicator+i;
                        xw[temp2] = xw_temp[temp1+i];
                    }
                }
                ///////////
                fwrite(xw, sizeof(int), m*q0, fp_temp2);
                for (i=0; i<m; i++) {
                    for (j=0; j<q0; j++) {
                        xw_double[i*q0_2th+j]=xw[i*q0+j];
                    }
                    if (function_index == 3)
                        fread(&xw_double[i*q0_2th+j], sizeof(double), q0_1th-1, fp_xw_dou);
                }
                
                ///////////
                /* Copy input data to the memory buffer */
                ret = clEnqueueWriteBuffer(command_queue, xx_mobj, CL_TRUE, 0, m*sizeof(int), xx, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, xy_mobj, CL_TRUE, 0, m*sizeof(double), xy, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, xw_double_mobj, CL_TRUE, 0, m*q0_2th*sizeof(double), xw_double, 0, NULL, NULL);
                /* Execute OpenCL kernel as data parallel */
                ret = clEnqueueNDRangeKernel(command_queue, kernel_pvalue, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
                /* Transfer result to host */
                ret = clEnqueueReadBuffer(command_queue, p_value_mobj, CL_TRUE, 0, m*(q0_2th+1)*sizeof(double), pvalue_temp, 0, NULL, NULL);
                
                for (i=0; i<m; i++) {
                    for (j=0; j<q0; j++) {
                        if (m*loop+i == top_min[j]) {
                            for (k=1; k<q0; k++) {
                                pvalue_temp[i*(q0_2th+1)+k] = 1;
                            }
                        }
                    }
                    for (j=1; j<q0; j++) {
                        if(pvalue_temp[i*(q0_2th+1)+j] > 0 && pvalue_temp[i*(q0_2th+1)+j] < possibleQTN_pvalue[j]){
                            possibleQTN_pvalue[j] = pvalue_temp[i*(q0_2th+1)+j];
                        }
                    }
                    if (pvalue_temp[i*(q0_2th+1)+q0_2th] >= 0) {
                        p_value[i] = pvalue_temp[i*(q0_2th+1)+q0_2th];
                    }
                    else {p_value[i] = 1;}
                }
                
                ///////////
                fwrite(p_value, sizeof(double), m, fp_p);
            }
            
            if(n_loop_residue != 0){
                fread(a1, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row*n_loop_residue, fp_a0);
                fread(xx, sizeof(int), n_loop_residue, fp_xx);
                fread(xy, sizeof(double), n_loop_residue, fp_xy);
                
                ///////////
                global_item_size = n_loop_residue;
                /* Execute OpenCL kernel as data parallel */
                ret = clEnqueueWriteBuffer(command_queue, a1_mobj, CL_TRUE, 0, n_row*n_loop_residue*sizeof(unsigned long long int), a1, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, a0_mobj, CL_TRUE, 0, n_row*n_loop_residue*sizeof(unsigned long long int), a0, 0, NULL, NULL);
                ret = clEnqueueNDRangeKernel(command_queue, kernel_xw, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
                /* Transfer result to host */
                ret = clEnqueueReadBuffer(command_queue, xw_mobj, CL_TRUE, 0, n_loop_residue*indicator*sizeof(int), xw_temp, 0, NULL, NULL);
                for (j=0; j<n_loop_residue; j++) {
                    fread(&xw[j*q0], sizeof(int), (q0-indicator), fp_temp1);
                    temp1 = j*indicator;
                    for (i=0; i<indicator; i++) {
                        temp2 = (j+1)*q0-indicator+i;
                        xw[temp2] = xw_temp[temp1+i];
                    }
                }
                ///////////
                fwrite(xw, sizeof(int), n_loop_residue*q0, fp_temp2);
                for (i=0; i<n_loop_residue; i++) {
                    for (j=0; j<q0; j++) {
                        xw_double[i*q0_2th+j]=xw[i*q0+j];
                    }
                    if (function_index == 3)
                        fread(&xw_double[i*q0_2th+j], sizeof(double), q0_1th-1, fp_xw_dou);
                }
                ///////////
                
                /* Copy input data to the memory buffer */
                ret = clEnqueueWriteBuffer(command_queue, xx_mobj, CL_TRUE, 0, n_loop_residue*sizeof(int), xx, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, xy_mobj, CL_TRUE, 0, n_loop_residue*sizeof(double), xy, 0, NULL, NULL);
                ret = clEnqueueWriteBuffer(command_queue, xw_double_mobj, CL_TRUE, 0, n_loop_residue*q0_2th*sizeof(double), xw_double, 0, NULL, NULL);
                /* Execute OpenCL kernel as data parallel */
                ret = clEnqueueNDRangeKernel(command_queue, kernel_pvalue, 1, NULL, &global_item_size, &local_item_size, 0, NULL, NULL);
                /* Transfer result to host */
                ret = clEnqueueReadBuffer(command_queue, p_value_mobj, CL_TRUE, 0, n_loop_residue*(q0_2th+1)*sizeof(double), pvalue_temp, 0, NULL, NULL);
                for (i=0; i<n_loop_residue; i++) {
                    for (j=0; j<q0; j++) {
                        if (m*loop+i == top_min[j]) {
                            for (k=1; k<q0; k++) {
                                pvalue_temp[i*(q0_2th+1)+k] = 1;
                            }
                        }
                    }
                    for (j=1; j<q0; j++) {
                        if(pvalue_temp[i*(q0_2th+1)+j] > 0 && pvalue_temp[i*(q0_2th+1)+j] < possibleQTN_pvalue[j]){
                            possibleQTN_pvalue[j] = pvalue_temp[i*(q0_2th+1)+j];
                        }
                    }
                    if (pvalue_temp[i*(q0_2th+1)+q0_2th] >= 0) {
                        p_value[i] = pvalue_temp[i*(q0_2th+1)+q0_2th];
                    }
                    else {p_value[i] = 1;}
                }
                ///////////
                fwrite(p_value, sizeof(double), n_loop_residue, fp_p);
            }
        }
        
        /*get pvalue of covariance (this part is useless) */
        p_value = (double*)realloc(p_value, (n_marker+1)*sizeof(double));
        
        //        temp1 = top_min[q0-2]*q0;
        //        temp2 = top_min[q0-2];
        //        if (iteration==0 || iteration/2 *2 == iteration) {
        //            fseek(fp_xw, temp1*sizeof(int), SEEK_SET);
        //            fread(&xw_temp[0], sizeof(int), q0-1, fp_xw);
        //        }
        //        if (iteration/2 *2 != iteration) {
        //            fseek(fp_xw1, temp1*sizeof(int), SEEK_SET);
        //            fread(&xw_temp[0], sizeof(int), q0-1, fp_xw1);
        //        }
        //        fseek(fp_xx, temp2*sizeof(int), SEEK_SET);
        //        fread(xx, sizeof(int), 1, fp_xx);
        //        fseek(fp_xy, temp2*sizeof(double), SEEK_SET);
        //        fread(xy, sizeof(double), 1, fp_xy);
        //        for (i=0; i<q0; i++) {
        //            yw[i] = 0;
        //        }
        //        for (i=0; i<q0*q0; i++) {
        //            ww[i] = 0;
        //        }
        //        temp1=q0-1;
        //        get_yw_ww(y, temp1, row, w_2th, yw, ww);
        //        get_wwi(ww, temp1);
        //
        //        get_pvalue_all(xx[0], xy[0], xw_temp, yw, ww, yy, temp1, row, t_value, pvalue_temp);
        //        for (j=1; j<q0; j++) {
        //            if(pvalue_temp[j] >0 && pvalue_temp[j] < possibleQTN_pvalue[j]){
        //                possibleQTN_pvalue[j] = pvalue_temp[j];
        //            }
        //            //        else {pvalue_temp[j] = 1;}
        //        }
        
        
        fseek(fp_p,0,SEEK_SET);
        fread(p_value, sizeof(double), n_marker, fp_p);
        
        for (i=0; i<q0-1; i++) {
            temp2 = top_min[i];
            p_value[temp2] = possibleQTN_pvalue[i+1];
        }
        
        fseek(fp_p,0,SEEK_SET);
        fwrite(p_value, sizeof(double), n_marker, fp_p);
        finish3 = time((time_t*)NULL);
        duration3 = finish3 - start3;
        printf( "Time consumption of get pvalue in iteration %d = %ld seconds\n", iteration+2, duration3);
        start4 = time((time_t*)NULL);
        /*get new possible QTN position */
        for (i=0; i < (q0-1); i++) {
            top_min_old[i] = top_min[i];
        }
        
        length_bin_min = modelSelection_new(fp_xy, fp_xx, fp_sumx, fp_a1, fp_a0, p_value, row, n_marker, yy, y, yw_0, bin_min_save, bon);
        
        top_min = (int*)realloc(top_min, length_bin_min*sizeof(int));
        for (i=0; i < length_bin_min; i++) {
            top_min[i] = bin_min_save[i];
            //                printf("%d, ", top_min[i]);
        }
        
        
        /*get new xw(bit) and pvalue */
        bin_selection = length_bin_min;
        
        top_min = (int*)realloc(top_min, bin_selection*sizeof(int));
        top_min_renew = (int*)realloc(top_min_renew, bin_selection*sizeof(int));
        for (i=0; i<bin_selection; i++) {
            for (j=0; j < (q0-1); j++) {
                if(top_min[i]==top_min_old[j]){
                    top_min[i] = -1;
                }
            }
        }
        
        indicator = 0;
        for (i=0; i<bin_selection; i++) {
            if(top_min[i]>0){
                top_min_renew[indicator] = top_min[i];//renew possible QTN genome-position for recaculate w1 and w0
                indicator++;
            }
        }
        
        q0 = q0 + indicator;
        top_min = (int*)realloc(top_min, q0*sizeof(int));
        
        for (i=0; i < (q0-1-indicator); i++) {
            top_min[i] = top_min_old[i];
        }
        
        top_min_old = (int*)realloc(top_min_old, q0*sizeof(int));
        for (i=0; i<indicator; i++) {
            top_min[q0-1-indicator+i] = top_min_renew[i];
        }
        
        printf("\nindicator=%d, q0=%d\n", indicator, q0-1);
        iteration++;
        printf("iteration %d successful!\n\n", iteration+1);
        
        for (i=0; i<q0-1; i++) {
            printf("%d, ", top_min[i]+1);
        }
        /*end second iteration here */
        /////////////
        ret = clReleaseMemObject(xw_mobj);
        ret = clReleaseMemObject(yw_mobj);
        ret = clReleaseMemObject(wwi_mobj);
        ret = clReleaseMemObject(p_value_mobj);
        ret = clReleaseMemObject(B21_mobj);
        ret = clReleaseMemObject(NeginvB22B21_mobj);
        ret = clReleaseMemObject(B21B21_mobj);
        ret = clReleaseMemObject(ixx_mobj);
        ret = clReleaseMemObject(rhs_mobj);
        ret = clReleaseMemObject(beta_mobj);
        ret = clReleaseMemObject(diag_ixx_mobj);
        ret = clReleaseMemObject(se_mobj);
        ret = clReleaseMemObject(t_value_mobj);
        ret = clReleaseMemObject(w1_mobj);
        ret = clReleaseMemObject(w0_mobj);
        ret = clReleaseMemObject(xw_double_mobj);
        ////////////
        finish4 = time((time_t*)NULL);
        duration4 = (double)(finish4 - start4);
        printf( "\nTime consumption of model_selection in iteration %d = %ld seconds\n", iteration+1, duration4);
        //    } while (indicator !=0 && iteration < max_loop-1 && indicator>(q0-1)*0.05);
    } while (indicator !=0 && iteration < max_loop-1);
    
    //////////////////
    /* Finalization */
    ret = clFlush(command_queue);
    ret = clFinish(command_queue);
    ret = clReleaseCommandQueue(command_queue);
    ret = clReleaseContext(context);
    ret = clReleaseKernel(kernel_pvalue);
    ret = clReleaseProgram(program_pvalue);
    ret = clReleaseKernel(kernel_xw);
    ret = clReleaseProgram(program_xw);
    ret = clReleaseMemObject(xx_mobj);
    ret = clReleaseMemObject(xy_mobj);
    ret = clReleaseMemObject(a1_mobj);
    ret = clReleaseMemObject(a0_mobj);
    free(source_str_pvalue);
    free(source_str_xw);
    ////////////////
    
    /* release and close everything*/
    fclose(fp_p);
    fclose(fp_a1);
    fclose(fp_a0);
    fclose(fp_xx);
    fclose(fp_xy);
    fclose(fp_xw);
    fclose(fp_xw1);
    fclose(fp_sumx);
    fclose(fp_xw_dou);
    
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xy");
    remove(fileName_temp);
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw");
    remove(fileName_temp);
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_xw1");
    remove(fileName_temp);
    
    free(xw_temp);
    free(a1_temp);
    free(a0_temp);
    free(a1);
    free(a0);
    free(possibleQTN_pvalue);
    
    free(top_min);
    free(top_min_old);
    free(top_min_renew);
    free(w1);
    free(w0);
    free(ww);
    free(xw);
    free(xx);
    free(xy);
    free(t_value);
    free(p_value);
    free(w_2th);
    free(yw);
    free(pvalue_temp);
    free(bin_min_save);
    free(xw_double);
    return 0;
}
#else
int gwas_gpu(char *input, int m, int max_loop, int *bin_selection_storage, int length_bin_selection, int bin_selection, int *bin_p, int *length_bin_p, double *bin_size, int length_bin_size, int *prior, int prior_index, int row, double *y, int n_marker, int *gm, int q0, double *w, int host, int device, int function_index, double cutoff_bon) {
    printf("OpenCL support is not enabled in this build. Please recompile without GBYE_NO_OPENCL if you need --parallel 1.\n");
    return -1;
}
#endif

int gwas_all(char *input, char *output, int parallel, int trait, int m, int max_loop, int *prior, int prior_index, double *bin_size, int length_bin_size, int *bin_selection_storage, int length_bin_selection, int *length_bin_p, int bin_selection, int host, int device, int function_index, double cutoff_bon,int num_enviro) {
    /*int trait gives the position of chosen traits, the 1th trait is 1, 0 means loop all traits*/
    
    int i=0,ii=0, j=0, k=0, l=0, temp1=0, temp2=0, temp3=0, n_row=0, n_residue=0, n_marker=0, num_trait=0, row1=0;
    int row = 0, q0 = 0, mt=0, row_mt[2]={0}, file_type=1;
    double maf=0;
    
    FILE *fp_y=NULL, *fp_m=NULL, *fp_w=NULL, *fp_final=NULL, *fp_p=NULL, *fp_sumx=NULL,*fp_mt=NULL;
    /* get n_marker, row and q0_double*/
    long filesize=0;
    char ch=0, temp[STRING_LEN]={0}, fileName_temp[STRING_LEN] = "", fileName_temp1[STRING_LEN] = "";
    char rst_env[128]={0};
    /*reading phenotype*/
    reading_trait3(input, row_mt,file_type);
    reading_trait1(input, row_mt,file_type);
    row=row_mt[0];
    mt=row_mt[1];
    n_marker=reading_map(input)*num_enviro;
    //printf("\nThe number of marker = %d\n", n_marker);
    //    row=0;
    //    mt=0;
    strcpy (fileName_temp,input);
    strcat (fileName_temp,"_1.txt");
    if((fp_y=fopen(fileName_temp,"r"))==NULL){
        printf("The phenotype file doesn't exist!\n");
        return -1;
    }
    //    fseek(fp_y,0,SEEK_END);
    //    filesize=ftell(fp_y);
    //    fseek(fp_y,0,SEEK_SET);
    //    while (ch!=0x0a&&ch!=0x0d) {
    //        fscanf(fp_y,"%s", temp);
    //        fread(&ch,1,1,fp_y);
    //        fseek(fp_y,-1,SEEK_CUR);
    //        mt++;
    //    }
    //    mt--;
    //    printf("\nThe number of traits = %d\n",mt);
    //    fseek(fp_y,0,SEEK_SET);
    //    while(filesize-1){
    //        ch=fgetc(fp_y);
    //        if(ch==0x0a||ch==0x0d||ch==EOF){
    //            row++;
    //        }
    //        filesize--;
    //    }
    
    double *y = (double*)calloc(row, sizeof(double));
    int *na_position = (int*)calloc(row, sizeof(int));
    int na_length[1]={0};
    
    /*reading map*/
    //    n_marker=0;
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".map");
    if((fp_m=fopen(fileName_temp,"r"))==NULL){
        printf("The genome information file .map doesn't exist!\n");
        return -1;
    }
    //    fseek(fp_m,0,SEEK_END);
    //    filesize=ftell(fp_m);
    //    fseek(fp_m,0,SEEK_SET);
    //    while(filesize){
    //        ch=fgetc(fp_m);
    //        if(ch==0x0a||ch==0x0d||ch==EOF){
    //            n_marker++;
    //        }
    //        filesize--;
    //    }
    //    n_marker--;
    
    int *gm = (int*)calloc(n_marker*2, sizeof(int));
    int *gmt = (int*)calloc(n_marker/num_enviro*2, sizeof(int));
    
    double *p_value = (double*)calloc(n_marker, sizeof(double));
    char rs[100]={0};
    char rst[100]={0};
    
    // max_chro=gm[temp1];
    
    // build _1.map file to add map follow num_enviro
    strcpy (fileName_temp,output);
    strcat (fileName_temp,"_1.map");
    if((fp_mt=fopen(fileName_temp,"wb+"))==NULL){
        printf("The MTmap file cann't be created!\n");
        return -1;
    }
    //fseek(fp_m,-3,SEEK_END);
    //fscanf(fp_m,"%s",max_chro);
    
    for(i=0;i<num_enviro;i++)
    {
        fseek(fp_m,0,SEEK_SET);
        for (j=0; j<3; j++) {
            fscanf(fp_m, "%s", temp);
        }
        if(i==0)fprintf(fp_mt,"taxa\tchr\tpos\n");
        
        for (ii=0; ii<n_marker/num_enviro; ii++){
            fscanf(fp_m, "%s%d%d", rst, &gmt[2*ii], &gmt[2*ii+1]);
            if(i==0){
                fprintf(fp_mt, "%s\t%d\t%d\n", rst, gmt[2*ii], gmt[2*ii+1]);
            }else{
                snprintf(rst_env, sizeof(rst_env), "%s_%d", rst, i+1);
                fprintf(fp_mt, "%s\t%d\t%d\n", rst_env, gmt[2*ii]+100*i, gmt[2*ii+1]);
            }
        }
        //if(i==0) max_chro=gmt[2*ii];
    }
    
    fclose(fp_mt);
    
    strcpy (fileName_temp,output);
    strcat (fileName_temp,"_1.map");
    
    if((fp_m=fopen(fileName_temp,"r"))==NULL){
        printf("The GbyE genome information file .map doesn't exist!\n");
        return -1;
    }
    
    fseek(fp_m,0,SEEK_SET);
    for (i=0; i<3; i++) {
        fscanf(fp_m, "%s", rs);
    }
    for (i=0; i<n_marker; i++){
        temp1=i*2;
        fscanf(fp_m, "%s%d%d", rs, &gm[temp1], &gm[temp1+1]);
    }
    
    
    
    if (m == 0) {
        m=1000;
        printf("The number of marker in each loop can't be 0! Has been changed to 1000!\n");
    }
    if (m > n_marker) {
        m = n_marker;
    }
    /*setting bin*/
    int *bin_p = (int*)calloc(n_marker*length_bin_size, sizeof(int));
    temp1=0;
    for (i = 0; i < length_bin_size; i++) {//get length_bin_p and bin_p
        length_bin_p[i] =    bin_specify(&bin_size[i], gm, n_marker, &bin_p[temp1]);
        temp1 += length_bin_p[i];
    }
    //length_bin_p[0]=n_marker;
    //printf("\n %d\n",gm[3094]);
    
    printf("--------\nThe number of into GbyE individual = %d\n", row);
    printf("The number of into GbyE marker = %d\n--------\n", n_marker);
    
    
    //if (row*n_marker>3e8) {
    //    printf("\nYour data is over the datasize limitation in GbyE,\nplease email zhiwu.zhang@wsu.edu or jiabo.wang@wsu.edu to ask for unlimited version");
    //            remove or keep new genotype binary files
    //    strcpy (fileName_temp,fileName_temp1);
    //    strcat (fileName_temp,"_Pvalue_iteration");
    //    remove(fileName_temp);
    //    strcpy (fileName_temp,fileName_temp1);
    //    strcat (fileName_temp,"_sumx");
    //    remove(fileName_temp);
    //    strcpy (fileName_temp,fileName_temp1);
    //    strcat (fileName_temp,"_xw_double");
    //    remove(fileName_temp);
    //    return 0;
    //}
    /*reading covarance*/
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".cov");
    fp_w=fopen(fileName_temp,"r");
    if(fp_w==NULL){
        printf("The number of covariates = 0 \n");
        q0 = 1;
    }
    if(fp_w != NULL){
        filesize=0;
        fseek(fp_w,0,SEEK_END);
        filesize=ftell(fp_w);
        fseek(fp_w,0,SEEK_SET);
        while (ch!=0x0a&&ch!=0x0d) {
            fscanf(fp_w,"%s", temp);
            ch=fgetc(fp_w);
            fseek(fp_w,-1,SEEK_CUR);
            q0++;
        }
        printf("The number of covariates = %d\n", q0-1);
        //        fseek(fp_w,0,SEEK_SET);
    }
    double *w = (double*)calloc((q0*row+1), sizeof(double));
    double *w1 = (double*)calloc((q0*row+1), sizeof(double));
    double *sumx = (double*)calloc(n_marker, sizeof(double));
    
    for (j=0; j < row; j++){
        w[j] = 1;
    }
    if(fp_w != NULL){
        reading_cov(fp_w, q0-1, row, w,num_enviro);
        fclose(fp_w);
    }
    
    /*set variable*/
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    n_residue = 64*(n_row-1);
    
    /*get y and start gwas*/
    if (trait>0) {
        num_trait=2;
    }else if (trait==0) {
        num_trait=mt+1;
    }
    for (l=1; l<num_trait; l++) {
        row1=row;
        fseek(fp_y,0,SEEK_SET);
        if (trait>0) {
            na_length[0]=reading_trait2(input, y, trait, mt, row, na_position);
        }else if (trait==0) {
            na_length[0]=reading_trait2(input, y, l, mt, row, na_position);
        }
        
        printf("\n=====================================\nna_length=%d\n",na_length[0]);
        if (num_trait>2)
            printf("===%dth of %d traits===\n",l,mt);
        if (na_length[0]>0) {
            FILE *fp_a1=NULL, *fp_a0=NULL, *fp_xx=NULL, *fp_a11=NULL, *fp_a01=NULL, *fp_xx1=NULL;
            int n_row1=0, n_residue1=0, xx_temp=0;
            unsigned long long int *a1 = (unsigned long long int*)calloc(n_row, sizeof(unsigned long long int));
            unsigned long long int *a0 = (unsigned long long int*)calloc(n_row, sizeof(unsigned long long int));
            int *genotype = (int*)calloc(row, sizeof(int));
            int *genotype1 = (int*)calloc(row, sizeof(int));
            
            if (trait>0) {
                temp1 = trait+1;
            }else if (trait==0) {
                temp1 = l+1;
            }
            for (i=0; i<temp1; i++) {
                fscanf(fp_y, "%s", temp);
            }
            printf("number of missing phenotype in %s = %d\n", temp, na_length[0]);
            strcpy (fileName_temp,temp);
            strcat (fileName_temp,".pre");
            if((fp_a11=fopen(fileName_temp,"wb"))==NULL){
                printf("The new file pre can't be created!\n");
                return -1;
            }
            strcpy (fileName_temp,temp);
            strcat (fileName_temp,".pos");
            if((fp_a01=fopen(fileName_temp,"wb"))==NULL){
                printf("The new file pos can't be created!\n");
                return -1;
            }
            strcpy (fileName_temp,temp);
            strcat (fileName_temp,".val");
            if((fp_xx1=fopen(fileName_temp,"wb"))==NULL){
                printf("The new file xx can't be created!\n");
                return -1;
            }
            strcpy (fileName_temp,output);
            strcat (fileName_temp,".pre");
            if((fp_a1=fopen(fileName_temp,"rb"))==NULL){
                printf("The file pre can't be opened!\n");
                return -1;
            }
            strcpy (fileName_temp,output);
            strcat (fileName_temp,".pos");
            if((fp_a0=fopen(fileName_temp,"rb"))==NULL){
                printf("The file pos can't be opened!\n");
                return -1;
            }
            strcpy (fileName_temp,output);
            strcat (fileName_temp,".val");
            if((fp_xx=fopen(fileName_temp,"rb"))==NULL){
                printf("The file xx can't be opened!\n");
                return -1;
            }
            row1 = row - na_length[0];
            if ((row1/64 * 64) != row1) {
                n_row1 = (row1/64) + 1;
            }else {
                n_row1 = row1/64;
            }
            n_residue1 = 64*(n_row1-1);
            for (k=0; k<n_marker; k++) {
                fread(a1, sizeof(unsigned long long int), n_row, fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row, fp_a0);
                uncompress_bit(1, n_row, row, genotype, a1, a0);
                for (j=0; j<na_length[0];j++) {
                    temp1=na_position[j];
                    genotype[temp1]=-1;
                }
                xx_temp=0;
                temp1=0;
                for (j=0; j<row; j++) {
                    if (genotype[j]!=-1) {
                        genotype1[temp1]=genotype[j];
                        temp1++;
                        xx_temp+=(genotype[j]*genotype[j]);
                    }
                }
                
                for (i = 0; i < n_row1; i++) {
                    a1[i] = 0;
                    a0[i] = 0;
                }
                for (j=0; j < n_row1-1; j++) {
                    temp1 = 64*j;
                    for (i=0; i<64; i++) {
                        if (genotype1[temp1+i]==0) {
                            a1[j] <<= 1;
                            a0[j] <<= 1;
                        }else if (genotype1[temp1+i]==1) {
                            a1[j] <<= 1;
                            a0[j] <<= 1;
                            a0[j] = a0[j] | 1;
                        }else if (genotype1[temp1+i]==2) {
                            a0[j] <<= 1;
                            a1[j] <<= 1;
                            a1[j] = a1[j] | 1;
                        }
                    }
                }
                for (i = n_residue1; i < row1; i++) {
                    if (genotype1[i]==0) {
                        a1[n_row1-1] <<= 1;
                        a0[n_row1-1] <<= 1;
                    }else if (genotype1[i]==1) {
                        a1[n_row1-1] <<= 1;
                        a0[n_row1-1] <<= 1;
                        a0[n_row1-1] = a0[n_row1-1] | 1;
                    }else if (genotype1[i]==2) {
                        a0[n_row1-1] <<= 1;
                        a1[n_row1-1] <<= 1;
                        a1[n_row1-1] = a1[n_row1-1] | 1;
                    }
                }
                fwrite(a1, sizeof(unsigned long long int), n_row1, fp_a11);
                fwrite(a0, sizeof(unsigned long long int), n_row1, fp_a01);
                fwrite(&xx_temp, sizeof(int), 1, fp_xx1);
            }
            
            for (i=0; i<q0; i++) {
                temp2=row*i;
                temp3=temp1*i;
                temp1=0;
                for (j = 0; j < row; j++) {
                    if (genotype[j]!=-1) {
                        w1[temp3+temp1]=w[temp2+j];
                        temp1++;
                    }
                }
            }
            
            free(a1);
            free(a0);
            free(genotype);
            free(genotype1);
            fclose(fp_a1);
            fclose(fp_a0);
            fclose(fp_xx);
            fclose(fp_a11);
            fclose(fp_a01);
            fclose(fp_xx1);
            
            //using temp as input
            strcpy (fileName_temp1,temp);
            printf("===%s===\n",temp);
        }else {
            strcpy (fileName_temp1,output);
            if (trait>0) {
                temp1 = trait+1;
            }else if (trait==0) {
                temp1 = l+1;
            }
            for (i=0; i<temp1; i++) {
                fscanf(fp_y, "%s", temp);
            }
            printf("===%s===\n",temp);
        }
        //do gwas here
        //        printf("=======%s\n",input);
        if (parallel==0) {
            if (na_length[0]>0) {
                
                gwas_biogpu(fileName_temp1, m, max_loop, bin_selection_storage, length_bin_selection, bin_selection, bin_p, length_bin_p, bin_size, length_bin_size, prior, prior_index, row1, y, n_marker, gm, q0, w1, function_index, cutoff_bon);
            }else {
                gwas_biogpu(fileName_temp1, m, max_loop, bin_selection_storage, length_bin_selection, bin_selection, bin_p, length_bin_p, bin_size, length_bin_size, prior, prior_index, row1, y, n_marker, gm, q0, w, function_index, cutoff_bon);
            }
        }else if (parallel==1) {
            if (na_length[0]>0) {
                gwas_gpu(fileName_temp1, m, max_loop, bin_selection_storage, length_bin_selection, bin_selection, bin_p, length_bin_p, bin_size, length_bin_size, prior, prior_index, row1, y, n_marker, gm, q0, w1, host, device, function_index, cutoff_bon);
            }else {
                gwas_gpu(fileName_temp1, m, max_loop, bin_selection_storage, length_bin_selection, bin_selection, bin_p, length_bin_p, bin_size, length_bin_size, prior, prior_index, row1, y, n_marker, gm, q0, w, host, device, function_index, cutoff_bon);
            }
            //            printf("\nGPU function isn't available currently!\n");
        }
        
        /*write final result into txt file */
        strcpy(fileName_temp, output);
        if (trait==0 && strlen(temp)>0) {
            strcat(fileName_temp, "_");
            strcat(fileName_temp, temp);
        } else if (trait>0 && mt>1) {
            strcpy(rst_env, "");
            fseek(fp_y,0,SEEK_SET);
            for (i=0; i<trait+1; i++) {
                fscanf(fp_y, "%s", rst_env);
            }
            if (strlen(rst_env)>0) {
                strcat(fileName_temp, "_");
                strcat(fileName_temp, rst_env);
            }
        }
        strcat(fileName_temp, "_GWAS_result.txt");
        if((fp_final=fopen(fileName_temp,"w+"))==NULL){
            printf("The final GWAS result can't be created!\n");
            return -1;
        }
        strcpy (fileName_temp,fileName_temp1);
        strcat (fileName_temp,"_Pvalue_iteration");
        if((fp_p=fopen(fileName_temp,"rb"))==NULL){
            printf("Can't open the Pvalue file!\n");
            return -1;
        }
        strcpy (fileName_temp,fileName_temp1);
        strcat (fileName_temp,"_sumx");
        if((fp_sumx=fopen(fileName_temp,"rb"))==NULL){
            printf("Can't open the _sumx file!\n");
            return -1;
        }
        fread(sumx, sizeof(double), n_marker, fp_sumx);
        temp2=row1*2;
        
        
        
        
        fseek(fp_p,0,SEEK_SET);
        fread(p_value, sizeof(double), n_marker, fp_p);
        fprintf(fp_final, "taxa\tchr\tpos\tmaf\tp_value\n");
        fseek(fp_m,0,SEEK_SET);
        for (i=0; i<3; i++) {
            fscanf(fp_m, "%s", rs);
        }
        for (i=0; i<n_marker; i++){//repeat read map here since biogpu wasn't designed for loop multi-traits
            temp1=i*2;
            fscanf(fp_m, "%s%d%d", rs, &gm[temp1], &gm[temp1+1]);
            if (sumx[i]>=row1) {
                maf = 1-(sumx[i]/temp2);
            }else {maf = sumx[i]/temp2;}
            if (num_enviro > 1) {
                int marker_per_env = n_marker/num_enviro;
                int env_index = i/marker_per_env;
                char rs_output[160]={0};
                char suffix[16]={0};
                if (env_index > 0) {
                    snprintf(suffix, sizeof(suffix), "_%d", env_index+1);
                    if (strlen(rs) >= strlen(suffix) && strcmp(rs + strlen(rs) - strlen(suffix), suffix) == 0) {
                        snprintf(rs_output, sizeof(rs_output), "%s", rs);
                    } else {
                        snprintf(rs_output, sizeof(rs_output), "%s%s", rs, suffix);
                    }
                } else {
                    snprintf(rs_output, sizeof(rs_output), "%s", rs);
                }
                fprintf(fp_final, "%s\t%d\t%d\t%e\t%e\n", rs_output, gm[temp1], gm[temp1+1], maf, p_value[i]);
            } else {
                fprintf(fp_final, "%s\t%d\t%d\t%e\t%e\n", rs, gm[temp1], gm[temp1+1], maf, p_value[i]);
            }
        }
        fclose(fp_final);
        fclose(fp_p);
        fclose(fp_sumx);
        //remove or keep new genotype binary files
        strcpy (fileName_temp,fileName_temp1);
        strcat (fileName_temp,"_Pvalue_iteration");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_temp1);
        strcat (fileName_temp,"_sumx");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_temp1);
        strcat (fileName_temp,"_xw_double");
        remove(fileName_temp);
        strcpy (fileName_temp,input);
        strcat (fileName_temp,".ptb");
        remove(fileName_temp);
        strcpy (fileName_temp,input);
        strcat (fileName_temp,".pna");
        remove(fileName_temp);
        
        strcpy (fileName_temp,input);
        strcat (fileName_temp,"_1");
        strcat (fileName_temp,".ptb");
        remove(fileName_temp);
        strcpy (fileName_temp,input);
        strcat (fileName_temp,"_1");
        strcat (fileName_temp,".pna");
        remove(fileName_temp);
        strcpy (fileName_temp,input);
        strcat (fileName_temp,"_1");
        strcat (fileName_temp,".txt");
        remove(fileName_temp);
        strcpy (fileName_temp,output);
        strcat (fileName_temp,"_1");
        strcat (fileName_temp,".map");
        remove(fileName_temp);
        
        
        if (na_length[0]>0){
            strcpy (fileName_temp,fileName_temp1);
            strcat (fileName_temp,".pos");
            remove(fileName_temp);
            strcpy (fileName_temp,fileName_temp1);
            strcat (fileName_temp,".pre");
            remove(fileName_temp);
            strcpy (fileName_temp,fileName_temp1);
            strcat (fileName_temp,".val");
            remove(fileName_temp);
        }
        
    }
    
    
    free(na_position);
    free(y);
    free(bin_p);
    free(gm);
    free(p_value);
    free(sumx);
    free(w);
    free(w1);
    fclose(fp_m);
    fclose(fp_y);
    
    printf("\n ===GbyE successfully accomplished her GWAS mission!===\n");
    
    return 0;
}

int convert_back(int format, char *input, char *output){
    int n_marker=0, row=0, m=1, i=0, j=0, temp1=0, numeric_index=0, row_mt[2]={0}, file_type=1;
    char fileName_temp[STRING_LEN] = "", ch1[3]={0};
    char temp[100]="";
    struct map{
        char rs[100];
        int chr;
        long pos;
    };
    FILE *fp_a1=NULL, *fp_a0=NULL, *fp_m=NULL, *fp_y=NULL, *fp_inf=NULL;
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".pre");
    if((fp_a1=fopen(fileName_temp,"rb"))==NULL){
        printf("The .pre file can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".pos");
    if((fp_a0=fopen(fileName_temp,"rb"))==NULL){
        printf("The .pos file can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".map");
    if((fp_m=fopen(fileName_temp,"r"))==NULL){
        printf("The .map file can't be opened!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".txt");
    if((fp_y=fopen(fileName_temp,"r"))==NULL){
        printf("The .txt phenotype file can't be opened!\n");
        return -1;
    }
    if (format<3) {
        strcpy (fileName_temp,input);
        strcat (fileName_temp,".inf");
        if((fp_inf=fopen(fileName_temp,"r"))==NULL){
            printf("The .inf file doesn't exist! All the allelle will be recoded to A/T\n");
            numeric_index=1;
            //            return -1;
        }
    }
    
    /*get n_marker and row*/
    reading_trait3(input, row_mt,file_type);
    reading_trait1(input, row_mt,file_type);
    row=row_mt[0];
    n_marker=reading_map(input);
    //printf("\nThe number of marker = %d\n", n_marker);
    //
    //    long filesize=0;
    //    char ch, ch1[3]={0};
    //    fseek(fp_m,0,SEEK_END);
    //    filesize=ftell(fp_m);
    //    fseek(fp_m,0,SEEK_SET);
    //    while(filesize){
    //        ch=fgetc(fp_m);
    //        if(ch==0x0a||ch==0x0d||ch==EOF){
    //            n_marker++;
    //        }
    //        filesize--;
    //    }
    //    n_marker --;
    //
    //    filesize=0;
    //    fseek(fp_y,0,SEEK_END);
    //    filesize=ftell(fp_y);
    //    fseek(fp_y,0,SEEK_SET);
    //    while(filesize){
    //        ch=fgetc(fp_y);
    //        if(ch==0x0a||ch==0x0d||ch==EOF){
    //            row++;
    //        }
    //        filesize--;
    //    }
    //    row--;
    
    printf("number of markers is %d\nnumber of individuals is %d\n",n_marker,row);
    
    int n_row = 0, n_residue=0;
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    n_residue = 64*(n_row-1);
    
    unsigned long long int *a1 = (unsigned long long int*)calloc(n_row, sizeof(unsigned long long int));
    unsigned long long int *a0 = (unsigned long long int*)calloc(n_row, sizeof(unsigned long long int));
    int *geno = (int*)calloc(row, sizeof(int));
    char *buf = (char*)calloc(row*5, sizeof(char));
    
    /*hapmap*/
    if (format==1) {//hampmap
        FILE *fp_hmp=NULL;
        strcpy (fileName_temp,output);
        strcat (fileName_temp,".hmp");
        if((fp_hmp=fopen(fileName_temp,"w"))==NULL){
            printf("The hapmap file couldn't be created!\n");
            return -1;
        }
        if (numeric_index==0) {
            fscanf(fp_inf,"%s", temp);
        }
        if (strncmp("hapmap", temp, 6)==0) {
            struct hapmap a[2]={0};
            for (i=0; i<11+row; i++) {
                fscanf(fp_inf,"%s", a[0].rs);
                fprintf(fp_hmp, "%s\t", a[0].rs);
            }
            fprintf(fp_hmp, "\n");
            for (i=0; i<n_marker; i++) {
                fread(a1, sizeof(unsigned long long int), n_row,fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row,fp_a0);
                uncompress_bit(m, n_row, row, geno, a1, a0);
                fscanf(fp_inf,"%s%s%d%ld%s%s%s%s%s%s%s", a[0].rs, a[0].alleles, &a[0].chr, &a[0].pos, a[0].strand, a[0].assembly, a[0].center, a[0].protLSID, a[0].assayLSID, a[0].panel, a[0].QCcode);
                fprintf(fp_hmp, "%s\t%s\t%d\t%ld\t%s\t%s\t%s\t%s\t%s\t%s\t%s", a[0].rs, a[0].alleles, a[0].chr, a[0].pos, a[0].strand, a[0].assembly, a[0].center, a[0].protLSID, a[0].assayLSID, a[0].panel, a[0].QCcode);
                for (j = 0; j < row; j++) {
                    temp1=j*3;
                    buf[temp1]='\t';
                    if (geno[j]==0) {
                        buf[temp1+1]=a[0].alleles[0];
                        buf[temp1+2]=a[0].alleles[0];
                    }else if (geno[j]==1) {
                        buf[temp1+1]=a[0].alleles[0];
                        buf[temp1+2]=a[0].alleles[2];
                    }else if (geno[j]==2) {
                        buf[temp1+1]=a[0].alleles[2];
                        buf[temp1+2]=a[0].alleles[2];
                    }
                }
                fwrite(buf, sizeof(char), row*3, fp_hmp);
                fprintf(fp_hmp, "\n");
            }
        }else if (strncmp("vcf", temp, 3)==0){
            struct vcf a[2]={0};
            while (strncmp("#CHROM", a[0].rs, 6)!=0) {
                fread(a[0].rs, 1, 6, fp_inf);
                fseek(fp_inf,-5,SEEK_CUR);
            }
            for (i=0; i<9; i++) {
                fscanf(fp_inf,"%s", a[0].rs);
            }
            fprintf(fp_hmp, "rs\talleles\tchrom\tpos\tstrand\tassembly\tcenter\tprotLSID\tassayLSID\tpanel\tQCcode\t");
            for (i=0; i<row; i++) {
                fscanf(fp_inf,"%s", a[0].rs);
                fprintf(fp_hmp, "%s\t", a[0].rs);
            }
            fprintf(fp_hmp, "\n");
            for (i=0; i<n_marker; i++) {
                fread(a1, sizeof(unsigned long long int), n_row,fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row,fp_a0);
                uncompress_bit(m, n_row, row, geno, a1, a0);
                fscanf(fp_inf,"%d%ld%s%s%s%s%s%s%s", &a[0].chr, &a[0].pos, a[0].rs, a[0].ref, a[0].alt, a[0].qual, a[0].filter, a[0].info, a[0].format);
                fprintf(fp_hmp, "%s\t%s/%s\t%d\t%ld\tNA\tNA\tNA\tNA\tNA\tNA\tNA", a[0].rs, a[0].ref, a[0].alt, a[0].chr, a[0].pos);
                for (j = 0; j < row; j++) {
                    temp1=j*3;
                    buf[temp1]='\t';
                    if (geno[j]==0) {
                        buf[temp1+1]=a[0].ref[0];
                        buf[temp1+2]=a[0].ref[0];
                    }else if (geno[j]==1) {
                        buf[temp1+1]=a[0].ref[0];
                        buf[temp1+2]=a[0].alt[0];
                    }else if (geno[j]==2) {
                        buf[temp1+1]=a[0].alt[0];
                        buf[temp1+2]=a[0].alt[0];
                    }
                }
                fwrite(buf, sizeof(char), row*3, fp_hmp);
                fprintf(fp_hmp, "\n");
            }
        }else if (numeric_index==1){
            struct map a[2]={0};
            fprintf(fp_hmp, "rs\talleles\tchrom\tpos\tstrand\tassembly\tcenter\tprotLSID\tassayLSID\tpanel\tQCcode\t");
            fseek(fp_y,0,SEEK_SET);
            temp1=0;
            while (ch1[0]!=0x0a&&ch1[1]!=0x0a) {//read first row of .txt
                fscanf(fp_y,"%s", temp);
                fread(ch1,2,1,fp_y);
                fseek(fp_y,-2,SEEK_CUR);
                temp1++;
            }
            temp1--;
            fseek(fp_y,0,SEEK_SET);
            for (j=0; j<temp1+1; j++) {
                fscanf(fp_y,"%s", temp);
            }
            for (i=0; i<row; i++) {
                fscanf(fp_y,"%s", temp);
                fprintf(fp_hmp,"%s\t",temp);
                for (j=0; j<temp1; j++) {
                    fscanf(fp_y,"%s", temp);
                }
            }
            fprintf(fp_hmp, "\n");
            fseek(fp_m,0,SEEK_SET);
            fscanf(fp_m,"%s%s%s", a[0].rs, a[0].rs, a[0].rs);
            for (i=0; i<n_marker; i++) {
                fread(a1, sizeof(unsigned long long int), n_row,fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row,fp_a0);
                uncompress_bit(m, n_row, row, geno, a1, a0);
                fscanf(fp_m,"%s%d%ld", a[0].rs, &a[0].chr, &a[0].pos);
                fprintf(fp_hmp, "%s\tA/T\t%d\t%ld\tNA\tNA\tNA\tNA\tNA\tNA\tNA", a[0].rs, a[0].chr, a[0].pos);
                for (j = 0; j < row; j++) {
                    temp1=j*3;
                    buf[temp1]='\t';
                    if (geno[j]==0) {
                        buf[temp1+1]='A';
                        buf[temp1+2]='A';
                    }else if (geno[j]==1) {
                        buf[temp1+1]='A';
                        buf[temp1+2]='T';
                    }else if (geno[j]==2) {
                        buf[temp1+1]='T';
                        buf[temp1+2]='T';
                    }
                }
                fwrite(buf, sizeof(char), row*3, fp_hmp);
                fprintf(fp_hmp, "\n");
            }
        }
        fclose(fp_hmp);
    }
    
    /*vcf*/
    else if (format==2) {//vcf
        FILE *fp_vcf=NULL;
        strcpy (fileName_temp,output);
        strcat (fileName_temp,".vcf");
        if((fp_vcf=fopen(fileName_temp,"w"))==NULL){
            printf("The vcf file couldn't be created!\n");
            return -1;
        }
        if (numeric_index==0) {
            fscanf(fp_inf,"%s", temp);
        }
        if (strncmp("hapmap", temp, 6)==0) {
            struct hapmap a[2]={0};
            for (i=0; i<11; i++) {
                fscanf(fp_inf,"%s", a[0].rs);
            }
            fprintf(fp_vcf, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
            for (i=0; i<row; i++) {
                fscanf(fp_inf,"%s", a[0].rs);
                fprintf(fp_vcf, "%s\t", a[0].rs);
            }
            fprintf(fp_vcf, "\n");
            for (i=0; i<n_marker; i++) {
                fread(a1, sizeof(unsigned long long int), n_row,fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row,fp_a0);
                uncompress_bit(m, n_row, row, geno, a1, a0);
                fscanf(fp_inf,"%s%s%d%ld%s%s%s%s%s%s%s", a[0].rs, a[0].alleles, &a[0].chr, &a[0].pos, a[0].strand, a[0].assembly, a[0].center, a[0].protLSID, a[0].assayLSID, a[0].panel, a[0].QCcode);
                fprintf(fp_vcf, "%d\t%ld\t%s\t%c\t%c\tNA\tNA\tNA\tNA", a[0].chr, a[0].pos, a[0].rs, a[0].alleles[0], a[0].alleles[2]);
                for (j = 0; j < row; j++) {
                    temp1=j*4;
                    buf[temp1]='\t';
                    buf[temp1+2]='/';
                    if (geno[j]==0) {
                        buf[temp1+1]='0';
                        buf[temp1+3]='0';
                    }else if (geno[j]==1) {
                        buf[temp1+1]='0';
                        buf[temp1+3]='1';
                    }else if (geno[j]==2) {
                        buf[temp1+1]='1';
                        buf[temp1+3]='1';
                    }
                }
                fwrite(buf, sizeof(char), row*4, fp_vcf);
                fprintf(fp_vcf, "\n");
            }
        }else if (strncmp("vcf", temp, 3)==0){
            struct vcf a[2]={0};
            while (strncmp("#CHROM", a[0].rs, 6)!=0) {
                fread(a[0].rs, 1, 6, fp_inf);
                fseek(fp_inf,-5,SEEK_CUR);
                fwrite(a[0].rs, 1, 1, fp_vcf);
            }
            for (i=0; i<9+row; i++) {
                fscanf(fp_inf,"%s", a[0].rs);
                fprintf(fp_vcf, "%s\t", a[0].rs);
            }
            fprintf(fp_vcf, "\n");
            for (i=0; i<n_marker; i++) {
                fread(a1, sizeof(unsigned long long int), n_row,fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row,fp_a0);
                uncompress_bit(m, n_row, row, geno, a1, a0);
                fscanf(fp_inf,"%d%ld%s%s%s%s%s%s%s", &a[0].chr, &a[0].pos, a[0].rs, a[0].ref, a[0].alt, a[0].qual, a[0].filter, a[0].info, a[0].format);
                for (j = 0; j < row; j++) {
                    temp1=j*4;
                    buf[temp1]='\t';
                    buf[temp1+2]='/';
                    if (geno[j]==0) {
                        buf[temp1+1]='0';
                        buf[temp1+3]='0';
                    }else if (geno[j]==1) {
                        buf[temp1+1]='0';
                        buf[temp1+3]='1';
                    }else if (geno[j]==2) {
                        buf[temp1+1]='1';
                        buf[temp1+3]='1';
                    }
                }
                fprintf(fp_vcf, "%d\t%ld\t%s\t%s\t%s\t%s\t%s\t%s\t%s", a[0].chr, a[0].pos, a[0].rs, a[0].ref, a[0].alt, a[0].qual, a[0].filter, a[0].info, a[0].format);
                fwrite(buf, sizeof(char), row*4, fp_vcf);
                fprintf(fp_vcf, "\n");
            }
        }else if (numeric_index==1){
            struct map a[2]={0};
            fprintf(fp_vcf, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
            fseek(fp_y,0,SEEK_SET);
            temp1=0;
            while (ch1[0]!=0x0a&&ch1[1]!=0x0a) {//read first row of .txt
                fscanf(fp_y,"%s", temp);
                fread(ch1,2,1,fp_y);
                fseek(fp_y,-2,SEEK_CUR);
                temp1++;
            }
            temp1--;
            fseek(fp_y,0,SEEK_SET);
            for (j=0; j<temp1+1; j++) {
                fscanf(fp_y,"%s", temp);
            }
            for (i=0; i<row; i++) {
                fscanf(fp_y,"%s", temp);
                fprintf(fp_vcf,"%s\t",temp);
                for (j=0; j<temp1; j++) {
                    fscanf(fp_y,"%s", temp);
                }
            }
            fprintf(fp_vcf, "\n");
            fseek(fp_m,0,SEEK_SET);
            fscanf(fp_m,"%s%s%s", a[0].rs, a[0].rs, a[0].rs);
            for (i=0; i<n_marker; i++) {
                fread(a1, sizeof(unsigned long long int), n_row,fp_a1);
                fread(a0, sizeof(unsigned long long int), n_row,fp_a0);
                uncompress_bit(m, n_row, row, geno, a1, a0);
                fscanf(fp_m,"%s%d%ld", a[0].rs, &a[0].chr, &a[0].pos);
                fprintf(fp_vcf, "%d\t%ld\t%s\tA\tT\tNA\tNA\tNA\tNA\tNA", a[0].chr, a[0].pos, a[0].rs);
                for (j = 0; j < row; j++) {
                    temp1=j*4;
                    buf[temp1]='\t';
                    buf[temp1+2]='/';
                    if (geno[j]==0) {
                        buf[temp1+1]='0';
                        buf[temp1+3]='0';
                    }else if (geno[j]==1) {
                        buf[temp1+1]='0';
                        buf[temp1+3]='1';
                    }else if (geno[j]==2) {
                        buf[temp1+1]='1';
                        buf[temp1+3]='1';
                    }
                }
                fwrite(buf, sizeof(char), row*4, fp_vcf);
                fprintf(fp_vcf, "\n");
            }
        }
        fclose(fp_vcf);
    }
    
    /*numeric format*/
    else if (format==4) {//numeric
        FILE *fp_num=NULL;
        strcpy (fileName_temp,output);
        strcat (fileName_temp,".dat");
        if((fp_num=fopen(fileName_temp,"w"))==NULL){
            printf("The numeric genotype file couldn't be created!\n");
            return -1;
        }
        for (i=0; i<n_marker; i++) {
            fread(a1, sizeof(unsigned long long int), n_row,fp_a1);
            fread(a0, sizeof(unsigned long long int), n_row,fp_a0);
            uncompress_bit(m, n_row, row, geno, a1, a0);
            for (j = 0; j < row; j++) {
                temp1=j*2;
                if (geno[j]==0) {
                    buf[temp1]='0';
                }else if (geno[j]==1) {
                    buf[temp1]='1';
                }else if (geno[j]==2) {
                    buf[temp1]='2';
                }
                buf[temp1+1]='\t';
            }
            fwrite(buf, sizeof(char), row*2, fp_num);
            fseek(fp_num,-1,SEEK_CUR);
            fprintf(fp_num, "\n");
        }
        fclose(fp_num);
    }
    
    
    free(a1);
    free(a0);
    free(geno);
    free(buf);
    fclose(fp_m);
    fclose(fp_y);
    fclose(fp_a1);
    fclose(fp_a0);
    if(numeric_index==0&&format<3){
        fclose(fp_inf);
    }
    return 0;
}

int vcf (char *input, char *output){
    FILE *fp_g=NULL, *fp_a1=NULL, *fp_a0=NULL, *fp_xx=NULL, *fp_m=NULL, *fp_inf=NULL;
    int row=0, n_marker=0;
    char fileName_temp[STRING_LEN] = "";
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pre");
    if((fp_a1=fopen(fileName_temp,"wb"))==NULL){
        printf("The .pre file can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pos");
    if((fp_a0=fopen(fileName_temp,"wb"))==NULL){
        printf("The .pos file can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".val");
    if((fp_xx=fopen(fileName_temp,"wb"))==NULL){
        printf("The .val file can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".map");
    if((fp_m=fopen(fileName_temp,"w"))==NULL){
        printf("The file gm can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".vcf");
    if((fp_g=fopen(fileName_temp,"r"))==NULL){
        printf("The vcf genotype file doesn't exist!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".inf");
    if((fp_inf=fopen(fileName_temp,"w"))==NULL){
        printf("The .inf file can't be created!\n");
        return -1;
    }
    fprintf(fp_inf, "vcf\n");
    
    /*get row and slip head lines*/
    struct vcf a[2]={0};
    long filesize=0, filesize1=0;
    char ch=0, temp[1000]={0};
    fseek(fp_g,0,SEEK_END);
    filesize=ftell(fp_g);
    fseek(fp_g,0,SEEK_SET);
    temp[0]='#';
    temp[1]='#';
    while (strncmp("#CHROM", temp, 6)!=0) {
        fread(temp, 1, 6, fp_g);
        fseek(fp_g,-5,SEEK_CUR);
        fwrite(temp, 1, 1, fp_inf);
        
    }
    
    while (ch!=0x0a&&ch!=0x0d) {
        fscanf(fp_g,"%s", temp);
        fprintf(fp_inf, "%s\t", temp);
        fread(&ch,1,1,fp_g);
        fseek(fp_g,-1,SEEK_CUR);
        row++;
    }
    fseek(fp_inf,-1,SEEK_CUR);
    fprintf(fp_inf, "\n");
    row=row-9;
    
    int n_row = 0, n_residue=0;
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    n_residue = 64*(n_row-1);
    
    int *buf = (int*)calloc(row, sizeof(int));
    int *na_position = (int*)calloc(row, sizeof(int));
    int na_counter=0, counter0=0, counter1=0, counter2=0, majority=0;
    unsigned long long int *a1 = (unsigned long long int*)calloc(n_row*2, sizeof(unsigned long long int));
    unsigned long long int *a0 = (unsigned long long int*)calloc(n_row*2, sizeof(unsigned long long int));
    int xx[1]={0};
    int i=0, j=0, m=1, temp1=0;
    n_marker=0;
    printf("number of individuals is %d\n",row);
    fprintf(fp_m, "rs\tchr\tpos\n");
    //    fprintf(fp_inf, "chr\tpos\trs\tref\talt\tqual\tfilter\tinfo\tformat\n");
    while (filesize1<filesize-2) {
        na_counter=0;
        counter0=0;
        counter1=0;
        counter2=0;
        fscanf(fp_g,"%d%ld%s%s%s%s%s%s%s", &a[0].chr, &a[0].pos, a[0].rs, a[0].ref, a[0].alt, a[0].qual, a[0].filter, a[0].info, a[0].format);
        for (i=0; i<row; i++) {
            fscanf(fp_g,"%s", temp);
            temp1=temp[0]+temp[2];
            if (temp[3]=='/') {
                buf[i]=0;
                na_position[na_counter]=i;
                na_counter++;
            }else if (temp1==96) {
                buf[i]=0;
                counter0++;
            }else if (temp1==97) {
                buf[i]=1;
                counter1++;
            }else if (temp1==98) {
                buf[i]=2;
                counter2++;
            }else {
                buf[i]=0;
                na_position[na_counter]=i;
                na_counter++;
            }
        }
        if (na_counter>0) {
            if (counter0<counter1) {
                majority = 1;
                temp1=counter1;
            }else {
                majority = 0;
                temp1=counter0;
            }
            if (temp1<counter2) {
                majority = 2;
            }
            for (i=0; i<na_counter; i++) {
                temp1=na_position[i];
                buf[temp1]=majority;
            }
        }
        
        n_marker++;
        
        for (i = 0; i < n_row; i++) {
            a1[i] = 0;
            a0[i] = 0;
        }
        for (j=0; j < n_row-1; j++) {
            temp1 = 64*j;
            for (i=0; i<64; i++) {
                if (buf[temp1+i]==0) {
                    a1[j] <<= 1;
                    a0[j] <<= 1;
                }else if (buf[temp1+i]==1) {
                    a1[j] <<= 1;
                    a0[j] <<= 1;
                    a0[j] = a0[j] | 1;
                }else if (buf[temp1+i]==2) {
                    a0[j] <<= 1;
                    a1[j] <<= 1;
                    a1[j] = a1[j] | 1;
                }
            }
        }
        j=n_row-1;
        for (i = n_residue; i < row; i++) {
            if (buf[i]==0) {
                a1[j] <<= 1;
                a0[j] <<= 1;
            }else if (buf[i]==1) {
                a1[j] <<= 1;
                a0[j] <<= 1;
                a0[j] = a0[j] | 1;
            }else if (buf[i]==2) {
                a0[j] <<= 1;
                a1[j] <<= 1;
                a1[j] = a1[j] | 1;
            }
        }
        xx[0] = 0;
        get_xx(a1, a0, n_row, m, xx);
        fwrite(a1, sizeof(unsigned long long int), n_row, fp_a1);
        fwrite(a0, sizeof(unsigned long long int), n_row, fp_a0);
        fwrite(xx, sizeof(int), m, fp_xx);
        fprintf(fp_m, "%s\t%d\t%ld\n", a[0].rs, a[0].chr, a[0].pos);
        fprintf(fp_inf, "%d\t%ld\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", a[0].chr, a[0].pos, a[0].rs, a[0].ref, a[0].alt, a[0].qual, a[0].filter, a[0].info, a[0].format);
        filesize1=ftell(fp_g);
    }
    printf("number of markers is %d",n_marker);
    free(a1);
    free(a0);
    free(buf);
    free(na_position);
    fclose(fp_g);
    fclose(fp_a1);
    fclose(fp_a0);
    fclose(fp_xx);
    fclose(fp_m);
    fclose(fp_inf);
    return 0;
}

int plink(char *input, char *output){
    FILE *fp_g=NULL, *fp_a1=NULL, *fp_a0=NULL, *fp_xx=NULL, *fp_bim=NULL, *fp_y=NULL, *fp_m=NULL, *fp_fam=NULL;
    int row=0, n_marker=0, m=1, i=0, j=0, k=0, temp1=0, temp2=0, temp3=0, temp4=0, temp5=0, temp6=0, last_char='\n';
    char fileName_temp[STRING_LEN] = "";
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".bed");
    if((fp_g=fopen(fileName_temp,"rb"))==NULL){
        printf("The genotype file doesn't exist!\n");
        return -1;
    }
    
    /*get n_marker and row*/
    
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".bim");
    if((fp_bim=fopen(fileName_temp,"r"))==NULL){
        strcpy (fileName_temp,input);
        strcat (fileName_temp,".map");
        fp_bim=fopen(fileName_temp,"r");
    }
    if(fp_bim==NULL){
        printf("The genome information file doesn't exist!\n");
        if (fp_g) fclose(fp_g);
        return -1;
    }
    
    struct gm{
        int chr;
        char rs[1024];
        double gen;
        long pos;
        char ref[512];
        char alt[512];
    };
    struct gm a[2]={0};
    int marker_capacity = 1024;
    int marker_file_type = 0;
    struct gm *marker_info = (struct gm*)calloc(marker_capacity, sizeof(struct gm));
    if (marker_info==NULL) {
        printf("No enough memory for marker info!\n");
        fclose(fp_g);
        fclose(fp_bim);
        return -1;
    }
    while (1) {
        temp1 = fscanf(fp_bim,"%d%1023s%lf%ld%511s%511s", &a[0].chr, a[0].rs, &a[0].gen, &a[0].pos, a[0].ref, a[0].alt);
        if (temp1==6) {
            marker_file_type = 1;
        }else {
            rewind(fp_bim);
            break;
        }
        if (n_marker>=marker_capacity) {
            marker_capacity *= 2;
            marker_info = (struct gm*)realloc(marker_info, marker_capacity*sizeof(struct gm));
            if (marker_info==NULL) {
                printf("No enough memory for marker info!\n");
                fclose(fp_g);
                fclose(fp_bim);
                return -1;
            }
        }
        marker_info[n_marker] = a[0];
        n_marker++;
    }
    if (marker_file_type==0) {
        while (fscanf(fp_bim,"%d%1023s%lf%ld", &a[0].chr, a[0].rs, &a[0].gen, &a[0].pos)==4) {
            a[0].ref[0] = 'A';
            a[0].ref[1] = '\0';
            a[0].alt[0] = 'T';
            a[0].alt[1] = '\0';
            if (n_marker>=marker_capacity) {
                marker_capacity *= 2;
                marker_info = (struct gm*)realloc(marker_info, marker_capacity*sizeof(struct gm));
                if (marker_info==NULL) {
                    printf("No enough memory for marker info!\n");
                    fclose(fp_g);
                    fclose(fp_bim);
                    return -1;
                }
            }
            marker_info[n_marker] = a[0];
            n_marker++;
        }
    }
    if (n_marker<=0) {
        printf("The genome information file is empty or malformed!\n");
        fclose(fp_g);
        fclose(fp_bim);
        free(marker_info);
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pre");
    if((fp_a1=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file .pre can't be created!\n");
        fclose(fp_g);
        fclose(fp_bim);
        free(marker_info);
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pos");
    if((fp_a0=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file .pos can't be created!\n");
        fclose(fp_g);
        fclose(fp_bim);
        fclose(fp_a1);
        free(marker_info);
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".val");
    if((fp_xx=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file .val can't be created!\n");
        fclose(fp_g);
        fclose(fp_bim);
        fclose(fp_a1);
        fclose(fp_a0);
        free(marker_info);
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".map");
    if((fp_m=fopen(fileName_temp,"w+"))==NULL){
        printf("The file .map can't be created!\n");
        fclose(fp_g);
        fclose(fp_bim);
        fclose(fp_a1);
        fclose(fp_a0);
        fclose(fp_xx);
        free(marker_info);
        return -1;
    }
    fprintf(fp_m, "rs\tchr\tpos\n");
    for (i=0; i<n_marker; i++) {
        fprintf(fp_m, "%s\t%d\t%ld\n", marker_info[i].rs, marker_info[i].chr, marker_info[i].pos);
    }
    
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".fam");
    if((fp_fam=fopen(fileName_temp,"r"))==NULL){
        printf("The family file doesn't exist!\n");
        fclose(fp_g);
        fclose(fp_bim);
        fclose(fp_a1);
        fclose(fp_a0);
        fclose(fp_xx);
        fclose(fp_m);
        free(marker_info);
        return -1;
    }
    row = 0;
    last_char = '\n';
    while ((temp1=fgetc(fp_fam))!=EOF) {
        last_char = temp1;
        if (temp1=='\n') row++;
    }
    if (last_char!='\n') row++;
    fclose(fp_fam);
    fp_fam = NULL;
    
    printf("--------\nIn PLINK files\nnumber of markers is %d\nnumber of individuals is %d\n--------\n",n_marker,row);
    
    int n_row = 0, n_residue=0;
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    n_residue = 64*(n_row-1);
    
    int n_row_plink = 0, plink_residue=0, plink_int_loop=0, plink_mode=1, plink_residue_offset=0;
    if (row/4*4==row) {//number of byte of .bed in each row
        n_row_plink=row/4;
    }else {
        n_row_plink=row/4+1;
    }
    plink_residue = n_row_plink*4-row;//number of null SNP in each row
    plink_residue_offset = 4-(n_row_plink-(n_row_plink/4*4));//offset number of each loop
    if (n_row_plink/4*4==n_row_plink) {//reading int number of each loop/row
        plink_int_loop=n_row_plink/4;
    }else {
        plink_int_loop=n_row_plink/4+1;
    }
    
    unsigned long long int *a1 = (unsigned long long int*)calloc(n_row*m, sizeof(unsigned long long int));
    unsigned long long int *a0 = (unsigned long long int*)calloc(n_row*m, sizeof(unsigned long long int));
    unsigned int *buf = (unsigned int*)calloc((n_row_plink*m/4)+1, sizeof(unsigned int));
    int *temp = (int*)calloc(n_row_plink*4*m*2, sizeof(int));//optimize here
    int *xx = (int*)calloc(m, sizeof(int));
    int *na_position = (int*)calloc(row, sizeof(int));
    int na_counter=0, counter0=0, counter1=0, counter2=0, majority=0;
    fseek(fp_g,2,SEEK_SET);//read and deal with first three bytes here
    fread(&plink_mode, 1, 1,fp_g);
    printf("plink_mode is %d\n",plink_mode);
    if (plink_mode==0) {
        printf("the mode of .bed file is individual-major, please change to SNP-major!\n");
        return -1;
    }
    
    int loop=0;
    
    for (loop = 0; loop < n_marker; loop++) {
        na_counter=0;
        counter0=0;
        counter1=0;
        counter2=0;
        fread(buf, sizeof(unsigned int), plink_int_loop,fp_g);
        for (i = 0; i < n_row; i++) {
            a1[i] = 0;
            a0[i] = 0;
        }
        for (j=0; j<plink_int_loop; j++) {//uncompress .bed to int array
            temp5 = 16*(j+1);
            for (k=3; k>-1; k--) {
                temp3=4*k;
                for (i=4; i>0; i--) {
                    temp4=(buf[j]&1)*2;
                    buf[j]>>=1;
                    temp4+=buf[j]&1;
                    buf[j]>>=1;
                    temp[temp5-i-temp3]=temp4;
                }
            }
        }
        //impute missing value
        for (j=0; j < row; j++) {
            if (temp[j]==3) {
                temp[j]=2;
                counter2++;
            }else if (temp[j]==2) {
                temp[j]=0;
                na_position[na_counter]=j;
                na_counter++;
            }else if (temp[j]==0) {
                counter0++;
            }else if (temp[j]==1) {
                counter1++;
            }
        }
        if (na_counter>0) {
            if (counter0<counter1) {
                majority = 1;
                temp1=counter1;
            }else {
                majority = 0;
                temp1=counter0;
            }
            if (temp1<counter2) {
                majority = 2;
            }
            for (i=0; i<na_counter; i++) {
                temp2=na_position[i];
                temp[temp2]=majority;
            }
        }
        
        for (j=0; j < n_row-1; j++) {
            temp6 = 64*j;
            for (i=0; i<64; i++) {
                if (temp[temp6+i]==0) {
                    a1[j] <<= 1;
                    a0[j] <<= 1;
                }else if (temp[temp6+i]==1) {
                    a1[j] <<= 1;
                    a0[j] <<= 1;
                    a0[j] = a0[j] | 1;
                }else if (temp[temp6+i]==2) {
                    a0[j] <<= 1;
                    a1[j] <<= 1;
                    a1[j] = a1[j] | 1;
                }
            }
        }
        for (j = n_residue; j < row; j++) {
            if (temp[j]==0) {
                a1[n_row-1] <<= 1;
                a0[n_row-1] <<= 1;
            }else if (temp[j]==1) {
                a1[n_row-1] <<= 1;
                a0[n_row-1] <<= 1;
                a0[n_row-1] = a0[n_row-1] | 1;
            }else if (temp[j]==2) {
                a0[n_row-1] <<= 1;
                a1[n_row-1] <<= 1;
                a1[n_row-1] = a1[n_row-1] | 1;
            }
        }
        /*get xx(bit)*/
        xx[0] = 0;
        get_xx(a1, a0, n_row, m, xx);
        fwrite(a1, sizeof(unsigned long long int), n_row, fp_a1);
        fwrite(a0, sizeof(unsigned long long int), n_row, fp_a0);
        fwrite(xx, sizeof(int), m, fp_xx);
        fseek(fp_g,-plink_residue_offset,SEEK_CUR);
    }
    
    free(a1);
    free(a0);
    free(buf);
    free(temp);
    free(na_position);
    fclose(fp_g);
    fclose(fp_a1);
    fclose(fp_a0);
    fclose(fp_xx);
    fclose(fp_bim);
    if (fp_fam) fclose(fp_fam);
    if (fp_y) fclose(fp_y);
    fclose(fp_m);
    free(marker_info);
    return 0;
}

int hapmap (char *input, char *output){
    FILE *fp_g=NULL, *fp_a1=NULL, *fp_a0=NULL, *fp_xx=NULL, *fp_m=NULL, *fp_inf=NULL;
    int row=0, n_marker=0;
    char fileName_temp[STRING_LEN] = "";
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pre");
    if((fp_a1=fopen(fileName_temp,"wb"))==NULL){
        printf("The .pre file can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pos");
    if((fp_a0=fopen(fileName_temp,"wb"))==NULL){
        printf("The .pos file can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".val");
    if((fp_xx=fopen(fileName_temp,"wb"))==NULL){
        printf("The .val file can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".map");
    if((fp_m=fopen(fileName_temp,"w"))==NULL){
        printf("The .map file can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".hmp");//hapmap
    if((fp_g=fopen(fileName_temp,"rb"))==NULL){
        printf("The genotype file doesn't exist!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".inf");
    if((fp_inf=fopen(fileName_temp,"w"))==NULL){
        printf("The .inf file can't be created!\n");
        return -1;
    }
    fprintf(fp_inf, "hapmap\n");
    //    fprintf(fp_inf, "rs\talleles\tchr\tpos\tstrand\tassembly\tcenter\tprotLSID\tassayLSID\tpanel\tQCcode\t");
    
    /*get row*/
    struct hapmap a[2]={0};
    long filesize=0, filesize1=0;
    char ch=0, temp[1000]={0};
    fseek(fp_g,0,SEEK_END);
    filesize=ftell(fp_g);
    fseek(fp_g,0,SEEK_SET);
    while (ch!=0x0a&&ch!=0x0d) {//read first row
        fscanf(fp_g,"%s", temp);
        fprintf(fp_inf, "%s\t", temp);
        fread(&ch,1,1,fp_g);
        fseek(fp_g,-1,SEEK_CUR);
        row++;
    }
    fseek(fp_inf,-1,SEEK_CUR);
    fprintf(fp_inf, "\n");
    row=row-11;
    
    int n_row = 0, n_residue=0;
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    n_residue = 64*(n_row-1);
    
    int *geno = (int*)calloc(row, sizeof(int));
    unsigned long long int *a1 = (unsigned long long int*)calloc(n_row*2, sizeof(unsigned long long int));
    unsigned long long int *a0 = (unsigned long long int*)calloc(n_row*2, sizeof(unsigned long long int));
    int xx[1]={0};
    int i=0, j=0, m=1, temp1=0;
    int *na_position = (int*)calloc(row, sizeof(int));
    int na_counter=0, counter0=0, counter1=0, counter2=0, majority=0;
    n_marker=0;
    fprintf(fp_m, "rs\tchr\tpos\n");
    
    while (filesize1<filesize-2) {
        fscanf(fp_g,"%s%s%d%ld%s%s%s%s%s%s%s", a[0].rs, a[0].alleles, &a[0].chr, &a[0].pos, a[0].strand, a[0].assembly, a[0].center, a[0].protLSID, a[0].assayLSID, a[0].panel, a[0].QCcode);
        n_marker++;
        na_counter=0;
        counter0=0;
        counter1=0;
        counter2=0;
        for (i = 0; i < row; i++) {
            fscanf(fp_g,"%s", temp);
            if (temp[0]==a[0].alleles[0] && temp[1]==a[0].alleles[0]) {
                geno[i]=0;
                counter0++;
            }else if (temp[0]==a[0].alleles[0] && temp[1]==a[0].alleles[2]) {
                geno[i]=1;
                counter1++;
            }else if (temp[0]==a[0].alleles[2] && temp[1]==a[0].alleles[2]) {
                geno[i]=2;
                counter2++;
            }else {
                geno[i]=0;
                na_position[na_counter]=i;
                na_counter++;
            }
        }
        if (na_counter>0) {//impute missing value
            if (counter0<counter1) {
                majority = 1;
                temp1=counter1;
            }else {
                majority = 0;
                temp1=counter0;
            }
            if (temp1<counter2) {
                majority = 2;
            }
            for (i=0; i<na_counter; i++) {
                temp1=na_position[i];
                geno[temp1]=majority;
            }
        }
        for (i = 0; i < n_row; i++) {
            a1[i] = 0;
            a0[i] = 0;
        }
        for (j=0; j < n_row-1; j++) {
            temp1 = 64*j;
            for (i=0; i<64; i++) {
                if (geno[temp1+i]==0) {
                    a1[j] <<= 1;
                    a0[j] <<= 1;
                }else if (geno[temp1+i]==1) {
                    a1[j] <<= 1;
                    a0[j] <<= 1;
                    a0[j] = a0[j] | 1;
                }else if (geno[temp1+i]==2) {
                    a0[j] <<= 1;
                    a1[j] <<= 1;
                    a1[j] = a1[j] | 1;
                }
            }
        }
        j=n_row-1;
        for (i = n_residue; i < row; i++) {
            if (geno[i]==0) {
                a1[j] <<= 1;
                a0[j] <<= 1;
            }else if (geno[i]==1) {
                a1[j] <<= 1;
                a0[j] <<= 1;
                a0[j] = a0[j] | 1;
            }else if (geno[i]==2) {
                a0[j] <<= 1;
                a1[j] <<= 1;
                a1[j] = a1[j] | 1;
            }
        }
        xx[0] = 0;
        get_xx(a1, a0, n_row, m, xx);
        fwrite(a1, sizeof(unsigned long long int), m*n_row, fp_a1);
        fwrite(a0, sizeof(unsigned long long int), m*n_row, fp_a0);
        fwrite(xx, sizeof(int), m, fp_xx);
        fprintf(fp_m, "%s\t%d\t%ld\n", a[0].rs, a[0].chr, a[0].pos);
        fprintf(fp_inf, "%s\t%s\t%d\t%ld\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", a[0].rs, a[0].alleles, a[0].chr, a[0].pos, a[0].strand, a[0].assembly, a[0].center, a[0].protLSID, a[0].assayLSID, a[0].panel, a[0].QCcode);
        filesize1=ftell(fp_g);
    }
    
    free(a1);
    free(a0);
    free(geno);
    free(na_position);
    fclose(fp_g);
    fclose(fp_a1);
    fclose(fp_a0);
    fclose(fp_xx);
    fclose(fp_m);
    fclose(fp_inf);
    return 0;
}

int compress_bit(int m, char *input, char *output){
    /*compress numeric format to binary files*/
    int i=0, j=0, k=0, temp1=0, temp2=0, temp3=0, n_row=0;
    int n_marker=0, row=0, row_mt[2]={0}, file_type=1;
    FILE *fp_g=NULL, *fp_a1=NULL, *fp_a0=NULL, *fp_xx=NULL;
    char fileName_temp[STRING_LEN] = "";
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pre");
    if((fp_a1=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file pre can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pos");
    if((fp_a0=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file pos can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".val");
    if((fp_xx=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xx can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,input);
    strcat (fileName_temp,".dat");
    if((fp_g=fopen(fileName_temp,"r"))==NULL){
        printf("The genotype file doesn't exist!\n");
        return -1;
    }
    
    reading_trait3(input, row_mt,file_type);
    reading_trait1(input, row_mt,file_type);
    row=row_mt[0];
    n_marker=reading_map(input);
    //printf("\nThe number of marker = %d\n", n_marker);
    if (m > n_marker) {
        m = n_marker;
    }
    
    printf("number of individual is %d\nnumber of marker is %d\n",row, n_marker);
    int loop=0, n_loop=0, n_loop_residue=0;
    n_loop = n_marker/m;
    n_loop_residue = n_marker - m*n_loop;
    int n_char = 2 * row, n_residue=0;
    if ((row/64 * 64) != row) {
        n_row = (row/64) + 1;
    }
    else {
        n_row = row/64;
    }
    n_residue = 128*(n_row-1);
    
    unsigned long long int *a1 = (unsigned long long int*)calloc(n_row*m, sizeof(unsigned long long int));
    unsigned long long int *a0 = (unsigned long long int*)calloc(n_row*m, sizeof(unsigned long long int));
    char *buf = (char*)calloc(m*row*2, sizeof(char));
    int *xx = (int*)calloc(m, sizeof(int));
    
    for (loop = 0; loop < n_loop; loop++) {
        fread(buf, 1, m*row*2,fp_g);
        for (i = 0; i < n_row*m; i++) {
            a1[i] = 0;
            a0[i] = 0;
        }
        for (k=0; k<m; k++) {
            temp1 = n_row * k;
            temp2 = n_char *k;
            for (j=0; j < n_row-1; j++) {
                temp3 = 128*j;
                for (i=0; i<128; i++) {
                    if (buf[temp2+temp3+i]=='0') {
                        a1[temp1+j] <<= 1;
                        a0[temp1+j] <<= 1;
                    }
                    else if (buf[temp2+temp3+i]=='1') {
                        a1[temp1+j] <<= 1;
                        a0[temp1+j] <<= 1;
                        a0[temp1+j] = a0[temp1+j] | 1;
                    }
                    else if (buf[temp2+temp3+i]=='2') {
                        a1[temp1+j] <<= 1;
                        a0[temp1+j] <<= 1;
                        a1[temp1+j] = a1[temp1+j] | 1;
                    }
                }
            }
            for (i = temp2+n_residue; i < temp2+n_char; i++) {
                if (buf[i]=='0') {
                    a1[temp1+n_row-1] <<= 1;
                    a0[temp1+n_row-1] <<= 1;
                }
                else if (buf[i]=='1') {
                    a1[temp1+n_row-1] <<= 1;
                    a0[temp1+n_row-1] <<= 1;
                    a0[temp1+n_row-1] = a0[temp1+n_row-1] | 1;
                }
                else if (buf[i]=='2') {
                    a1[temp1+n_row-1] <<= 1;
                    a0[temp1+n_row-1] <<= 1;
                    a1[temp1+n_row-1] = a1[temp1+n_row-1] | 1;
                }
            }
        }
        /*get xx(bit)*/
        for (i = 0; i < m; i++) {
            xx[i] = 0;
        }
        get_xx(a1, a0, n_row, m, xx);
        fwrite(a1, sizeof(unsigned long long int), m*n_row, fp_a1);
        fwrite(a0, sizeof(unsigned long long int), m*n_row, fp_a0);
        fwrite(xx, sizeof(int), m, fp_xx);
    }
    if(n_loop_residue != 0){
        fread(buf, 1, n_loop_residue*row*2,fp_g);
        for (i = 0; i < n_row*n_loop_residue; i++) {
            a1[i] = 0;
            a0[i] = 0;
        }
        for (k=0; k<n_loop_residue; k++) {
            temp1 = n_row * k;
            temp2 = n_char *k;
            for (j=0; j < n_row-1; j++) {
                temp3 = 128*j;
                for (i=0; i<128; i++) {//change if to else if here
                    if (buf[temp2+temp3+i]=='0') {
                        a1[temp1+j] <<= 1;
                        a0[temp1+j] <<= 1;
                    }
                    else if (buf[temp2+temp3+i]=='1') {
                        a1[temp1+j] <<= 1;
                        a0[temp1+j] <<= 1;
                        a0[temp1+j] = a0[temp1+j] | 1;
                    }
                    else if (buf[temp2+temp3+i]=='2') {
                        a1[temp1+j] <<= 1;
                        a0[temp1+j] <<= 1;
                        a1[temp1+j] = a1[temp1+j] | 1;
                    }
                }
            }
            for (i = temp2+n_residue; i < temp2+n_char; i++) {
                if (buf[i]=='0') {
                    a1[temp1+n_row-1] <<= 1;
                    a0[temp1+n_row-1] <<= 1;
                }
                else if (buf[i]=='1') {
                    a1[temp1+n_row-1] <<= 1;
                    a0[temp1+n_row-1] <<= 1;
                    a0[temp1+n_row-1] = a0[temp1+n_row-1] | 1;
                }
                else if (buf[i]=='2') {
                    a1[temp1+n_row-1] <<= 1;
                    a0[temp1+n_row-1] <<= 1;
                    a1[temp1+n_row-1] = a1[temp1+n_row-1] | 1;
                }
            }
        }
        /*get xx(bit)*/
        for (i = 0; i < n_loop_residue; i++) {
            xx[i] = 0;
        }
        get_xx(a1, a0, n_row, n_loop_residue, xx);
        fwrite(a1, sizeof(unsigned long long int), n_loop_residue*n_row, fp_a1);
        fwrite(a0, sizeof(unsigned long long int), n_loop_residue*n_row, fp_a0);
        fwrite(xx, sizeof(int), n_loop_residue, fp_xx);
    }
    
    free(a1);
    free(a0);
    free(buf);
    free(xx);
    fclose(fp_g);
    fclose(fp_a1);
    fclose(fp_a0);
    fclose(fp_xx);
    return 0;
}


int compress_bit_g_e(int m, int num_enviro,char *input, char *output){
    /*compress numeric format to binary files*/
    int i=0, j=0, k=0, temp1=0, temp2=0, temp3=0, n_row=0;
    int d=0, dupl=num_enviro;
    int n_marker=0, row=0,row_mt[2]={0},file_type=1;
    int dupl_row=0, n_char=0, n_residue=0;
    int loop=0, n_loop=0, n_loop_residue=0;
    FILE *fp_g=NULL, *fp_a1=NULL, *fp_a0=NULL, *fp_xx=NULL;
    char fileName_temp[STRING_LEN] = "";

    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pre");
    if((fp_a1=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file pre can't be created!\n");
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".pos");
    if((fp_a0=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file pos can't be created!\n");
        fclose(fp_a1);
        return -1;
    }
    strcpy (fileName_temp,output);
    strcat (fileName_temp,".val");
    if((fp_xx=fopen(fileName_temp,"wb+"))==NULL){
        printf("The file xx can't be created!\n");
        fclose(fp_a1);
        fclose(fp_a0);
        return -1;
    }

    reading_trait3(input, row_mt,file_type);
    reading_trait1(input, row_mt,file_type);
    if (dupl <= 0) {
        printf("\nThe number of environments must be greater than 0!\n");
        fclose(fp_a1);
        fclose(fp_a0);
        fclose(fp_xx);
        return -1;
    }
    if(row_mt[0]!=row_mt[0]/num_enviro*num_enviro){
        printf("\n number of enviroment does not match the phenotype \n");
    }
    row=row_mt[0]/dupl;
    printf("\nThe number of individual in one environment = %d\n", row);
    n_marker=reading_map(input);
    printf("\nThe number of marker in one environment = %d\n", n_marker);
    dupl_row=dupl*row;
    if (m > n_marker) {
        m = n_marker;
    }

    printf("number of G&E individual is %d\nnumber of G&E marker is %d\n",dupl*row, dupl*n_marker);
    n_loop = n_marker/m;
    n_loop_residue = n_marker - m*n_loop;
    n_char = 2 * dupl_row;
    if ((dupl_row/64 * 64) != dupl_row) {
        n_row = (dupl_row/64) + 1;
    }
    else {
        n_row = dupl_row/64;
    }
    n_residue = 128*(n_row-1);

    strcpy (fileName_temp,input);
    strcat (fileName_temp,".dat");
    if((fp_g=fopen(fileName_temp,"rb"))==NULL){
        printf("The genotype file doesn't exist!\n");
        fclose(fp_a1);
        fclose(fp_a0);
        fclose(fp_xx);
        return -1;
    }

    unsigned long long int *a1 = (unsigned long long int*)calloc(m*n_row, sizeof(unsigned long long int));
    unsigned long long int *a0 = (unsigned long long int*)calloc(m*n_row, sizeof(unsigned long long int));
    char *buf = (char*)calloc(m*row*2, sizeof(char));
    int *xx = (int*)calloc(m, sizeof(int));
    char *orignal=(char*)calloc(m*dupl_row*2, sizeof(char));
    if (a1 == NULL || a0 == NULL || buf == NULL || xx == NULL || orignal == NULL) {
        printf("Memory allocation failed in compress_bit_g_e!\n");
        free(a1);
        free(a0);
        free(buf);
        free(xx);
        free(orignal);
        fclose(fp_g);
        fclose(fp_a1);
        fclose(fp_a0);
        fclose(fp_xx);
        return -1;
    }
    for (i = 0; i < m; i++) {
        xx[i] = 0;
    }

    for(d=0; d<dupl; d++){
        if (fseek(fp_g, 0, SEEK_SET) != 0) {
            free(a1);
            free(a0);
            free(buf);
            free(xx);
            free(orignal);
            fclose(fp_g);
            fclose(fp_a1);
            fclose(fp_a0);
            fclose(fp_xx);
            return -1;
        }

        for(loop=0; loop<n_loop; loop++){
            size_t expected = (size_t)m*(size_t)row*2;
            size_t bytes_read = fread(buf, 1, expected, fp_g);
            char sep = (bytes_read > 1 ? buf[1] : ' ');
            if (bytes_read != expected) {
                printf("Unexpected genotype file length in compress_bit_g_e!\n");
                free(a1);
                free(a0);
                free(buf);
                free(xx);
                free(orignal);
                fclose(fp_g);
                fclose(fp_a1);
                fclose(fp_a0);
                fclose(fp_xx);
                return -1;
            }
            for(i=0; i<m*dupl_row*2; i++){
                if(i/2*2!=i){
                    orignal[i]=sep;
                }
                else{
                    orignal[i]='0';
                }
            }
            for(j=0; j<m; j++){
                for(i=0; i<row*2-1; i++){
                    if(d==0){
                        for(k=0; k<dupl; k++){
                            orignal[i+j*2*dupl_row+k*2*row]=buf[i+j*2*row];
                        }
                    }else{
                        orignal[i+j*2*dupl_row+d*2*row]=buf[i+j*2*row];
                    }
                }
            }

            for (i = 0; i < n_row*m; i++) {
                a1[i] = 0;
                a0[i] = 0;
            }

            for (k=0; k<m; k++) {
                temp1 = n_row * k;
                temp2 = n_char *k;
                for (j=0; j < n_row-1; j++) {
                    temp3 = 128*j;
                    for (i=0; i<128; i++) {
                        if (orignal[temp2+temp3+i]=='0') {
                            a1[temp1+j] <<= 1;
                            a0[temp1+j] <<= 1;
                        }
                        else if (orignal[temp2+temp3+i]=='1') {
                            a1[temp1+j] <<= 1;
                            a0[temp1+j] <<= 1;
                            a0[temp1+j] = a0[temp1+j] | 1;
                        }
                        else if (orignal[temp2+temp3+i]=='2') {
                            a1[temp1+j] <<= 1;
                            a0[temp1+j] <<= 1;
                            a1[temp1+j] = a1[temp1+j] | 1;
                        }
                    }
                }
                for (i = temp2+n_residue; i < temp2+n_char; i++) {
                    if (orignal[i]=='0') {
                        a1[temp1+n_row-1] <<= 1;
                        a0[temp1+n_row-1] <<= 1;
                    }
                    else if (orignal[i]=='1') {
                        a1[temp1+n_row-1] <<= 1;
                        a0[temp1+n_row-1] <<= 1;
                        a0[temp1+n_row-1] = a0[temp1+n_row-1] | 1;
                    }
                    else if (orignal[i]=='2') {
                        a1[temp1+n_row-1] <<= 1;
                        a0[temp1+n_row-1] <<= 1;
                        a1[temp1+n_row-1] = a1[temp1+n_row-1] | 1;
                    }
                }
            }

            for (i = 0; i < m; i++) {
                xx[i] = 0;
            }
            get_xx(a1, a0, n_row, m, xx);
            fwrite(a1, sizeof(unsigned long long int), m*n_row, fp_a1);
            fwrite(a0, sizeof(unsigned long long int), m*n_row, fp_a0);
            fwrite(xx, sizeof(int), m, fp_xx);
        }

        if(n_loop_residue != 0){
            size_t expected = (size_t)n_loop_residue*(size_t)row*2;
            size_t bytes_read = fread(buf, 1, expected, fp_g);
            char sep = (bytes_read > 1 ? buf[1] : ' ');
            if (bytes_read != expected) {
                printf("Unexpected genotype residue length in compress_bit_g_e!\n");
                free(a1);
                free(a0);
                free(buf);
                free(xx);
                free(orignal);
                fclose(fp_g);
                fclose(fp_a1);
                fclose(fp_a0);
                fclose(fp_xx);
                return -1;
            }
            for(i=0; i<n_loop_residue*dupl_row*2; i++){
                if(i/2*2!=i){
                    orignal[i]=sep;
                }
                else{
                    orignal[i]='0';
                }
            }
            for(j=0; j<n_loop_residue; j++){
                for(i=0; i<row*2-1; i++){
                    if(d==0){
                        for(k=0; k<dupl; k++){
                            orignal[i+j*2*dupl_row+k*2*row]=buf[i+j*2*row];
                        }
                    }else{
                        orignal[i+j*2*dupl_row+d*2*row]=buf[i+j*2*row];
                    }
                }
            }
            for (i = 0; i < n_row*n_loop_residue; i++) {
                a1[i] = 0;
                a0[i] = 0;
            }
            for (k=0; k<n_loop_residue; k++) {
                temp1 = n_row * k;
                temp2 = n_char *k;
                for (j=0; j < n_row-1; j++) {
                    temp3 = 128*j;
                    for (i=0; i<128; i++) {
                        if (orignal[temp2+temp3+i]=='0') {
                            a1[temp1+j] <<= 1;
                            a0[temp1+j] <<= 1;
                        }
                        else if (orignal[temp2+temp3+i]=='1') {
                            a1[temp1+j] <<= 1;
                            a0[temp1+j] <<= 1;
                            a0[temp1+j] = a0[temp1+j] | 1;
                        }
                        else if (orignal[temp2+temp3+i]=='2') {
                            a1[temp1+j] <<= 1;
                            a0[temp1+j] <<= 1;
                            a1[temp1+j] = a1[temp1+j] | 1;
                        }
                    }
                }
                for (i = temp2+n_residue; i < temp2+n_char; i++) {
                    if (orignal[i]=='0') {
                        a1[temp1+n_row-1] <<= 1;
                        a0[temp1+n_row-1] <<= 1;
                    }
                    else if (orignal[i]=='1') {
                        a1[temp1+n_row-1] <<= 1;
                        a0[temp1+n_row-1] <<= 1;
                        a0[temp1+n_row-1] = a0[temp1+n_row-1] | 1;
                    }
                    else if (orignal[i]=='2') {
                        a1[temp1+n_row-1] <<= 1;
                        a0[temp1+n_row-1] <<= 1;
                        a1[temp1+n_row-1] = a1[temp1+n_row-1] | 1;
                    }
                }
            }
            for (i = 0; i < n_loop_residue; i++) {
                xx[i] = 0;
            }
            get_xx(a1, a0, n_row, n_loop_residue, xx);
            fwrite(a1, sizeof(unsigned long long int), n_loop_residue*n_row, fp_a1);
            fwrite(a0, sizeof(unsigned long long int), n_loop_residue*n_row, fp_a0);
            fwrite(xx, sizeof(int), n_loop_residue, fp_xx);
        }
    }

    free(a1);
    free(a0);
    free(buf);
    free(orignal);
    if(xx!=NULL){
        free(xx);
        xx=NULL;
    }
    fclose(fp_g);
    fclose(fp_a1);
    fclose(fp_a0);
    fclose(fp_xx);
    return 0;
}

int count_plink_rows(char *input){
    FILE *fp=NULL;
    int row=0, ch=0, last_char='\n';
    char fileName_temp[STRING_LEN] = "";
    strcpy(fileName_temp, input);
    strcat(fileName_temp, ".fam");
    if((fp=fopen(fileName_temp,"r"))==NULL){
        return -1;
    }
    while((ch=fgetc(fp))!=EOF){
        last_char = ch;
        if(ch=='\n') row++;
    }
    if(last_char!='\n') row++;
    fclose(fp);
    return row;
}

int compress_plink_g_e_binary(int num_enviro, char *plink_prefix, char *input, char *output){
    int i=0, j=0, e=0, temp1=0, temp2=0, n_row_in=0, n_row_out=0, n_residue_in=0, n_residue_out=0;
    int row=0, dupl_row=0, n_marker=0, xx=0;
    FILE *fp_a1_in=NULL, *fp_a0_in=NULL, *fp_a1_out=NULL, *fp_a0_out=NULL, *fp_xx_out=NULL;
    char fileName_temp[STRING_LEN] = "";
    unsigned long long int *a1_in=NULL, *a0_in=NULL, *a1_out=NULL, *a0_out=NULL;
    int *genotype_in=NULL, *genotype_out=NULL;

    if (num_enviro <= 0) {
        printf("The number of environments must be greater than 0!\n");
        return -1;
    }

    row = count_plink_rows(plink_prefix);
    if (row <= 0) {
        printf("Cannot count individuals from .fam file!\n");
        return -1;
    }
    n_marker = reading_map(input);
    if (n_marker <= 0) {
        printf("Cannot count markers from .map file!\n");
        return -1;
    }

    dupl_row = row*num_enviro;
    n_row_in = (row/64*64==row)?(row/64):(row/64+1);
    n_row_out = (dupl_row/64*64==dupl_row)?(dupl_row/64):(dupl_row/64+1);
    n_residue_in = 64*(n_row_in-1);
    n_residue_out = 64*(n_row_out-1);

    strcpy(fileName_temp, input);
    strcat(fileName_temp, ".pre");
    if((fp_a1_in=fopen(fileName_temp,"rb"))==NULL){
        printf("The file pre can't be opened!\n");
        return -1;
    }
    strcpy(fileName_temp, input);
    strcat(fileName_temp, ".pos");
    if((fp_a0_in=fopen(fileName_temp,"rb"))==NULL){
        fclose(fp_a1_in);
        printf("The file pos can't be opened!\n");
        return -1;
    }
    strcpy(fileName_temp, output);
    strcat(fileName_temp, ".pre");
    if((fp_a1_out=fopen(fileName_temp,"wb+"))==NULL){
        fclose(fp_a1_in);
        fclose(fp_a0_in);
        printf("The file pre can't be created!\n");
        return -1;
    }
    strcpy(fileName_temp, output);
    strcat(fileName_temp, ".pos");
    if((fp_a0_out=fopen(fileName_temp,"wb+"))==NULL){
        fclose(fp_a1_in);
        fclose(fp_a0_in);
        fclose(fp_a1_out);
        printf("The file pos can't be created!\n");
        return -1;
    }
    strcpy(fileName_temp, output);
    strcat(fileName_temp, ".val");
    if((fp_xx_out=fopen(fileName_temp,"wb+"))==NULL){
        fclose(fp_a1_in);
        fclose(fp_a0_in);
        fclose(fp_a1_out);
        fclose(fp_a0_out);
        printf("The file val can't be created!\n");
        return -1;
    }

    a1_in = (unsigned long long int*)calloc(n_row_in, sizeof(unsigned long long int));
    a0_in = (unsigned long long int*)calloc(n_row_in, sizeof(unsigned long long int));
    a1_out = (unsigned long long int*)calloc(n_row_out, sizeof(unsigned long long int));
    a0_out = (unsigned long long int*)calloc(n_row_out, sizeof(unsigned long long int));
    genotype_in = (int*)calloc(row, sizeof(int));
    genotype_out = (int*)calloc(dupl_row, sizeof(int));
    if(a1_in==NULL || a0_in==NULL || a1_out==NULL || a0_out==NULL || genotype_in==NULL || genotype_out==NULL){
        printf("Memory allocation failed in compress_plink_g_e_binary!\n");
        if (a1_in) free(a1_in);
        if (a0_in) free(a0_in);
        if (a1_out) free(a1_out);
        if (a0_out) free(a0_out);
        if (genotype_in) free(genotype_in);
        if (genotype_out) free(genotype_out);
        fclose(fp_a1_in);
        fclose(fp_a0_in);
        fclose(fp_a1_out);
        fclose(fp_a0_out);
        fclose(fp_xx_out);
        return -1;
    }

    for(i=0; i<n_marker; i++){
        fread(a1_in, sizeof(unsigned long long int), n_row_in, fp_a1_in);
        fread(a0_in, sizeof(unsigned long long int), n_row_in, fp_a0_in);
        uncompress_bit(1, n_row_in, row, genotype_in, a1_in, a0_in);

        for(e=0; e<num_enviro; e++){
            for(j=0; j<dupl_row; j++){
                genotype_out[j]=0;
            }
            if(e==0){
                for(j=0; j<row; j++){
                    for(temp1=0; temp1<num_enviro; temp1++){
                        genotype_out[temp1*row+j]=genotype_in[j];
                    }
                }
            }else{
                for(j=0; j<row; j++){
                    genotype_out[e*row+j]=genotype_in[j];
                }
            }

            for(j=0; j<n_row_out; j++){
                a1_out[j]=0;
                a0_out[j]=0;
            }
            for (j=0; j < n_row_out-1; j++) {
                temp1 = 64*j;
                for (temp2=0; temp2<64; temp2++) {
                    if (genotype_out[temp1+temp2]==0) {
                        a1_out[j] <<= 1;
                        a0_out[j] <<= 1;
                    }else if (genotype_out[temp1+temp2]==1) {
                        a1_out[j] <<= 1;
                        a0_out[j] <<= 1;
                        a0_out[j] = a0_out[j] | 1;
                    }else if (genotype_out[temp1+temp2]==2) {
                        a0_out[j] <<= 1;
                        a1_out[j] <<= 1;
                        a1_out[j] = a1_out[j] | 1;
                    }
                }
            }
            for (j = n_residue_out; j < dupl_row; j++) {
                if (genotype_out[j]==0) {
                    a1_out[n_row_out-1] <<= 1;
                    a0_out[n_row_out-1] <<= 1;
                }else if (genotype_out[j]==1) {
                    a1_out[n_row_out-1] <<= 1;
                    a0_out[n_row_out-1] <<= 1;
                    a0_out[n_row_out-1] = a0_out[n_row_out-1] | 1;
                }else if (genotype_out[j]==2) {
                    a0_out[n_row_out-1] <<= 1;
                    a1_out[n_row_out-1] <<= 1;
                    a1_out[n_row_out-1] = a1_out[n_row_out-1] | 1;
                }
            }
            xx = 0;
            get_xx(a1_out, a0_out, n_row_out, 1, &xx);
            fwrite(a1_out, sizeof(unsigned long long int), n_row_out, fp_a1_out);
            fwrite(a0_out, sizeof(unsigned long long int), n_row_out, fp_a0_out);
            fwrite(&xx, sizeof(int), 1, fp_xx_out);
        }
    }

    free(a1_in);
    free(a0_in);
    free(a1_out);
    free(a0_out);
    free(genotype_in);
    free(genotype_out);
    fclose(fp_a1_in);
    fclose(fp_a0_in);
    fclose(fp_a1_out);
    fclose(fp_a0_out);
    fclose(fp_xx_out);

    /* copy the marker map (rs chr pos) produced by plink() to <output>.map
     * so gwas_all() can read it without requiring a user-provided .map file. */
    {
        FILE *fp_map_in = NULL, *fp_map_out = NULL;
        int ch_map = 0;
        strcpy(fileName_temp, input);
        strcat(fileName_temp, ".map");
        fp_map_in = fopen(fileName_temp, "r");
        strcpy(fileName_temp, output);
        strcat(fileName_temp, ".map");
        fp_map_out = fopen(fileName_temp, "w");
        if (fp_map_in != NULL && fp_map_out != NULL) {
            while ((ch_map = fgetc(fp_map_in)) != EOF) {
                fputc(ch_map, fp_map_out);
            }
        }
        if (fp_map_in != NULL) fclose(fp_map_in);
        if (fp_map_out != NULL) fclose(fp_map_out);
    }
    return 0;
}


int main(int argc, char *argv[]) {
    
    double bin_size[30] = {1e-6};
    int bin_selection_storage[100] = {10,20,30,40,50,60,70,80,90,100}, bin_selection = 1e9;
    int length_bin_p[30]={0};
    int length_bin_selection = 10;
    int length_bin_size = 1;
    int m=1000, trait=1, max_loop=10;
    int prior_index = 0;
    int function_index = 3;//1 is glm; 4 is only add cov into 1th iteration; 3 is add cov into each iteration;
    double cutoff_bon = 1;//cutoff of pvalue after 1th iteration;
    int prior[100] = {0};
    int parallel=0;//0 is gwas with single thread; 1 is gwas with CPU
    int host=1;//0 is GPU, 1 is CPU
    int device=0;//device number, start from 0
    char fileName_input[STRING_LEN] = "myData";
    char fileName_output[STRING_LEN] = "myData";
    char fileName_binary[STRING_LEN] = "myData";
    char fileName_temp[STRING_LEN];
    int i=0, j=0, compress=0, multi_file=0, recode=0, gwas=0, interaction=0,num_enviro=1;
    //    multi_file=5;
    //    gwas=1;
    //    parallel=1;
    //    max_loop=2;
    //    function_index=1;
    //    recode = 1;
    //    compress = 2;
    
    
    char *s1, *s2, *s3, *s4, *s5, *s6, *s7, *s8, *s9, *s10, *s11, *s12, *s13, *s14, *s15, *s16, *s17, *s18, *s19, *s20, *s21, *s22, *s23, *s24;
    s1 = "--file";
    s2 = "--out";
    s3 = "--bin_size";
    s4 = "--bin_selection";
    s5 = "--cycle_size";
    s6 = "--max_loop";
    s7 = "--trait";
    s8 = "--compress";
    s9 = "--glm";
    s10 = "--prior";
    s11 = "--vcf";
    s12 = "--hapmap";
    s13 = "--parallel";
    s14 = "--recode";
    s15 = "--gwas";
    s16 = "--plink";
    s17 = "--numeric";
    s18 = "--binary";
    s19 = "--host";
    s20 = "--device";
    s21 = "--cov";
    s22 = "--cutoff";
    s23 = "--interaction";
    s24 = "--enviroment";
    printf("**************************\n*   GbyE v1.1 start    *\n**************************\n");
    printf("****************************************************************\n*   GbyE is written by Jiabo Wang and designed by Zhiwu Zhang  *\n*  Please visit zzlab.net to get more information about GbyE  *\n****************************************************************\n\n");
    if(read_UUID())
        return 0;
    printf("update date:%s\n", UPDATE_DATE);
    printf("release version:%s\n", GBYE_VERSION);
    printf("\nInput arguments:  ");
    for (i = 0; i < argc; i++) {
        if (strncmp(s1, argv[i], 6)==0) {
            snprintf(fileName_input, sizeof(fileName_input), "%s", argv[i+1]);
            snprintf(fileName_output, sizeof(fileName_output), "%s", argv[i+1]);
            snprintf(fileName_binary, sizeof(fileName_binary), "%s", argv[i+1]);
            printf(" --file %s", fileName_input);
        }
        if (strncmp(s2, argv[i], 5)==0) {
            snprintf(fileName_output, sizeof(fileName_output), "%s", argv[i+1]);
            printf(" --out %s", fileName_output);
        }
        if (strncmp(s3, argv[i], 10)==0) {
            length_bin_size = atoi(argv[i+1]);
            for (j=0; j<length_bin_size; j++) {
                bin_size[j] = atof(argv[i+j+2]);
            }
        }
        if (strncmp(s4, argv[i], 15)==0) {
            length_bin_selection = atoi(argv[i+1]);
            for (j=0; j<length_bin_selection; j++) {
                bin_selection_storage[j] = atoi(argv[i+j+2]);
            }
            bin_selection = bin_selection_storage[0];
        }
        if (strncmp(s5, argv[i], 12)==0) {
            m = atoi(argv[i+1]);
        }
        if (strncmp(s6, argv[i], 10)==0) {
            max_loop = atoi(argv[i+1]);
        }
        if (strncmp(s7, argv[i], 7)==0) {
            trait = atoi(argv[i+1]);
            printf(" --trait %d", trait);
        }
        if (strncmp(s8, argv[i], 10)==0) {
            compress = 1;
            printf(" --compress %d", compress);
        }
        if (strncmp(s9, argv[i], 5)==0) {
            function_index = 1;
        }
        if (strncmp(s10, argv[i], 7)==0) {
            prior_index = atoi(argv[i+1]);
            for (j=0; j<prior_index; j++) {
                prior[j] = atoi(argv[i+j+2]);
            }
        }
        if (strncmp(s11, argv[i], 5)==0) {
            
            multi_file = 2;
        }
        if (strncmp(s12, argv[i], 8)==0) {
            multi_file = 1;
        }
        if (strncmp(s13, argv[i], 10)==0) {
            parallel = atoi(argv[i+1]);
            printf(" --parallel %d", parallel);
        }
        if (strncmp(s14, argv[i], 8)==0) {
            recode = 1;
            compress = 2;
        }
        if (strncmp(s15, argv[i], 6)==0) {
            gwas = 1;
        }
        if (strncmp(s16, argv[i], 7)==0) {
            multi_file = 3;
        }
        if (strncmp(s17, argv[i], 9)==0) {
            multi_file = 4;
            printf(" --numeric");
        }
        if (strncmp(s18, argv[i], 8)==0) {
            multi_file = 5;
            printf(" --binary");
        }
        if (strncmp(s19, argv[i], 6)==0) {
            host = atoi(argv[i+1]);
        }
        if (strncmp(s20, argv[i], 8)==0) {
            device = atoi(argv[i+1])-1;
        }
        if (strncmp(s21, argv[i], 5)==0) {
            function_index = atoi(argv[i+1])+2;//1 is cov_each, 2 is cov_1th
        }
        if (strncmp(s22, argv[i], 8)==0) {
            cutoff_bon = atof(argv[i+1]);
        }
        if (strncmp(s23, argv[i], 13)==0) {
            interaction = 1;
            num_enviro = atoi(argv[i+1]);
            printf(" --interaction %d", num_enviro);
        }
        if (strncmp(s24, argv[i], 12)==0) {
            int e_a[num_enviro];
            for(j=0;j<num_enviro;j++)
            {
                e_a[j]= atoi(argv[i+1+j]);
                printf(" --enviroment %d", e_a[j]);
            }
        }
    }
    
    if (gwas==1 && max_loop < 6) {
        printf("\nWarning: current --max_loop is %d. Too few BLINK iterations can retain excess candidate QTNs and inflate apparent false positives in quick tests.\n", max_loop);
        printf("For fair power/FDR evaluation, please use a fuller setting such as --max_loop 10.\n");
    }
    
    printf("\none cycle include %d SNPs inside!\n", m);
    long start1=0, finish1=0, duration1=0;
    start1 = time((time_t*)NULL);
    /*dataset editing*/
    /*start compress loop*/
    if (compress==0&&multi_file==1) {
        if (hapmap(fileName_input, fileName_output)!=0) {
            printf("\nThe compressed binary files can't be created!\n");
            return -1;
        }
        snprintf(fileName_binary, sizeof(fileName_binary), "%s", fileName_output);
    }else if (compress==0&&multi_file==2) {
        if (vcf(fileName_input, fileName_output)!=0) {
            printf("\nThe compressed binary files can't be created!\n");
            return -1;
        }
        snprintf(fileName_binary, sizeof(fileName_binary), "%s", fileName_output);
    }else if (compress==1&&multi_file==1) {
        if (hapmap(fileName_input, fileName_output)==0) {
            printf("\n==The compressed binary files have been created successfully!==\n");
            return 0;
        }else {
            printf("\nThe compressed binary files can't be created!\n");
            return -1;
        }
    }else if (compress==1&&multi_file==2) {
        if (vcf(fileName_input, fileName_output)==0) {
            printf("\n==The compressed binary files have been created successfully!==\n");
            return 0;
        }else {
            printf("\nThe compressed binary files can't be created!\n");
            return -1;
        }
    }else if (interaction==1&&multi_file==3) {
        char fileName_binary_tmp[STRING_LEN] = "";
        snprintf(fileName_binary_tmp, sizeof(fileName_binary_tmp), "%s__plink_tmp", fileName_output);
        if (plink(fileName_input, fileName_binary_tmp)!=0) {
            printf("\nThe compressed binary files can't be created!\n");
            return -1;
        }
        if (compress_plink_g_e_binary(num_enviro, fileName_input, fileName_binary_tmp, fileName_output)!=0) {
            printf("\nThe G&E compressed binary files can't be created!\n");
            strcpy (fileName_temp,fileName_binary_tmp);
            strcat (fileName_temp,".pre");
            remove(fileName_temp);
            strcpy (fileName_temp,fileName_binary_tmp);
            strcat (fileName_temp,".pos");
            remove(fileName_temp);
            strcpy (fileName_temp,fileName_binary_tmp);
            strcat (fileName_temp,".val");
            remove(fileName_temp);
            strcpy (fileName_temp,fileName_binary_tmp);
            strcat (fileName_temp,".map");
            remove(fileName_temp);
            return -1;
        }
        strcpy (fileName_temp,fileName_binary_tmp);
        strcat (fileName_temp,".pre");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_binary_tmp);
        strcat (fileName_temp,".pos");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_binary_tmp);
        strcat (fileName_temp,".val");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_binary_tmp);
        strcat (fileName_temp,".map");
        remove(fileName_temp);
        snprintf(fileName_binary, sizeof(fileName_binary), "%s", fileName_output);
    }else if (compress==0&&multi_file==3) {
        if (plink(fileName_input, fileName_output)!=0) {
            printf("\nThe compressed binary files can't be created!\n");
            return -1;
        }
        snprintf(fileName_binary, sizeof(fileName_binary), "%s", fileName_output);
    }else if (compress==1&&multi_file==3) {
        if (plink(fileName_input, fileName_output)==0) {
            printf("\n==The compressed binary files have been created successfully!==\n");
            return 0;
        }else {
            printf("\nThe compressed binary files can't be created!\n");
            return -1;
        }
    }else if (interaction==1&&multi_file==4) {
        if (compress_bit_g_e(m, num_enviro,fileName_input, fileName_output)==0) {
            printf("\n==The G&E compressed binary files have been created successfully!==\n");
            snprintf(fileName_binary, sizeof(fileName_binary), "%s", fileName_output);
            //compress_bit_g_e(m, num_enviro,fileName_input, fileName_input);
            //return 0;
        }else {
            printf("\nThe G&E compressed binary files can't be created!\n");
            return -1;
        }
    }else if (interaction==0&&multi_file==4) {
        if (compress_bit_g_e(m, num_enviro,fileName_input, fileName_output)!=0) {
            printf("\nThe G&E compressed binary files can't be created!\n");
            return -1;
        }
        snprintf(fileName_binary, sizeof(fileName_binary), "%s", fileName_output);
    }else if (interaction==0&&multi_file==5) {
        printf("\nThe input files is compressed binary files!\n");
        snprintf(fileName_binary, sizeof(fileName_binary), "%s", fileName_input);
    }else if (recode==1) {
        if (convert_back(multi_file,fileName_input,fileName_output)==0) {
            printf("\n==The txt files have been converted back successfully!==\n");
            return 0;
        }
    }else {
        printf("\nPlease specify one of the types of input files as following!\n");
        printf("\n--vcf\n--hapmap\n--plink\n--numeric\n--binary\n");
    }
    /*end compress loop*/
    
    if (gwas==1) {
        gwas_all(fileName_input, fileName_binary, parallel, trait, m, max_loop, prior, prior_index, bin_size,
                 length_bin_size, bin_selection_storage, length_bin_selection, length_bin_p, bin_selection, host, device, function_index, cutoff_bon,num_enviro);
    }
    
    if (gwas==1&&multi_file!=5) {
        strcpy (fileName_temp,fileName_binary);
        strcat (fileName_temp,".pre");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_binary);
        strcat (fileName_temp,".pos");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_binary);
        strcat (fileName_temp,".val");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_input);
        strcat (fileName_temp,"_1.txt");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_binary);
        strcat (fileName_temp,"_1.map");
        remove(fileName_temp);
    }
    if (interaction==0&&multi_file>0) {
        strcpy (fileName_temp,fileName_input);
        strcat (fileName_temp,".inf");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_input);
        strcat (fileName_temp,"_1.txt");
        remove(fileName_temp);
        strcpy (fileName_temp,fileName_input);
        strcat (fileName_temp,"_1.map");
        remove(fileName_temp);
    }
    finish1 = time((time_t*)NULL);
    duration1 = finish1 - start1;
    printf( "All the time consumption = %ld seconds\n", duration1);
    return 0;
}
