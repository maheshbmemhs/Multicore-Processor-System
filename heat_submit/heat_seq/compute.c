#include <time.h>
#include <math.h>
#include <stdbool.h>
#include <string.h>
#include <stdlib.h>
#include <limits.h>
#include <stdio.h>
#include <float.h>
#include <time.h>

#include "compute.h"
#include "fail.h"
#include "input.h"
#include "annotation.h"

/* ... */

void do_compute(const struct parameters* p, struct results *r) {
    /* ... */
    
    size_t N = p->N;
    size_t M = p->M;

    double* t = malloc((N + 2) * M  * sizeof(double));
    double* t_new = malloc((N + 2) * M * sizeof(double));

    for(size_t i = 0; i < N*M; i++) {
        t[i+M] = p->tinit[i];
    }
    for(size_t i = 0; i < M; i++) {
        t[i] = t[i+M]; // 1st row = 2nd row
        t[(N+1)*M + i] = t[N*M + i]; // last row = last-1 row
        t_new[i] = t[i]; // initialize t_new's halo rows
        t_new[(N+1)*M + i] = t[N*M + i];
    }

    double w_direct = sqrt(2.0) / (sqrt(2.0) + 1.0);
    double w_diag   = 1.0 / (sqrt(2.0) + 1.0);

    size_t iter;
    clock_t start = clock();
    double maxdiff = 0.0;
    for (iter = 0; iter < p->maxiter; iter++) 
    {
        
        double in_loop_maxdiff = 0.0;
        for (size_t i = 1; i <= N; i++) 
        {
            for (size_t j = 0; j < M; j++) 
            {

                int jm1 = (j == 0) ? M-1 : j-1;
                int jp1 = (j == M-1) ? 0 : j+1;

                
                int im1 = i-1;
                int ip1 = i+1;

                double center = t[i*M + j];
                double c = p->conductivity[(i-1)*M + j];

                double direct =t[im1*M + j] + t[ip1*M + j] + t[i*M + jm1] + t[i*M + jp1];

                double diag = t[im1*M + jm1] + t[im1*M + jp1] + t[ip1*M + jm1] + t[ip1*M + jp1];

                double new_val = c * center + (1.0 - c) * ((w_direct/4.0) * direct + (w_diag/4.0) * diag);

                t_new[i*M + j] = new_val;

                double diff = fabs(new_val - center);
                if (diff > in_loop_maxdiff) 
                    in_loop_maxdiff = diff;
            }
        }
        maxdiff = in_loop_maxdiff;
        double *tmp = t;
        t = t_new;
        t_new = tmp;

        if (in_loop_maxdiff < p->threshold) 
            break;
        
        if((iter+1)%p->period==0)
        {   clock_t end = clock();
            double tmin = t[M];
            double tmax = t[M];
            double sum = 0.0;

            for (size_t i = 0; i < N * M; i++) 
            {
                double val = t[i+M];
                if (val < tmin) 
                    tmin = val;
                if (val > tmax) 
                    tmax = val;
                sum += val;
            }

            r->tmin = tmin;
            r->tmax = tmax;
            r->tavg = sum / (N * M);
            r->time = (double)(end- start);
            r->niter = iter+1;
            r->maxdiff = maxdiff;
            report_results(p,r);
        }
    }


    clock_t end = clock();
    double tmin = t[M];
    double tmax = t[M];
    double sum = 0.0;

    for (size_t i = 0; i < N * M; i++) 
    {
        double val = t[i+M];
        if (val < tmin) 
            tmin = val;
        if (val > tmax) 
            tmax = val;
        sum += val;
    }

    r->tmin = tmin;
    r->tmax = tmax;
    r->tavg = sum / (N * M);
    r->time = (double)(end- start);
    r->niter = iter;
    r->maxdiff = maxdiff;
}

