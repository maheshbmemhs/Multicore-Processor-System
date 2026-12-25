#include <time.h>
#include <math.h>
#include <stdbool.h>
#include <string.h>
#include <stdlib.h>
#include <limits.h>
#include <stdio.h>
#include <float.h>
#include <time.h>
#include <omp.h>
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

    size_t iter = 0;
    int converged = 0;

    omp_set_num_threads(p->nthreads);
    
    double tmin, tmax, sum;
    double maxdiff = 0.0;
    double in_loop_maxdiff;
    double tmin_local;
    double tmax_local;
    double sum_local;

    double start = omp_get_wtime();
    #pragma omp parallel shared(in_loop_maxdiff, tmin_local, tmax_local, sum_local)
    {
    #pragma omp single
    {    
    start = omp_get_wtime();
    }
    while (iter < p->maxiter && !converged) 
    {
        // Reset reduction variables at start of each iteration
        #pragma omp single
        {
            in_loop_maxdiff = 0.0;
            tmin_local = DBL_MAX;
            tmax_local = -DBL_MAX;
            sum_local = 0.0;
        }
        
        #pragma omp for reduction(max:in_loop_maxdiff) reduction(min:tmin_local) reduction(max:tmax_local) reduction(+:sum_local) schedule(dynamic)
        for (size_t i = 1; i <= N; i++) //for (size_t j = 0; j < M; j++)  
        {   
            // #pragma omp for reduction(max:in_loop_maxdiff) reduction(min:tmin_local) reduction(max:tmax_local) reduction(+:sum_local) schedule(static)
            for (size_t j = 0; j < M; j++) //for (size_t i = 1; i <= N; i++)
            {

                int jm1 = (j == 0) ? M-1 : j-1;
                int jp1 = (j == M-1) ? 0 : j+1;

                int im1 = i-1;
                int ip1 = i+1;

                start_roi();
                double center = t[i*M + j];
                double c = p->conductivity[(i-1)*M + j];
                double direct =t[im1*M + j] + t[ip1*M + j] + t[i*M + jm1] + t[i*M + jp1];

                double diag = t[im1*M + jm1] + t[im1*M + jp1] + t[ip1*M + jm1] + t[ip1*M + jp1];

                double new_val = c * center + (1.0 - c) * ((w_direct/4.0) * direct + (w_diag/4.0) * diag);

                t_new[i*M + j] = new_val;
                end_roi();

                double diff = fabs(new_val - center);
                if (diff > in_loop_maxdiff) 
                    in_loop_maxdiff = diff;

                double val = new_val;
                if (val < tmin_local) 
                    tmin_local = val;
                if (val > tmax_local) 
                    tmax_local = val;
                sum_local += val;
            }
        }

        #pragma omp single
        {
            double *tmp = t;
            t = t_new;
            t_new = tmp;

            tmin = tmin_local;
            tmax = tmax_local;
            sum = sum_local;
            maxdiff = in_loop_maxdiff;

            if (in_loop_maxdiff < p->threshold) 
                converged = 1;
            
            if((iter+1)%p->period==0)
            {   double end = omp_get_wtime();

                r->tmin = tmin;
                r->tmax = tmax;
                r->tavg = sum / (N * M);
                r->time = (double)(end- start);
                r->niter = iter+1;
                r->maxdiff = maxdiff;
                report_results(p,r);
            }
            
            iter++;
        }
    }
    }

    double end = omp_get_wtime();
    

    r->tmin = tmin;
    r->tmax = tmax;
    r->tavg = sum / (N * M);
    r->time = (double)(end- start);
    r->niter = iter;
    r->maxdiff = maxdiff;
}

