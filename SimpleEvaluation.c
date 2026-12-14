/******************************************************************************
* Program to implement the Riemann - Siegel formula to compute                *
* approximations to Z(t) .                                                    *
*                                                                             *
* Given the input LOWER, UPPER and NUMSAMPLES, the program computes           *
* NUMSAMPLES coordinate pairs(t, Z(t)) f o r LOWER <= t <= UPPER and          *
* writes the results to the standard output.                                  *
*                                                                             *
* Five of the error terms of the approximation are used for all               *
* calculations.                                                               *
*                                                                             *
******************************************************************************/
#include <stdio.h>
#include <math.h>
#define LOWER 6000000.0L                          /* lower bound of t domain */
#define UPPER 6000010.0L                          /* upper bound of t domain */
#define NUMSAMPLES 10000                     /* number of samples to compute */

long double Z(long double, int);		    /*Riemann - Siegel Z(t) function */
int se_main()
{
    long double t1;                                 /*end of plotted interval*/
    long double t2;                                      /*sample to compute */
    long double t;								 /*start of plotted interval */

    int samples;                                /* number samples to compute */
    int sampleindex;                       /* index of sample being computed */
    t1 = LOWER;
    t2 = UPPER;

    samples = NUMSAMPLES - 1;
    sampleindex = 0;
    while (sampleindex <= samples)
    {
        t = t1 + 1.0L * sampleindex / samples * (t2 - t1);
        printf("%Lf\t%16.12Lf\n", t, Z(t, 4));
        ++sampleindex;
    }
    return(0);
}
