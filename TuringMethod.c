/******************************************************************************
*																			  *
* Program to find the adjustments h_m used in Turing's method for		      *
* bounding S(g_n)= N(g_n) - theta(g_n) / pi - 1.						      *
*																		      *
* For g_END, the program finds values of h_(END-SAMPLES+l), . . . . h_END     *
* such that																      *
*																		      *
* 1.) g_(END-SAMPLES+l)+h_(END-SAMPLES+1), g_END+h_END is				      *
* strictly increasing, and												      *
*																		      *
* 2.) (-l)~n*Z(g_n+h_n) > 0 for n = END-SAMPLES+1, . . . . END.			      *
*																		      *
* Output to the RESULTFILE consists of n, g_n, h_n, g_n+h_n, Z(g_n+h_n),      *
* for n = END-SAMPLES+1, . . . . END.									      *
*																		      *
******************************************************************************/
#include <stdio.h>
#include <math.h>
#define END				12193892						/* fina l Gram point */
#define SAMPLES			20					 /* number of samples to compute */
#define RESULTFILE		"turing.txt "			  /* output file for results */

/*****************************************************************************/
int tm_main()
{
    FILE* results_file;							  /* output file for results */
    long double Z(long double, int);		 /* Riemann-Siegel Z(t) function */
    long double gram(int);					 /* Gram point location function */
    long double g[SAMPLES];							  /* list of Gram points */
    long double h[SAMPLES];						 /* list of adjustment terms */
    long double h_total;						/* total of adjustment terms */
    long double step;					   /* step size for adjustment terms */
    int g_initial;						 /* index of first Gram point sample */
    int even(int);									 /* -1,1 parity function */
    int num_samples;						   /* number of samples for test */
    int j;													   /* loop index */
    int k;													   /* loop index */
    int n;													   /* loop index */
    int m;													   /* loop index */
    num_samples = SAMPLES;												  /* */
    j = 0;																  /* */
    k = 0;																  /* */
    m = 0;											  /* initializations ... */
    g_initial = END - num_samples + 1;									  /* */
    step = 0.1L;														  /* */
    h_total = 0.0L;														  /* */
    results_file = fopen(RESULTFILE, "w");			/* open output file . . .*/
    while (j < num_samples)									/* evaluate Gram */
    {													 /* points in range; */
        g[j] = gram(g_initial + j);							   /* initialize */
        h[j] = 0.0L;										   /* adjustment */
                                                               /* vector.. . */
    }																	  /* */
    while (k < num_samples)									/* for each Gram */
    {														  /* point . . . */
        n = 0;												/* set number of */
                                                         /* steps to 0 . . . */
        while (even(g_initial + k) * Z(g[k] - n * step, 4) 
                                                        /* keep stepping one */
            < 0.053L / powl(g[k] - n * step, 1.25L)		 /* step to both the */
            &&										   /* lef t and right of */
            even(g_initial + k) * Z(g[k] + n * step, 4)			/* g_n until */
            < 0.053L / powl(g[k] + n * step, 1.25L))   /* (-l)~n*Z(g_n+h_n)>0*/
        {												   /* is satisfied , */
            ++n;													/* where */
        }											   /* h_n = +/- n*step...*/

        if (even(g_initial + k) * Z(g[k] - n * step, 4) /* store the minimal */
            > 0.053L / powl(g[k] - n * step, 1.25L))	 /* adjustment found */
            h[k] = -n * step;							/* in the h[] vector */
        else                                                              /* */
            h[k] = n * step;                                              /* */
        h_total += h[k];                              /* increase adj . total*/
        if ((k > 0) && (g[k] + h[k] <= g[k - 1] + h[k - 1]))/*if the sequence*/
        {												/* g_k+h_k so far is */
            h_total = 0.0L;									 /* not strictly */
            step = step / 2.0L;						   /* increasing, reduce.*/
            k = 0;										/* the step size and */
        }													  /* start over, */
        else ++k;										  /* otherwise go to */
                                                         /* the next Gram pt */
    }
    while (m < num_samples)
    {
        fprintf(results_file,								/* write out the */
            "g[%d]=%14.6Lf,"									  /* results */
            "h[%d] =%14.6Lf,"
            "g[%d]+h[%d]=%14.6Lf,"
            "Z (g[%d]+h[%d]) =%14.6Lf\n",
            g_initial + m, g[m],
            g_initial + m, h[m],
            g_initial + m, g_initial + m,
            g[m] + h[m],
            g_initial + m, g_initial + m,
            Z(g[m] + h[m], 4));
        ++m;
    }
    fprintf(results_file, "h_total = %14.6Lf\n", h_total);
    fclose(results_file);							    /* close output file */
    return(0);
}
