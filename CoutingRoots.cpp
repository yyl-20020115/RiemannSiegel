/****************************************#**************************************
*																			   *
* Program to verif y the Riemann hypothesis up to Gram point END. The		   *
* main routine uses the Riemann-Siegel formula f o r fast evaluation of		   *
* the zeta function.														   *
*																			   *
* This program counts the number of zeros of the Riemann zeta function		   *
* between Gram points BEGIN and END. The program establishes the			   *
* existence of a zero with complete certainty, and thus produces a lower	   *
* bound on the number of zeros i n the search range. There i s the			   *
* possibilit y that a zero w i l l be missed i n the case where |Z(t)| is      *
* less than the error tolerance, and hence the sign of Z(t) cannot be		   *
* determined with certainty. In these situations, a warning i s written		   *
* to the RESULTFILE indicating that the questionable region should be		   *
* examined with more accuracy.												   *
*																			   *
* Output to the RESULTFILE consists of the count of roots found, the		   *
* number of Gram blocks found, the tota l number of roots within these		   *
* Gram blocks, and the longest and shortest Gram blocks found.				   *
*																			   *
*******************************************************************************/
#include <stdio.h>
#include <math.h>

#define BEGIN -1										  /*initial Gram point*/
#define END 12193873									   /* final Gram point*/
#define RESULTFILE "results.txt "					/* output file for results*/

int cr_main()
{
	FILE* results_file;							   /* output file for results */
	long double Z(long double, int);		   /* Riemann-Siegel Z(t) function*/
	long double gram(int);					   /* Gram point location function*/
	int gramblock(int, int, FILE*);			 /* Gram block root count function*/
	int even(int);									  /* -1,+1 parity function*/

	int gpt_final;								 /* index of final Gram point */
	int gpt_indx;							   /* index of current Gram point */
	int tot_roots;											  /* root counter */
	
	int gblock_start;
	int gblock_end;
	int gblock_roots;
	int tot_gblocks;
	int tot_gblock_roots;
	int l_gblock_start;
	int l_gblock_end;
	/* current Gram block lower index */
	/* current Gram block upper index */
	/* roots i n current Gram block */
	/* tota l Gram blocks found */
	/* tota l Gram block roots found */
	/* longest Gram block lef t index */
	/* longest Gram block right index */
	gpt_indx = BEGIN; /* initialization s */
	gpt_final = END; /* */
	tot_roots = 0; /* */
	gblock_roots = 0; /* */
	tot_gblocks = 0; /* */
	tot_gblock_roots = 0; /* */
	l_gblock_start = -1; /* */
	l_gblock_end = -1; /* */
	results_file = fopen(RESULTFILE, "w"); /* open output f i l e */
	while (gpt_indx < gpt_final) /* while not at last */
	{ /* Gram point.. . */
		++gpt_indx; /* go to next one */
		if (even(gpt_indx) * Z(gram(gpt_indx), 1) /* i f Gram's Law */
			> 0.053L / powl(gram(gpt_indx), 1.25L))
				++tot_roots;
		else
			if (even(gpt_indx) * Z(gram(gpt_indx), 4)
			> 0.053L / powl(gram(gpt_indx), 1.25L))
				++tot_roots;
			else
			{
				gblock_start = gpt_indx - 1;
				while (even(gpt_indx)
					* Z(gram(gpt_indx), 1)
					<= 0.053L / powl(gram(gpt_indx), 1.25L))
					++gpt_indx;
					gblock_end = gpt_indx;
					gblock_roots =
					gramblock(gblock_start, gblock_end,
						results_file);
				++tot_gblocks;
				tot_gblock_roots += gblock_roots;
				tot_roots += gblock_roots;
				if (gblock_end - gblock_start > l_gblock_end - l_gblock_start)
				{
					l_gblock_start = gblock_start;
					l_gblock_end = gblock_end;
				}
			}
		if (gpt_indx % 1000 == 0)
			printf("%d roots located to Gram point %d\n",
				tot_roots, gpt_indx); /* */
		/* satified , */
		/* increment tota l */
		/* number of roots.. . */
		/* otherwise, t r y */
		/* more precise */
		/* calculation of */
		/* Z(t).. . */
		/* still not */
		/* satisfied? then we */
		/* have a Gram */
		/* block.. . */
		/* identify lef t */
		/* index of block.. . */
		/* test succeeding */
		/* Gram points */
		/* unti l Gram's Law */
		/* once again */
		/* satisfied.. . */
		/* */
		/* identify right */
		/* index of block */
		/* determine number */
		/* of roots inside */
		/*. the Gram block.. . */
		/* increment root and */
		/* Gram block */
		/* counters */
		/* determine i f the */
		/* new Gram block */
		/* i s longest so f a r */
		/* */
		/* */
		/* */
		/* write progress */
		/* message to screen */
		/* */

	}
	fprintf(results_file, "Number of roots to " /* write results to */
		" Gram point N = %d is %d\n", /* output f i l e : */
		gpt_indx, tot_roots); /* ...tota l roots, */
	fprintf(results_file, "Number of Gram" /* */
		" blocks found is %d\n", /* ...tota l Gram */
		tot_gblocks); /* blocks, */
	fprintf(results_file, "Tota l number of roots" /* */
		" i n these %d Gram blocks is %d\n", /* ...tota l roots i n */
		tot_gblocks, tot_gblock_roots); /* Gram blocks, */
	fprintf(results_file, "Longes t Gram block" /* */
		" found i s [%d, %d]\n", /* ...longest Gram */
		l_gblock_start, l_gblock_end); /* block */
	fclose(results_file); /* close output f i l e */
	return (0);
}