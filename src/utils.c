/*
utils.c

utilities (tokenize は OpenFDTD sol/utils.c から移植)
*/

#include "peec.h"

// tokenize a string
int tokenize(char *str, const char *tokensep, char *token[], int maxtoken)
{
	if ((str == NULL) || !maxtoken) return 0;

	char *thistoken = strtok(str, tokensep);

	int   count;
	for (count = 0; (count < maxtoken) && (thistoken != NULL); ) {
		token[count++] = thistoken;
		thistoken = strtok(NULL, tokensep);
	}

	if (count < maxtoken) token[count] = NULL;

	return count;
}

// 語全体が有限の実数なら 1 (atof と違い、1k・1MHz・abc・nan・inf を拒否する)
int str_real(const char *s, double *v)
{
	char *endp = NULL;
	const double x = strtod(s, &endp);
	if ((endp == s) || (*endp != '\0') || !isfinite(x)) return 0;
	*v = x;

	return 1;
}

// 語全体が int に入る整数なら 1 (1e3 は 1000。1.5 は切り捨てずに拒否する)
int str_int(const char *s, int *v)
{
	double x = 0;
	if (!str_real(s, &x) || (fabs(x) > 2147483647.0) || (x != floor(x))) return 0;
	*v = (int)x;

	return 1;
}
