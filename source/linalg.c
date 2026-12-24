#include <stdio.h>
#include <stdlib.h>
#include "linalg.h"

double dot(double const *x; double const *y, int n){

	if( x == NULL || y == NULL || n<=0 ){
		fprintf(stderr, "Memory allocation failed or index out of bound!\n");
		return EXIT_FAILURE;
	}

	double sum = 0;
	for(int i = 0; i < n; i++){
		sum += x[i] * y[i];
	}

	return sum;
}

double norm(double const *x, int n){

	if( x == NULL || n<=0 ){
                fprintf(stderr, "Memory allocation failed or index out of bound!\n");
                return EXIT_FAILURE;
        }
	double sum = 0;
        for(int i = 0; i < n; i++){
                sum += x[i] * x[i];
        }

        return sum;
}

void copy_vec(double const *x, double *y, int n){
	
	if( x == NULL || y == NULL || n<=0 ){
                fprintf(stderr, "Memory allocation failed or index out of bound!\n");
                return EXIT_FAILURE;
        }
	
	for (int i = 0; i < n; i++){
		y[i] = x[i];
	}

}

void apix(double *x, double const *y, double const alpha, int n){
	
	for (int i = 0; i<n; i++){

		x[i] += alpha * y[i];
		
	}

}
