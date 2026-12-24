#ifndef FIELDS_H
#define FIELDS_H

#include "LBM.h"

typedef struct {
	double m; // Massa
	double *rho; // Densità
	double *u; // Velocità media macroscopica
        double nu; //Viscosità cinematica	
}fields_t;

#endif 
