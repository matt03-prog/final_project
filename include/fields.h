#ifndef FIELDS_H
#define FIELDS_H

#include "LBM.h"

typedef struct {
	double *rho; // Densità
	double *u; // Velocità media macroscopica
    double *pop; //buffer per popolazione al tempo t 
    double *pop_next;//buffer per popolazione al tmepo t+1 
}fields_t;

void create_fields(const geometry_t *g, const LBM_t *lbm, fields_t *fields);
void destroy_fields(fields_t *fields);
void swap_populations(fields_t *fields);

#endif 
