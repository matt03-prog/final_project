#ifndef SIMULATION_H
#define SIMULATION_H

#include "geometry.h"
#include "fields.h"
#include "LBM.h"

void time_evolution(const LBM_t *lbm, fields_t *fields, const geometry_t *g, int n_steps);
void stream_coll(const LBM_t *lbm, const fields_t *fields, const geometry_t *g, int I, int q, double *pop_next, double omega, double omega_c);
void initialize_pop_eq(const geometry_t *g, const LBM_t *lbm, fields_t *fields);

#endif
