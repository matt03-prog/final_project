#ifndef SIMULATION_H
#define SIMULATION_H

#include "geometry.h"
#include "fields.h"
#include "LBM.h"

void time_evolution(const LBM_t *lbm, fields_t *fields, const geometry_t *geometry, int n_steps);

#endif
