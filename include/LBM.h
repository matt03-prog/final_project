#ifndef LBM_H
#define LBM_H 

#include "geometry.h"
#include "fields.h"

typedef struct {
  int D;          // Numero di dimensioni
  int Q;	  // Numero di Velocità
  const int *c;	  // Velocità fisse c_i
  const double *w;	  // Pesi fissi w_i
  double tau;     // tau per calcolare la viscosità cinematica
  double *pop_equilibrium; //popolazioni all'equilibrio
  double *pop;	  //popolazioni f_i
}LBM_t;

double f_eq(fields_t *fields, LBM_t lbm, int i);
void create_LBM(int D, int Q, double tau, LBM *lbm);
void destroy_LBM(LBM *lbm);
double op_BGK(const double *f_equilibrio, double const *f_pop, int J, double tau);
void time_evolution(LBM_t *lbm, fields_t *fields, geometry_t *geometry, int n_steps);

#endif
