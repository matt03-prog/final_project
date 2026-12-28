#include <stdio.h>
#include <stdlib.h>
#include "fields.h"
#include "geometry.h"

void create_fields(const geometry_t *g, const LBM_t *lbm, fields_t *fields) {
    if (g == NULL || lbm == NULL || fields == NULL) {
        fprintf(stderr, "Error: g, lbm and fields must not be NULL.\n");
        exit(EXIT_FAILURE);
    }
    
    if (g->D <= 0 || g->N_tot <= 0 || lbm->Q <= 0) {
        fprintf(stderr, "Error: D, N_tot and Q must be positive.\n");
        exit(EXIT_FAILURE);
    }
    
    if (g->D != lbm->D) {
        fprintf(stderr, "Error: geometry and LBM dimensions do not match.\n");
        exit(EXIT_FAILURE);
    }

    fields->rho = (double *)calloc((size_t)g->N_tot, sizeof(double));
    fields->u = (double *)calloc((size_t)g->N_tot * g->D, sizeof(double));
    fields->pop = (double *)calloc((size_t)lbm->Q * g->N_tot, sizeof(double));
    fields->pop_next = (double *)calloc((size_t)lbm->Q * g->N_tot, sizeof(double));

    if (fields->rho == NULL || fields->u == NULL || fields->pop == NULL || fields->pop_next == NULL) {
        fprintf(stderr, "Error: could not allocate memory.\n");
        destroy_fields(fields);
        exit(EXIT_FAILURE);
    }
}

void destroy_fields(fields_t *fields) {
    if (fields == NULL) {
        fprintf(stderr, "Error: fields must not be NULL.\n");
        exit(EXIT_FAILURE);
    }

    free(fields->rho);
    free(fields->u);
    free(fields->pop);
    free(fields->pop_next);
    *fields = (fields_t){0}; //perchè free libera solo la memoria ma lascia dangling pointer, così vengono rimessi a NULL tutti i puntatori 
}

void swap_populations(fields_t *fields) {
    
    if (fields == NULL) {
        fprintf(stderr, "Error: fields must not be NULL.\n");
        exit(EXIT_FAILURE);
    }
    
    if (fields->pop == NULL || fields->pop_next == NULL) {
        fprintf(stderr, "Error: populations not allocated.\n");
        exit(EXIT_FAILURE);
    }

    if (fields->pop == fields->pop_next) {
        fprintf(stderr, "Error: pop and pop_next point at the same memory.\n");
        exit(EXIT_FAILURE);
    }

    double *temp = fields->pop;
    fields->pop = fields->pop_next; 
    fields->pop_next = temp; 
}
