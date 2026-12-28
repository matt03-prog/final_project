#include <stdio.h>
#include <stdlib.h>
#include "fields.h"
#include "LBM.h"
#include "geometry.h"
#include "simulation.h"


void time_evolution(const LBM_t *lbm, fields_t *fields, const geometry_t *g, int n_steps){

    if (lbm == NULL || fields == NULL || g == NULL){
        fprintf(stderr,"Memory allocation failed!\n");
        exit(EXIT_FAILURE);
    }
    if (n_steps <= 0){
        fprintf(stderr,"Index out of bound!\n");
        exit(EXIT_FAILURE);
    }


    int Q = lbm->Q;
    int N_tot = g->N_tot;
    size_t DIM = (size_t)Q * N_tot;
    double tau = lbm->tau;
    double omega = 1.0 / tau; // frequenza di rilassamento
    double omega_c = 1.0 - omega;

    double *pop_next = (double *)malloc(DIM * sizeof(double));
    if (pop_next == NULL){                                                                                                                                                                            
            fprintf(stderr,"Memory allocation failed!\n");
            exit(EXIT_FAILURE);
    }

    double mass = 0;

    for (int step = 0; step < n_steps; step++){

        //calcolo di rho e u
        macroscopic_fields(fields, g, lbm);        

        for (int I = 0; I < N_tot; I++){
            

            if ( step % 100 == 0){
                mass += fields->rho[I];
             }else{mass=0;}

            for (int q = 0; q < Q; q++){

                //streaming+collision
                stream_coll(lbm, fields, g, I,  q, pop_next, omega, omega_c);

            }
        }
        
        if ( step % 100 == 0){
            printf("%.12f\n",mass);
        }
        //swap di pop_next e pop
        double *temp = fields->pop;
        fields->pop = pop_next;
        pop_next = temp;

    }
    macroscopic_fields(fields, g, lbm);
    free(pop_next);
}

void stream_coll(const LBM_t *lbm, const fields_t *fields, const geometry_t *g, int I, int q, double *pop_next, double omega, double omega_c){
    
    int D = lbm->D;
    int N_tot = g->N_tot;
    double cu = 0.0;
    double u2 = 0.0;

    //Mi prendo le coordinate dell'indice spaziale I
    int coord[D];

    inverse_lexi(g, I, coord);

    for(int k = 0;  k < D; k++){

        double u_buff = fields->u[(size_t)k*N_tot + I];
        int c_buff = lbm->c[q*D + k];
        cu += c_buff * u_buff;
        u2 += u_buff * u_buff;

        //periodic boundary condition
        coord[k] = safe_mod(coord[k], g->N[k], c_buff );

    }

    size_t J = (size_t)q*N_tot + I;
    int I_new = lexi(g, coord);
    size_t J_new = (size_t)q*N_tot + I_new;
    
    double f_eqJ = equilibrium(fields->rho[I], lbm->w[q], cu , u2);

    //collision
    double pop_buff = omega_c * fields->pop[J] + omega * f_eqJ;

    //streaming
    pop_next[J_new] = pop_buff;  
}


void initialize_pop_eq(const geometry_t *g, const LBM_t *lbm, fields_t *fields) {

    if (g == NULL || lbm == NULL || fields == NULL) {
        fprintf(stderr, "Error: g, lbm and fields must not be NULL.\n");
        exit(EXIT_FAILURE);
    }

    if (fields->rho == NULL || fields->u == NULL || fields->pop == NULL) {
        fprintf(stderr, "Error: fields not allocated.\n");
        exit(EXIT_FAILURE);
    }
    if (lbm->c == NULL || lbm->w == NULL) {
        fprintf(stderr, "Error: c or w not allocated.\n");
        exit(EXIT_FAILURE);
    }

    int N_tot = g->N_tot;
    int Q = lbm->Q;
    int D = g->D;

    for (int I = 0; I < N_tot; I++) {
        double u2 = 0.0;
        for (int k = 0; k < D; k++) {
            double uk = fields->u[(size_t)k*N_tot + I];
            u2 += uk * uk;
        }
        for (int q = 0; q < Q; q++) {
            double cu = 0;
            for (int k = 0; k < D; k++) {
                cu += lbm->c[q*D + k] * fields->u[(size_t)k*N_tot + I];
            }
            size_t J = (size_t)q * N_tot + I;
            fields->pop[J] = equilibrium(fields->rho[I], lbm->w[q], cu, u2);
        }
    }
}


