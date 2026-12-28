#include <stdio.h>
#include <stdlib.h>
#include "LBM.h"


//Funzione che crea la struct LBM
void create_LBM(int D, int Q, double tau, LBM_t *lbm){

    if (lbm == NULL){
        fprintf(stderr, "Error: lbm must not be NULL.\n");
        exit(EXIT_FAILURE);
    }
    if (D <= 0){
        fprintf(stderr, "Error: D must be positive.\n");
        exit(EXIT_FAILURE);
    }
    if  (Q <= 2){
        fprintf(stderr, "Error: Q must be greater than 2.\n");
        exit(EXIT_FAILURE);
    }
    if (tau <= 0.5){
        fprintf(stderr, "Error: tau must be greater than 0.5.\n");
        exit(EXIT_FAILURE);
    }

    lbm->D = D;
    lbm->Q = Q;
    lbm->tau = tau;
    lbm->nu = CS2 * (lbm->tau - 0.5);

    if (D == 1 && Q == 3) {

        static const int c_d1q3[3] = {
            0,
            1,
            -1
        };

        static const double w_d1q3[3] = {
            2.0 / 3.0,
            1.0 / 6.0, 
            1.0 / 6.0
        };

        // Assegnazione per il D1Q3
        lbm->c = c_d1q3;
        lbm->w = w_d1q3;

    } else if (D == 2 && Q == 5) {

        static const int c_d2q5[10] = {
            0,  0,
            1,  0,
            -1,  0,
            0,  1,
            0, -1
        };

        static const double w_d2q5[5] = {
            1.0 / 3.0,
            1.0 / 6.0, 
            1.0 / 6.0, 
            1.0 / 6.0, 
            1.0 / 6.0
        };

        // Assegnazione per il D2Q5
        lbm->c = c_d2q5;
        lbm->w = w_d2q5;

    } else if (D == 2 && Q == 9) {

        static const int c_d2q9[18] = {
            0,  0,
            1,  0,
            -1,  0,
            0,  1,
            0, -1,
            1,  1,
            -1,  1,
            -1, -1,
            1, -1
        };

        static const double w_d2q9[9] = {
            4.0 / 9.0,
            1.0 / 9.0, 
            1.0 / 9.0, 
            1.0 / 9.0, 
            1.0 / 9.0,
            1.0 / 36.0,
            1.0 / 36.0, 
            1.0 / 36.0, 
            1.0 / 36.0
        };

        // Assegnazione per il D2Q9
        lbm->c = c_d2q9;
        lbm->w = w_d2q9;

    } else if (D == 3 && Q == 19) {

        static const int c_d3q19[57] = {
            0,  0,  0,   // centro
            1,  0,  0,   // 6 facce (assi cardinali)
            -1,  0,  0,
            0,  1,  0,
            0, -1,  0,
            0,  0,  1,
            0,  0, -1,
            1,  1,  0,   // 12 spigoli (diagonali di piano)
            -1,  1,  0,
            1, -1,  0,
            -1, -1,  0,
            1,  0,  1,
            -1,  0,  1,
            1,  0, -1,
            -1,  0, -1,
            0,  1,  1,
            0, -1,  1,
            0,  1, -1,
            0, -1, -1
        };

        static const double w_d3q19[19] = {
            1.0 / 3.0,
            1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0,
            1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0,
            1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0
        };

        // Assegnazione per il D3Q19
        lbm->c = c_d3q19;
        lbm->w = w_d3q19;

    } else if (D == 3 && Q == 27) {

        static const int c_d3q27[81] = {
            0,  0,  0,   // centro
            1,  0,  0,   // 6 facce
            -1,  0,  0,
            0,  1,  0,
            0, -1,  0,
            0,  0,  1,
            0,  0, -1,
            1,  1,  0,   // 12 spigoli
            -1,  1,  0,
            1, -1,  0,
            -1, -1,  0,
            1,  0,  1,
            -1,  0,  1,
            1,  0, -1,
            -1,  0, -1,
            0,  1,  1,
            0, -1,  1,
            0,  1, -1,
            0, -1, -1,
            1,  1,  1,   // 8 vertici (diagonali cubiche)
            -1,  1,  1,
            1, -1,  1,
            -1, -1,  1,
            1,  1, -1,
            -1,  1, -1,
            1, -1, -1,
            -1, -1, -1
        };

        static const double w_d3q27[27] = {
            8.0 / 27.0,
            2.0 / 27.0, 2.0 / 27.0, 2.0 / 27.0, 2.0 / 27.0, 2.0 / 27.0, 2.0 / 27.0,
            1.0 / 54.0, 1.0 / 54.0, 1.0 / 54.0, 1.0 / 54.0, 1.0 / 54.0, 1.0 / 54.0,
            1.0 / 54.0, 1.0 / 54.0, 1.0 / 54.0, 1.0 / 54.0, 1.0 / 54.0, 1.0 / 54.0,
            1.0 / 216.0, 1.0 / 216.0, 1.0 / 216.0, 1.0 / 216.0,
            1.0 / 216.0, 1.0 / 216.0, 1.0 / 216.0, 1.0 / 216.0
        };

        // Assegnazione per il D3Q27
        lbm->c = c_d3q27;
        lbm->w = w_d3q27;

    } else {
        fprintf(stderr, "Error: invalid or not implemented D%dQ%d model.\n", D, Q);
        exit(EXIT_FAILURE);
    }

}

//Funzione che distrugge LBM

void destroy_LBM(LBM_t *lbm){
    if (lbm == NULL) {
        fprintf(stderr, "Error: lbm must not be NULL.\n");
        exit(EXIT_FAILURE);
    }   
    *lbm = (LBM_t){0}; // così azzeriamo tutto 
}



//Forma di f_i all'equilibrio
double equilibrium(const double rho_I, const double w_q, const double cu, const double u2) {
    return w_q * rho_I * (1.0 + cu / CS2 + 0.5 * cu * cu / (CS2 * CS2) - 0.5 * u2 / CS2);
}

double op_BGK(const double f_eqJ, const double f_popJ, const double omega) {
    return -omega * (f_popJ - f_eqJ);
}

void time_evolution(LBM_t *lbm, fields_t *fields, geometry_t *geometry, int n_steps){

    //vari check

    //double *f	      = (double *)malloc(sizeof(double) * lmb->Q * geometry->N_tot);

    int Q = lbm->Q;
    int N_tot = g->N_tot;
    int DIM = Q * N_tot;
    int D = lbm->D;
    double tau = lbm->tau;
    double omega = 1.0 / tau; // frequenza di rilassamento, calcoliamo una votla sola fuori da op_BGK

    for (int step = 0; step < n_steps; step++){

        //calcolo dei fields e di pop_eq

        //qui ci metti il calcolo di rho e u
        equilibrium(fields,lbm, geometry); //aggiornamento della pop_equilibrium

        //collision + streaming

        double *pop_buff_coll = (double *)malloc(sizeof(double) * DIM);
        copy_vec(lbm_t->pop, pop_buff_coll, DIM);

        double *pop_buff_stream = (double *)malloc(sizeof(double) * DIM);
        copy_vec(lbm_t->pop, pop_buff_stream, DIM);	

        for (int q = 0; q < Q; q++){

            for (int I = 0; I < N_tot; I++){
                int J = I + q*N_tot;

                //collision con BGK
                pop_buff_stream[J] = pop_buff_coll[J] + op_BGK(lbm->pop_equilibrium,pop_buff_coll,J,tau);

                //Mi prendo le coordinate dell'indice spaziale I
                int *x = (int *)malloc(D * sizeof(int));
                inverse_lexi(geometry, I, x);

                //Qui applichiamo x' = x + c_i * dt
                double delta_t = lbm->delta_t;
                for (int k = 0; k<D ; k++){

                    //periodic boundary condition
                    x[k] = safe_mod(x[k],geometry->N[k],delta_t * lbm->ct[i*D+k]);

                }

                int I_new = lexi(geometry, x);
                int J_new = I_new + q*N_tot;

                //streaming
                lbm->pop[J_new] = pop_buff_stream[J];

            }
        }
    }

    free(pop_buff_coll);
    free(pop_buff_stream);

}
