#include <stdio.h>
#include <stdlib.h>
#include "geometry.h"
#include "LBM.h"
#include "simulation.h"
#include "fields.h"
#include <math.h>

//modificare in modo che legge i campi inizializzati dal file fields_init.in e i parametri da parameters.in

int main(void){

    int D = 2;
    int Q = 9;
    double tau = 1.0;
    int N_x = 128; 
    int N_y = 128;
    int N[] = {N_x, N_y};
    double k = 2.0 * 3.14159265358979 / (double)N[0];

    int n_steps = 1000;

    geometry_t geometry = {0};

    create_geometry(&geometry, D);
    set_geometry(&geometry, N);

    LBM_t lbm = {0};

    create_LBM(D, Q, tau, &lbm);

    fields_t fields = {0};

    create_fields(&geometry, &lbm, &fields);

    double rho0 = 1.0;
    double U0 = 0.05;

    for (int y = 0; y < geometry.N[1]; y++){

        for(int x = 0; x < geometry.N[0]; x++){

            int index = x + y * geometry.N[0];

            fields.rho[index] = rho0;

            fields.u[index] = U0 * cos(k * x) * sin(k * y);
            fields.u[index + geometry.N_tot] = -U0 * sin(k * x) * cos(k * y);
        }

    }
    
    double mass0 = 0; 

    for (int I = 0; I < geometry.N_tot; I++) {
        if (fields.rho[I] <= 0) {
            fprintf(stderr, "Error: density must be positive.\n");
            exit(EXIT_FAILURE);
        }
        mass0 += fields.rho[I];
    }

    initialize_pop_eq(&geometry, &lbm, &fields);
    
    for (int n = 0; n < 10; n++){
        time_evolution(&lbm, &fields, &geometry, n_steps);
    }

    destroy_LBM(&lbm);
    destroy_geometry(&geometry);
    destroy_fields(&fields);

    return EXIT_SUCCESS;
}

