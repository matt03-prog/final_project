#include <stdio.h>
#include <stdlib.h>
#include "geometry.h"
#include "LBM.h"
#include "simulation.h"
#include "fields.h"
#include <math.h>

int main(){

    int D = 2;
    int Q = 9;
    int tau = 1.0;
    int N_x = 32; 
    int N_y = 32;
    int *N[D] = {&N_x, &N_y};
    double k = 2.0*3.14159265358979/double(N[0]);

    int n_steps = 1000;

    geometry_t *geometry;

    create_geometry(geometry,D);
    set_geometry(geometry,N);

    double tau = 1.0;
    LBM_t *lbm;

    create_LBM(D,Q,tau,lbm);

    fields_t *fields;

    create_fields(geometry, lbm, fields);

    double rho0 = 1.0;
    double U0 = 1.0;

    for (int y = 0; y < geometry->N[1]; y++){

        for(int x = 0; x < geometry->N[0]; x++){
        
            int index = x + y*N[0];

            fields->rho[index] = rho0;
    
            fields->u[index] = U0 * cos(k * x) * sin(k * y);
            fields->u[index + geometry->N_tot] = U0 * sin(k * x) * cos(k * y);
        }

    }

    time_evolution(lbm, fields, geometry, n_steps);


    destroy_LBM(lbm);
    destroy(geometry);
    destroy_fields(fields);

}
