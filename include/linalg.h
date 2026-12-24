#ifndef LINALG_H
#define LINALG_H 

double dot(double const *x, double const *y, int n);
double norm(double const *x, int n);
void copy_vec(double const *x, double *y, int n);
void apix(double *x, double const *y, double const alpha, int n);

#endif
