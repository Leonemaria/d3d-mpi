#ifndef PHYSICALRELATIONS_H
#define PHYSICALRELATIONS_H
//utilities.h
#include <cmath>
#include "matrix.h"
#include "tensor.h"
#include "vectors.h"
#include "utilities.h"
#include "constants.h"
#include "computationalElement.h"
#include "global.h"
// this is a collection of usefull physical relations
void absoluteQ(matrix* q, vector3D x, global* g);
vector3D absoluteX(vector3D x, global* g);
void relativeQ(int i, matrix* q, vector3D x, global *g);
vector3D fictitious(vector3D x, double u, double v, double w, global* g);
void now(int i, int m, global* g);
vector3D dragVelocity(vector3D x, global* g);
double energy(double rho, double rhoU, double rhoV, double rhoW, double p, global* g);
double pressure(double rho, double rhoU, double rhoV, double rhoW, double E, global* g);
double pressure(matrix* q, global* g);
double pressure(matrix q, global* g);
matrix qAuxiliary(matrix q, global* g);
double soundSpeed(matrix* q, global* g);
double soundSpeed(matrix q, global* g);
double Sutherland(double T, global* g);
symTensor strainRate(matrix dx, matrix dy, matrix dz);
double vortex(int k, double G, double rc, double r);
#endif

