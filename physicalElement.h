#ifndef PHYSICALELEMENT_H
#define PHYSICALELEMENT_H
// physicalElement.h
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include "constants.h"
#include "matrix.h"
#include "tensor.h"
#include "utilities.h"
#include "computationalElement.h"
#include "boundaryCondition.h"
#include "physicalRelations.h"
#include <chrono>
#include "global.h"
#include "vectors.h"
#include "cases.h"
//
// this class defines the physical element (triangle)
//
class physicalElement
{
    public:
// constructors/destructor declarations
        physicalElement();
// public methods declarations
        void init(int my, computationalElement *c, vector3D x[], int iV[], intMatrix l, global* g, boundaryCondition BC[], int myRank);
        void addIniPert(std::string caseName, int rank);
        double CFL(double dt);
        void convFlux(matrix cF[], double rho, double rhoU, double rhoV, double rhoW, double E);
        void convFluxes(matrix flxq[], matrix* qq);
        void convFluxes(int iS);
        void fictForces(matrix* B, matrix* q);
        matrix getHist();
        intMatrix getJoin();
        matrix getQAS(int iS,int i);
        matrix getQS(int iS,int i);
        double getResidual();
        matrix getFlxS(int iS,int i);
        vector3D getX(vector3D rP);
        matrix HLL(int iS, matrix qInt, matrix qExt);
        matrix HLLC(int iS, matrix qInt, matrix qExt);
        double integralV(matrix m);
        matrix integralVM(matrix m);
        double integralS(int iS, matrix m);
        matrix integralSM(int iS, matrix m);
        double Jacobian();
        matrix LaxFriedrichs(int iS, double* qInt, double* qExt);
        void mkRot(int iS);
        int nQuadPoints();
        int ord();
        void print();
        void setAM(int i, int eq, double a);
        void setBC(int iS);
        void setIniCond(std::string caseName, boundaryCondition BC[]);
        void setJoin(int i, int j, int k);
        void step_0(boundaryCondition BC[], int myRank, matrix qSnd[]);
        void step_I(int m, std::string nameCase, physicalElement e[], boundaryCondition BC[], bool dmpH, int myRank,
                    matrix qRcv[], matrix fSnd[], matrix* forces);
        void step_Ib(int m, physicalElement e[], bool dmpR, int myRank, matrix qRcv[], matrix fRcv[]);
        void step_II(int m, physicalElement e[], bool dmpR, int myRank, matrix qRcv[], matrix fRcv[]);
        double* toAM();
        void viscousFlux(matrix vF[], double u, double v, double w, symTensor tau, vector3D heat);
        void viscousFlux(matrix vF[], double u, double v, double w, symTensor tau, vector3D heat, vector3D taK);
        void viscFluxes(matrix flxq[], matrix* qq, matrix* qA, matrix* dx, matrix* dy, matrix* dz);
        void viscFluxes(matrix* dx, matrix* dy, matrix* dz, int iS);
        void boundaryFluxes(matrix* dx, matrix* dy, matrix* dz, int iS, boundaryCondition* BC, matrix* forces, bool dmpH);

    private:
// private variable declarations
        bool BS[4];
        int mySelf;
        int N, Nm, NmF, Npq, Npq2;
        int iVer[4];
        double J, JS[4], d, dF, h, res;
        matrix rot[4], invRot[4];
        vector3D* x0;
        matrix flxS[4];
        matrix H;
        intMatrix join;
        vector3D x_r, x_s, x_t, r_x, r_y, r_z;
        matrix qS[4];
        matrix A, KA, A_0;
        vector3D n[4];
        computationalElement* cE; // pointer to the computational element
        global* glb; // pointer to the structure of the global variables
};
//
#endif
