//physicalElement.cpp
#include "physicalElement.h"

// constructor of physicalElement
physicalElement::physicalElement()
{
}
// methods
void physicalElement::init(int my, computationalElement *c, vector3D x[], int iV[], intMatrix l, global* g, boundaryCondition BC[], int myRank)
{
    glb=g;
    N=(*glb).sch[0];
    mySelf=my; Nm=nModes(N); //N is the polynomial order. Nm is the number of modes
    int NF=N/2; NmF=nModes(NF);
    cE=c; // cE is the computational element pointer
    Npq=((*cE).getPHI()).nR(); //Npq is the number of quadrature points for volume integral
    Npq2=((*cE).getPHIS(0)).nR(); //Npq2 is the number of quadrature points for side (face) integral
    x0=x;
    join=l;
    for (int i=0; i<4; i++) {iVer[i]=iV[i];}    
    for (int i=0; i<4; i++) {BS[i]=false;}    
    vector3D edge01=(*(x0+iV[1])-*(x0+iV[0]));
    vector3D edge02=(*(x0+iV[2])-*(x0+iV[0]));
    vector3D edge03=(*(x0+iV[3])-*(x0+iV[0]));
    vector3D edge12=(*(x0+iV[2])-*(x0+iV[1]));
    vector3D edge13=(*(x0+iV[3])-*(x0+iV[1]));
    x_r=edge01/2.;
    x_s=edge02/2.;
    x_t=edge03/2.;
    J=x_r[0]*(x_s[1]*x_t[2]-x_s[2]*x_t[1])-x_r[1]*(x_s[0]*x_t[2]-x_s[2]*x_t[0])+x_r[2]*(x_s[0]*x_t[1]-x_s[1]*x_t[0]); // (Hesthaven&Waburton 2008, p.410)
    JS[0]=(edge01.cross(edge02)).norm()/(2.*J);
    n[0]=-(edge01.cross(edge02)).normalized();
    JS[1]=(edge01.cross(edge03)).norm()/(2.*J);
    n[1]=(edge01.cross(edge03)).normalized();
    JS[2]=(edge12.cross(edge13)).norm()/(2.*J);
    n[2]=(edge12.cross(edge13)).normalized();
    JS[3]=(edge02.cross(edge03)).norm()/(2.*J);
    n[3]=-(edge02.cross(edge03)).normalized();
    h=std::pow(J*4./3.,1./3.); // lenght for CFL computation (Bakosi 2024, p.3 eq.17)
    d=std::pow(J*4./3./Nm,1./3.); // grid LES scale (Abba' et al. 2015)
    dF=std::pow(J*4./3./NmF,1./3.); // grid LES larger scale
    r_x[0]=(x_s[1]*x_t[2]-x_s[2]*x_t[1])/J; // (Hesthaven&Waburton 2008, p.410)
    r_y[0]=-(x_s[0]*x_t[2]-x_s[2]*x_t[0])/J;
    r_z[0]=(x_s[0]*x_t[1]-x_s[1]*x_t[0])/J;
    r_x[1]=-(x_r[1]*x_t[2]-x_r[2]*x_t[1])/J;
    r_y[1]=(x_r[0]*x_t[2]-x_r[2]*x_t[0])/J;
    r_z[1]=-(x_r[0]*x_t[1]-x_r[1]*x_t[0])/J;
    r_x[2]=(x_r[1]*x_s[2]-x_r[2]*x_s[1])/J;
    r_y[2]=-(x_r[0]*x_s[2]-x_r[2]*x_s[0])/J;
    r_z[2]=(x_r[0]*x_s[1]-x_r[1]*x_s[0])/J;
    A.dim(Nm,nEq);
    for (int iS=0; iS<4; iS++)
    {
        flxS[iS].dim(Npq2,nEq);  // dimensioning of the face physical fluxes matrices (convective and viscous)
        qS[iS].dim(Npq2,nEq); // dimensioning of the matrices containing the conservative variables interpolated over the face quadrature points
    }
    //
    if ((*glb).sch[2]>0)
    {
        for (int iS=0; iS<4; iS++) {mkRot(iS);}
    }
    for (int iS=0; iS<4; iS++)
    {
        if ((l.get(iS,0)==myRank)&&(l.get(iS,1)==mySelf)&(l.get(iS,2)==iS))
        {
            setBC(iS);
            if ((BC[join.get(iS,3)].getKind(0)<20)&&(rot[iS].size()==0)) {mkRot(iS);}  
        }    
    }    
}
void physicalElement::addIniPert(std::string caseName, int rank)
{
    vector3D xP;
    matrix qq=(*cE).getPHI()*A;
    for (int i=0; i<Npq; i++)
    {
        xP=getX((*cE).getRq(i));
        pertFunc(caseName,i,xP,&qq,glb,rank);
    }
    A=(*cE).getE()*qq;
}
double physicalElement::CFL(double dt)
{
    matrix qq=(*cE).getPHI()*A;
    double U=0.;
    for (int i=0; i<Npq; i++)
    {
        U+=std::sqrt(sq(qq.get(i,1))+sq(qq.get(i,2))+sq(qq.get(i,3)))/qq.get(i,0)+soundSpeed(qq.row(i),glb);
    }
    U=U/Npq;
    return U*dt/h;
}
void physicalElement::convFlux(matrix cF[], double rho, double rhoU, double rhoV, double rhoW, double E)
{
    double gaM2=(*glb).phy[6];
    double u=rhoU/rho, v=rhoV/rho, w=rhoW/rho, p=pressure(rho,rhoU,rhoV,rhoW,E,glb);
    cF[0].set(0,rhoU); cF[1].set(0,rhoV); cF[2].set(0,rhoW);
    cF[0].set(1,rhoU*u+p/gaM2); cF[1].set(1,rhoU*v); cF[2].set(1,rhoU*w);
    cF[0].set(2,rhoV*u); cF[1].set(2,rhoV*v+p/gaM2); cF[2].set(2,rhoV*w);
    cF[0].set(3,rhoW*u); cF[1].set(3,rhoW*v); cF[2].set(3,rhoW*w+p/gaM2);
    cF[0].set(4,u*(E+p)); cF[1].set(4,v*(E+p)); cF[2].set(4,w*(E+p));
}
void physicalElement::convFluxes(matrix flxq[], matrix* qq)
// compute the convective flux
{
    matrix cF[3]; cF[0].dim(1,nEq); cF[1].dim(1,nEq); cF[2].dim(1,nEq);
    for (int i=0; i<Npq; i++)
    {
        convFlux(cF,(*qq).get(i,0),(*qq).get(i,1),(*qq).get(i,2),(*qq).get(i,3),(*qq).get(i,4));
        flxq[0].add(i,0,cF[0]); flxq[1].add(i,0,cF[1]); flxq[2].add(i,0,cF[2]);        
    }
}
void physicalElement::convFluxes(int iS)
// compute the convective flux
{
    matrix cF[3]; cF[0].dim(1,nEq); cF[1].dim(1,nEq); cF[2].dim(1,nEq);
    vector3D hN=n[iS]/2.;
    for (int i=0; i<Npq2; i++)
    {
        convFlux(cF,qS[iS].get(i,0),qS[iS].get(i,1),qS[iS].get(i,2),qS[iS].get(i,3),qS[iS].get(i,4));
        flxS[iS].add(i,0,cF[0]*hN[0]+cF[1]*hN[1]+cF[2]*hN[2]);
    }
}
void physicalElement::fictForces(matrix* B, matrix* q)
{
    double rho;
    vector3D x,f;
    for (int i=0; i<Npq; i++)
    {
        rho=(*q).get(i,0);
        x=getX((*cE).getRq(i));
        f=fictitious(x,(*q).get(i,1)/rho,(*q).get(i,2)/rho,(*q).get(i,3)/rho,glb);
        (*B).add(i,1,f[0]*rho); (*B).add(i,2,f[1]*rho); (*B).add(i,3,f[2]*rho);
    }
}
matrix physicalElement::getHist()
{
    return H;
}
intMatrix physicalElement::getJoin()
{
    return join;
}
matrix physicalElement::getQAS(int iS, int i)
{
    return qAuxiliary(qS[iS].row(i),glb);   
}
matrix physicalElement::getQS(int iS,int i)
{
    return qS[iS].row(i);
}
double physicalElement::getResidual()
{
    return res;
}
matrix physicalElement::getFlxS(int iS, int i)
{
    return flxS[iS].row(i);
}
vector3D physicalElement::getX(vector3D rP)
{
    return (-(rP[0]+rP[1]+rP[2]+1.)*(*(x0+iVer[0]))+(rP[0]+1.)*(*(x0+iVer[1]))+(rP[1]+1.)*(*(x0+iVer[2]))+(rP[2]+1.)*(*(x0+iVer[3])))/2.;
}
matrix physicalElement::HLL(int iS, matrix qInt, matrix qExt)
// HLL approximated Riemann solver for intercell/boundary convective fluxes (Toro 1997, p.297)
{
    matrix flxHLL(1,5);
    double gaM2=(*glb).phy[6];
    double pInt=pressure(&qInt,glb), pExt=pressure(&qExt,glb);
    double cInt=soundSpeed(&qInt,glb), cExt=soundSpeed(&qExt,glb);
    qExt.set(0,1,qExt.part(0,1,1,3)*rot[iS]); qInt.set(0,1,qInt.part(0,1,1,3)*rot[iS]); // local ref. rotation (Mengaldo et al. 2014, p.28)
    double rhoI=qInt.get(0), rhoUI=qInt.get(1), rhoE=qExt.get(0), rhoUE=qExt.get(1);
    double uI=rhoUI/rhoI, rhoVI=qInt.get(2), rhoWI=qInt.get(3), EI=qInt.get(4);
    double uE=rhoUE/rhoE, rhoVE=qExt.get(2), rhoWE=qExt.get(3), EE=qExt.get(4);
    double SInt=uI-cInt, SExt=uE+cExt; // wave propagation speeds (Toro 1997, p.302)
    if (SInt>0)
    {
        flxHLL.set(0,rhoUI);
        flxHLL.set(1,rhoUI*uI+pInt/gaM2);
        flxHLL.set(2,rhoVI*uI);
        flxHLL.set(3,rhoWI*uI);
        flxHLL.set(4,uI*(EI+pInt));
    }
    else
    {
        if (SExt<0)
        {
            flxHLL.set(0,rhoUE);
            flxHLL.set(1,rhoUE*uE+pExt/gaM2);
            flxHLL.set(2,rhoVE*uE);
            flxHLL.set(3,rhoWE*uE);
            flxHLL.set(4,uE*(EE+pExt));
        }
        else
        {
            double dS=SExt-SInt; double C0=SExt/dS, C1=-SInt/dS, C2=SInt*SExt/dS;
            flxHLL.set(0,C0*qInt.get(1)+C1*qExt.get(1)+C2*(rhoE-rhoI));
            flxHLL.set(1,C0*(rhoUI*uI+pInt/gaM2)+C1*(rhoUE*uE+pExt/gaM2)+C2*(rhoUE-rhoUI));
            flxHLL.set(2,C0*rhoVI*uI+C1*rhoVE*uE+C2*(rhoVE-rhoVI));
            flxHLL.set(3,C0*rhoWI*uI+C1*rhoWE*uE+C2*(rhoWE-rhoWI));
            flxHLL.set(4,C0*uI*(EI+pInt)+C1*uE*(EE+pExt)+C2*(EE-EI));        
        }
    }            
    flxHLL.set(0,1,flxHLL.part(0,1,1,3)*invRot[iS]); // inverse rotation (Mengaldo et al. 2014, p.28)
    return flxHLL; // returns convective normal fluxes
}
matrix physicalElement::HLLC(int iS, matrix qInt, matrix qExt)
// HLLC approximated Riemann solver for intercell/boundary convective fluxes (Toro 1997, p.301)
{
    matrix flxHLLC(1,5);
    double gaM2=(*glb).phy[6];
    double pInt=pressure(&qInt,glb), pExt=pressure(&qExt,glb);
    double cInt=soundSpeed(&qInt,glb), cExt=soundSpeed(&qExt,glb);
    qExt.set(0,1,qExt.part(0,1,1,3)*rot[iS]); qInt.set(0,1,qInt.part(0,1,1,3)*rot[iS]);  // local ref. rotation (Mengaldo et al. 2014, p.28)
    double rhoI=qInt.get(0), rhoUI=qInt.get(1), rhoE=qExt.get(0), rhoUE=qExt.get(1);
    double uI=rhoUI/rhoI, rhoVI=qInt.get(2), rhoWI=qInt.get(3), EI=qInt.get(4);
    double uE=rhoUE/rhoE, rhoVE=qExt.get(2), rhoWE=qExt.get(3), EE=qExt.get(4);
    double SInt=uI-cInt, SExt=uE+cExt; // wave propagation speeds (Toro 1997, p.302)
    
    if (SInt>0)
    {
        flxHLLC.set(0,rhoUI);
        flxHLLC.set(1,rhoUI*uI+pInt/gaM2);
        flxHLLC.set(2,rhoVI*uI);
        flxHLLC.set(3,rhoWI*uI);
        flxHLLC.set(4,uI*(EI+pInt));
    }
    else
    {
        if (SExt<0)
        {
            flxHLLC.set(0,rhoUE);
            flxHLLC.set(1,rhoUE*uE+pExt/gaM2);
            flxHLLC.set(2,rhoVE*uE);
            flxHLLC.set(3,rhoWE*uE);
            flxHLLC.set(4,uE*(EE+pExt));
        }
        else
        {
            double SM=((pExt-pInt)/gaM2+rhoUI*(SInt-uI)-rhoUE*(SExt-uE))/(rhoI*(SInt-uI)-rhoE*(SExt-uE)); // middle wave speed (Toro 1997, p.305)
            if (SM>=0.)
            {
                double C0=(SInt-uI)/(SInt-SM);
                flxHLLC.set(0,rhoUI+SInt*(C0*rhoI-rhoI));
                flxHLLC.set(1,rhoUI*uI+pInt/gaM2+SInt*(C0*rhoI*SM-rhoUI));
                flxHLLC.set(2,rhoVI*uI+SInt*(C0*rhoVI-rhoVI));
                flxHLLC.set(3,rhoWI*uI+SInt*(C0*rhoWI-rhoWI));
                flxHLLC.set(4,uI*(EI+pInt)+SInt*(C0*rhoI*(EI/rhoI+(SM-uI)*(SM*gaM2+pInt/(rhoI*(SInt-uI))))-EI));
            }
            else
            {
                double C0=(SExt-uE)/(SExt-SM);
                flxHLLC.set(0,rhoUE+SExt*(C0*rhoE-rhoE));
                flxHLLC.set(1,rhoUE*uE+pExt/gaM2+SExt*(C0*rhoE*SM-rhoUE));
                flxHLLC.set(2,rhoVE*uE+SExt*(C0*rhoVE-rhoVE));
                flxHLLC.set(3,rhoWE*uE+SExt*(C0*rhoWE-rhoWE));
                flxHLLC.set(4,uE*(EE+pExt)+SExt*(C0*rhoE*(EE/rhoE+(SM-uE)*(SM*gaM2+pExt/(rhoE*(SExt-uE))))-EE));
            }       
        }
    }            
    flxHLLC.set(0,1,flxHLLC.part(0,1,1,3)*invRot[iS]);  // inverse rotation (Mengaldo et al. 2014, p.28)
    return flxHLLC; // returns convective normal fluxes
}
double physicalElement::integralV(matrix m) // volume integral over the element
{
// the matrix m is a column matrix (each element is the value of the integrand in the corresponding quadrature point)
    return J*(m.T()*(*cE).wQuad(3)).get(0);
}
matrix physicalElement::integralVM(matrix m) // more integrands
{
    matrix mm(1,m.nC()); // row matrix containing the integrals
    for (int i=0; i<m.nC(); i++)
    {
        mm.set(i,integralV(m.col(i)));
    }
    return mm;
}
double physicalElement::integralS(int iS, matrix m) // surface integral over the iS-th face
{
// the matrix m is a column matrix (each element is the value of the integrand in the corresponding quadrature point)
    return J*JS[iS]*(m.T()*(*cE).wQuad(2)).get(0);
}
matrix physicalElement::integralSM(int iS, matrix m)
{
    matrix mm(1,m.nC());
    for (int i=0; i<m.nC(); i++)
    {
        mm.set(i,integralS(iS,m.col(i)));
    }
    return mm;
}
double physicalElement::Jacobian()
{
    return J;
}
matrix physicalElement::LaxFriedrichs(int iS, matrix qInt, matrix qExt)
// Penalization term in Lax-Friedrichs numerical flux
{
    double UnInt=(qInt.get(1)*n[iS][0]+qInt.get(2)*n[iS][1]+qInt.get(3)*n[iS][2])/qInt.get(0);
    double UnExt=(qExt.get(1)*n[iS][0]+qExt.get(2)*n[iS][1]+qExt.get(3)*n[iS][2])/qExt.get(0);
    double cInt=soundSpeed(&qInt,glb),cExt=soundSpeed(&qExt,glb);
    double C=std::max(abs(UnInt)+cInt,abs(UnExt)+cExt);
    return C*(qInt-qExt)/2.;
}
void physicalElement::mkRot(int iS)
{
    vector3D ey, ez, eY(0.,1.,0.), eZ(0.,0.,1.);
    if (std::abs(n[iS][1])>std::abs(n[iS][2]))
    {
        ey=(eZ.cross(n[iS])).normalized();
        ez=(n[iS].cross(ey)).normalized();
    }
    else
    {
        ez=(n[iS].cross(eY)).normalized();
        ey=(ez.cross(n[iS])).normalized();
    }
    rot[iS].dim(3,3); invRot[iS].dim(3,3);
    rot[iS].set(0,0,n[iS][0]); rot[iS].set(0,1,n[iS][1]); rot[iS].set(0,2,n[iS][2]);
    rot[iS].set(1,0,ey[0]); rot[iS].set(1,1,ey[1]); rot[iS].set(1,2,ey[2]);
    rot[iS].set(2,0,ez[0]); rot[iS].set(2,1,ez[1]); rot[iS].set(2,2,ez[2]);
    invRot[iS]=rot[iS].inv();
    rot[iS]=rot[iS].T();
    invRot[iS]=invRot[iS].T();
}
int physicalElement::nQuadPoints()
{
    return Npq2;
}
int physicalElement::ord()
{
    return N;
}
void physicalElement::setAM(int i, int eq, double a)
{
    A.set(i,eq,a);
}
void physicalElement::setBC(int iS)
{
    BS[iS]=true;
}
void physicalElement::setIniCond(std::string caseName, boundaryCondition BC[])
{
    vector3D xP;
    matrix qq(Npq,nEq);
    for (int i=0; i<Npq; i++)
    {
        xP=getX((*cE).getRq(i));
        iniFunc(caseName,i,xP,&qq,glb,BC);
    }
    A=(*cE).getE()*qq;
}
void physicalElement::setJoin(int i, int j, int k)
{
    join.set(i,j,k);
}
void physicalElement::step_0(boundaryCondition BC[], int myRank, matrix qSnd[])
// computes conservative variables on side quadrature points
{
    double rho;
    for (int iS=0; iS<4; iS++)
    {
        qS[iS]=(*cE).getPHIS(iS)*A; // projects nodal solution on quadrature points: qS is the matrix containing side values (in quadrature points)
        if (join.get(iS,0)!=myRank)
        {
            int jPr=join.get(iS,1);
            int jFc=join.get(iS,2);
            for (int i=0; i<Npq2; i++)
            {
                qSnd[jPr].set(jFc*Npq2+i,0,qS[iS].row(i)); // prepares values for sending
            }
        }        
    }
}
void physicalElement::step_I(int m, std::string nameCase, physicalElement e[], boundaryCondition BC[], bool dmpH, int myRank,
     matrix qRcv[], matrix fSnd[], matrix* forces)
// computes the auxiliary variable gradients and physical fluxes on internal and side quadrature points
// the internal fluxes (convective-viscous) are stored in the matrix array fluxq[3]: the i-th matrix contains the i-th component of fluxes
// the side fluxes are stored
{
    matrix flxq[3]; flxq[0].dim(Npq,nEq); flxq[1].dim(Npq,nEq); flxq[2].dim(Npq,nEq); // dimensioning of the numerical fluxes matrices (one for each dimension)
    double rho, rhoU, rhoV, rhoW, E, p;
    matrix numFlx[4];
    for (int iS=0; iS<4; iS++)
    {
        flxS[iS].zero();
        numFlx[iS].dim(Npq2,nAux);
        if (BS[iS])
        {
            int kind=BC[join.get(iS,3)].getKind(0);
            for (int i=0; i<Npq2; i++)
            {
                switch (kind)
                {
                    case 11: // Weak-Riemann farfield condition, neglecting viscous effects (Mengaldo et al. 2014, p.7) 
                        numFlx[iS].set(i,0,JS[iS]*getQAS(iS,i));
                    break;
                    case 12: // Weak-Riemann farfield condition, neglecting viscous effects (Mengaldo et al. 2014, p.7) 
                        numFlx[iS].set(i,0,JS[iS]*getQAS(iS,i));
                    break;
                    case 21: // weak-Riemann no-slip isothermal condition (Mengaldo et al. 2014, p.18 and 19)
                        for (int eq=0; eq<nAux; eq++) {numFlx[iS].set(i,eq,JS[iS]*BC[join.get(iS,3)].getQ(eq+nEq+1));}
                    break;
                    case 22: // weak-Riemann no-slip adiabatic condition (Mengaldo et al. 2014, p.20)
                             // for this case the temperature is not set to a specific value (so it is kept as the internal value)
                        for (int eq=0; eq<nAux-1; eq++) {numFlx[iS].set(i,eq,JS[iS]*BC[join.get(iS,3)].getQ(eq+nEq+1));}
                        numFlx[iS].set(i,3,JS[iS]*pressure(qS[iS].row(i),glb)/qS[iS].get(i,0));
                    break;
                }
            }
        }
        else
        {
            if (join.get(iS,0)==myRank)
            {
                int eJ=join.get(iS,1); // index of the element connected to iS-th side
                switch ((*glb).sch[3])
                {
                    case 0: // LDG
                        if (eJ>mySelf)
                        {
                            int iSExt=join.get(iS,2), iExt;
                            for (int i=0; i<Npq2; i++)
                            {
                                iExt=(*cE).extIndex(i,join.get(iS,3)); // i index of the point on the connected element side
                                numFlx[iS].set(i,0,JS[iS]*e[eJ].getQAS(iSExt,iExt));
                            }
                        }
                        else
                        {
                            for (int i=0; i<Npq2; i++)
                            {
                                numFlx[iS].set(i,0,JS[iS]*getQAS(iS,i));
                            }
                        }
                    break;
                    case 1: // BR1
                        int iSExt=join.get(iS,2), iExt;
                        for (int i=0; i<Npq2; i++)
                        {
                            iExt=(*cE).extIndex(i,join.get(iS,3)); // i index of the point on the connected element side
                            numFlx[iS].set(i,0,JS[iS]*0.5*(getQAS(iS,i)+e[eJ].getQAS(iSExt,iExt)));
                        }
                    break;
                }
            }
            else
            {
                int jPr=join.get(iS,1);
                switch ((*glb).sch[3])
                {
                    case 0: // LDG
                        if (jPr>myRank)
                        {
                            int jFc=join.get(iS,2), iExt;
                            for (int i=0; i<Npq2; i++)
                            {
                                iExt=(*cE).extIndex(i,join.get(iS,3)); // i index of the point on the connected element side
                                numFlx[iS].set(i,0,JS[iS]*qAuxiliary(qRcv[jPr].row(jFc*Npq2+iExt),glb));
                            }
                        }
                        else
                        {
                            for (int i=0; i<Npq2; i++)
                            {
                               numFlx[iS].set(i,0,JS[iS]*getQAS(iS,i));
                            }
                        }    
                    break;
                    case 1: // BR1
                        int jFc=join.get(iS,2);
                        int iExt;
                        for (int i=0; i<Npq2; i++)
                        {
                            iExt=(*cE).extIndex(i,join.get(iS,3)); // i index of the point on the connected element side
                            numFlx[iS].set(i,0,JS[iS]*0.5*(getQAS(iS,i)+qAuxiliary(qRcv[jPr].row(jFc*Npq2+iExt),glb)));
                        }
                    break;
                }
            }
        }
    }
    matrix qq=(*cE).getPHI()*A;
    matrix qqAux(Npq,nAux);
    for (int i=0; i<Npq; i++)
    {
     // computes the auxiliary variables on volume quadrature points
        rho=qq.get(i,0); rhoU=qq.get(i,1); rhoV=qq.get(i,2); rhoW=qq.get(i,3);
        E=qq.get(i,4); p=pressure(rho,rhoU,rhoV,rhoW,E,glb);
        qqAux.set(i,0,rhoU/rho); qqAux.set(i,1,rhoV/rho); qqAux.set(i,2,rhoW/rho); qqAux.set(i,3,p/rho); // auxiliary variables
    }
    // computes the auxiliary variable gradients
    matrix A_x, A_y, A_z;
    (*cE).gradSolution(&A_x,&A_y,&A_z,qqAux,numFlx,r_x,r_y,r_z,n); //  solves for mode amplitudes of auxiliary variable gradients
    matrix qq_x=(*cE).getPHI()*A_x; matrix qq_y=(*cE).getPHI()*A_y; matrix qq_z=(*cE).getPHI()*A_z; // compute the aux. variable gradients on volume quadrature points
    matrix q_xS[4], q_yS[4], q_zS[4];
    for (int iS=0; iS<4; iS++)
    {
        q_xS[iS]=(*cE).getPHIS(iS)*A_x; q_yS[iS]=(*cE).getPHIS(iS)*A_y; q_zS[iS]=(*cE).getPHIS(iS)*A_z; // computes auxiliary variable gradients on side quadrature points
    }
    //
    if(dmpH) // compute the possible other(statistic) variables
    {
        matrix var=varHist(nameCase,cE,d,dF,&qq,&qqAux,&qq_x,&qq_y,&qq_z,glb);
        H=integralVM(var);
    }     
    // compute the viscous part (including sgs) of physical fluxes on quadrature points
    viscFluxes(flxq,&qq,&qqAux,&qq_x,&qq_y,&qq_z); // viscous/sgs flux on internal quadrature points
    for (int iS=0; iS<4; iS++)
    {
        if (BS[iS])
        {
            boundaryFluxes(&q_xS[iS],&q_yS[iS],&q_zS[iS],iS,&BC[join.get(iS,3)],forces,dmpH);
        }
        else
        {
            switch((*glb).sch[3])
            {
                case 0:
                    if ((join.get(iS,0)>myRank)||((join.get(iS,0)==myRank)&&(join.get(iS,1)>mySelf)))
                    {
                        viscFluxes(&q_xS[iS],&q_yS[iS],&q_zS[iS],iS); // viscous/sgs flux on side quadrature points
                    }
                    else
                    {
                        flxS[iS].zero();
                    }
                break;
                case 1:
                    viscFluxes(&q_xS[iS],&q_yS[iS],&q_zS[iS],iS); // viscous/sgs flux on side quadrature points
                    flxS[iS]=flxS[iS]/2.;
                break;
            }
            if ((*glb).sch[2]==0) {convFluxes(iS);}  // add convective flux on side quadrature points
        }
    }
    for (int iS=0; iS<4; iS++)
    {
        if (join.get(iS,0)!=myRank)
        {
            int jPr=join.get(iS,1);
            int jFc=join.get(iS,2);
            for (int i=0; i<Npq2; i++)
            {
                fSnd[jPr].set(jFc*Npq2+i,0,flxS[iS].row(i));     
            }
        }
    }
    //
    convFluxes(flxq,&qq); // add convective flux on volume quadrature points
    matrix B; if (((*glb).sch[4]>0)||((*glb).sch[5]>0)) {B.dim(Npq,nEq);}
    if ((*glb).sch[4]>0) {srcFunc(nameCase,&B,&qq,glb);} // possibly computes the sources terms
    if ((*glb).sch[5]>0) {fictForces(&B,&qq);}
    (*cE).RK_V((*glb).snc[0],m,&KA,&A,&A_0,flxq,&B,r_x,r_y,r_z); //computation of mode amplitude of condervative variables (just volume integrals) 
}
//
void physicalElement::step_II(int m, physicalElement e[], bool dmpR, int myRank, matrix qRcv[], matrix fRcv[])
{
    matrix numFlx[4]; for (int iS=0; iS<4; iS++) {numFlx[iS].dim(Npq2,nEq);}
    for (int iS=0; iS<4; iS++)
    {
        if (BS[iS])
        {
            for (int i=0; i<Npq2; i++)
            {
                numFlx[iS].set(i,0,JS[iS]*flxS[iS].row(i)); // BC flux times face Jacobian
            }
        }
        else
        {
            if (join.get(iS,0)==myRank)
            {
                int eJ=join.get(iS,1); // index of the element connected to iS-th side
                int iSExt=join.get(iS,2), iExt;
                switch((*glb).sch[2]) // switch over the kind of numerical convective flux
                {
                    case 0: // Lax-Friedrichs
                        for (int i=0; i<Npq2; i++)
                        {
                            iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                            numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)-e[eJ].getFlxS(iSExt,iExt)+LaxFriedrichs(iS,qS[iS].row(i),e[eJ].getQS(iSExt,iExt)))); // numerical flux times face Jacobian
                        }
                    break;
                    case 1: // HLL
                        switch((*glb).sch[3])
                        {
                            case 0:
                                if(eJ>mySelf)
                                {
                                    for (int i=0; i<Npq2; i++)
                                    {
                                        iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                        numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)+HLL(iS,qS[iS].row(i),e[eJ].getQS(iSExt,iExt)))); //  numerical flux times face Jacobian
                                    }
                                }
                                else
                                {
                                    for (int i=0; i<Npq2; i++)
                                    {
                                        iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                        numFlx[iS].set(i,0,JS[iS]*(-e[eJ].getFlxS(iSExt,iExt)+HLL(iS,qS[iS].row(i),e[eJ].getQS(iSExt,iExt)))); //  numerical flux times face Jacobian
                                    }
                                }
                            break;
                            case 1:
                                for (int i=0; i<Npq2; i++)
                                {
                                    iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                    numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)-e[eJ].getFlxS(iSExt,iExt)+HLL(iS,qS[iS].row(i),e[eJ].getQS(iSExt,iExt)))); //  numerical flux times face Jacobian
                                }
                            break;
                        }
                    break;
                    case 2: // HLLC
                        switch((*glb).sch[3])
                        {
                            case 0:
                                if(eJ>mySelf)
                                {
                                    for (int i=0; i<Npq2; i++)
                                    {
                                        iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                        numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)+HLLC(iS,qS[iS].row(i),e[eJ].getQS(iSExt,iExt)))); //  numerical flux times face Jacobian
                                    }
                                }
                                else
                                {
                                    for (int i=0; i<Npq2; i++)
                                    {
                                        iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                        numFlx[iS].set(i,0,JS[iS]*(-e[eJ].getFlxS(iSExt,iExt)+HLLC(iS,qS[iS].row(i),e[eJ].getQS(iSExt,iExt)))); //  numerical flux times face Jacobian
                                    }
                                }
                            break;
                            case 1:
                                for (int i=0; i<Npq2; i++)
                                {
                                    iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                    numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)-e[eJ].getFlxS(iSExt,iExt)+HLLC(iS,qS[iS].row(i),e[eJ].getQS(iSExt,iExt)))); //  numerical flux times face Jacobian
                                }
                            break;
                        }
                    break;
                }
            }
            else
            {
                int jPr=join.get(iS,1);
                int jFc=join.get(iS,2);
                int iExt;
                switch((*glb).sch[2]) // switch over the kind of numerical convective flux
                {
                    case 0: // Lax-Friedrichs+LDG/BR1
                        for (int i=0; i<Npq2; i++)
                        {
                            iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                            numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)-fRcv[jPr].row(jFc*Npq2+iExt)+LaxFriedrichs(iS,qS[iS].row(i),qRcv[jPr].row(jFc*Npq2+iExt)))); // numerical flux times face Jacobian
                        }
                    break;
                    case 1: // HLL
                        switch((*glb).sch[3])
                        {
                            case 0: // LDG
                                if(jPr>myRank)
                                {
                                    for (int i=0; i<Npq2; i++)
                                    {
                                        iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                        numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)+HLL(iS,qS[iS].row(i),qRcv[jPr].row(jFc*Npq2+iExt)))); //  numerical flux times face Jacobian
                                    }
                                }
                                else
                                {
                                    for (int i=0; i<Npq2; i++)
                                    {
                                        iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                        numFlx[iS].set(i,0,JS[iS]*(-fRcv[jPr].row(jFc*Npq2+iExt)+HLL(iS,qS[iS].row(i),qRcv[jPr].row(jFc*Npq2+iExt)))); //  numerical flux times face Jacobian
                                    }
                                }
                            break;
                            case 1: // BR1
                                for (int i=0; i<Npq2; i++)
                                {
                                    iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                    numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)-fRcv[jPr].row(jFc*Npq2+iExt)+HLL(iS,qS[iS].row(i),qRcv[jPr].row(jFc*Npq2+iExt)))); //  numerical flux times face Jacobian
                                }
                            break;
                            
                        }
                    break;
                    case 2: // HLLC
                        switch((*glb).sch[3])
                        {
                            case 0: // LDG
                                if(jPr>myRank)
                                {
                                    for (int i=0; i<Npq2; i++)
                                    {
                                        iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                        numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)+HLLC(iS,qS[iS].row(i),qRcv[jPr].row(jFc*Npq2+iExt)))); //  numerical flux times face Jacobian
                                    }
                                }
                                else
                                {
                                    for (int i=0; i<Npq2; i++)
                                    {
                                        iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                        numFlx[iS].set(i,0,JS[iS]*(-fRcv[jPr].row(jFc*Npq2+iExt)+HLLC(iS,qS[iS].row(i),qRcv[jPr].row(jFc*Npq2+iExt)))); //  numerical flux times face Jacobian
                                    }
                                }
                            break;
                            case 1: //BR1
                                for (int i=0; i<Npq2; i++)
                                {
                                    iExt=(*cE).extIndex(i,join.get(iS,3)); // index of the point on the connected element side
                                    numFlx[iS].set(i,0,JS[iS]*(flxS[iS].row(i)-fRcv[jPr].row(jFc*Npq2+iExt)+HLLC(iS,qS[iS].row(i),qRcv[jPr].row(jFc*Npq2+iExt)))); //  numerical flux times face Jacobian
                                }
                            break;
                            
                        }
                    break;
                }
            }
        }
    }
    (*cE).RK_S((*glb).snc[0],m,&KA,&A,&A_0,numFlx); //computation of mode amplitude of condervative variables (addition of surface integral)
    if (dmpR) {res=integralV((*cE).getPHI()*(A.col(0)-A_0.col(0)));} // computes the residual
}
double* physicalElement::toAM()
{
    return A.data();
}
void physicalElement::viscousFlux(matrix vF[], double u, double v, double w, symTensor tau, vector3D heat)
{
    double gaM2=(*glb).phy[6];
    vF[0].set(0,0.); vF[1].set(0,0.); vF[2].set(0,0.);
    vF[0].set(1,-tau.get(0,0)); vF[1].set(1,-tau.get(0,1)); vF[2].set(1,-tau.get(0,2));
    vF[0].set(2,-tau.get(1,0)); vF[1].set(2,-tau.get(1,1)); vF[2].set(2,-tau.get(1,2));
    vF[0].set(3,-tau.get(2,0)); vF[1].set(3,-tau.get(2,1)); vF[2].set(3,-tau.get(2,2));
    vF[0].set(4,-gaM2*(u*tau.get(0,0)+v*tau.get(0,1)+w*tau.get(0,2))+heat[0]);
    vF[1].set(4,-gaM2*(u*tau.get(1,0)+v*tau.get(1,1)+w*tau.get(1,2))+heat[1]);
    vF[2].set(4,-gaM2*(u*tau.get(2,0)+v*tau.get(2,1)+w*tau.get(2,2))+heat[2]);
}
void physicalElement::viscousFlux(matrix vF[], double u, double v, double w, symTensor tau, vector3D heat, vector3D taK)
{
    double gaM2=(*glb).phy[6];
    vF[0].set(0,0.); vF[1].set(0,0.); vF[2].set(0,0.);
    vF[0].set(1,-tau.get(0,0)); vF[1].set(1,-tau.get(0,1)); vF[2].set(1,-tau.get(0,2));
    vF[0].set(2,-tau.get(1,0)); vF[1].set(2,-tau.get(1,1)); vF[2].set(2,-tau.get(1,2));
    vF[0].set(3,-tau.get(2,0)); vF[1].set(3,-tau.get(2,1)); vF[2].set(3,-tau.get(2,2));
    vF[0].set(4,-gaM2*(taK[0]+u*tau.get(0,0)+v*tau.get(0,1)+w*tau.get(0,2))+heat[0]);
    vF[1].set(4,-gaM2*(taK[1]+u*tau.get(1,0)+v*tau.get(1,1)+w*tau.get(1,2))+heat[1]);
    vF[2].set(4,-gaM2*(taK[2]+u*tau.get(2,0)+v*tau.get(2,1)+w*tau.get(2,2))+heat[2]);
}
void physicalElement::viscFluxes(matrix flxq[], matrix* qq, matrix* qA, matrix* dx, matrix* dy, matrix* dz)
/// computation of viscous fluxes in the three internal flx matrices.
// (flx[0] for the x-fluxes, flx[1] for the y-fluxes and flx[2] for the z-fluxes)
{
    switch((*glb).sch[1]) // switch over the LES model
    {
        case 0: // ILES/DNS
        {
            double mu,k;
            symTensor Sr, tau; vector3D gradT, heat;
            matrix vF[3]; vF[0].dim(1,nEq); vF[1].dim(1,nEq); vF[2].dim(1,nEq);
            for (int i=0; i<Npq; i++)
            {
                Sr=strainRate((*dx).row(i),(*dy).row(i),(*dz).row(i));
                mu=Sutherland((*qA).get(i,3),glb); k=mu/(*glb).phy[3];
                gradT.set((*dx).get(i,3),(*dy).get(i,3),(*dz).get(i,3));
                tau=mu*Sr.noTrace();
                heat=-k*(*glb).phy[7]*gradT;
                viscousFlux(vF,(*qA).get(i,0),(*qA).get(i,1),(*qA).get(i,2),tau,heat);
                flxq[0].set(i,0,vF[0]); flxq[1].set(i,0,vF[1]); flxq[2].set(i,0,vF[2]);        
            }
        }
        break;
        case 1: // Smagorinsky model
        {
            double mu, k, mut, kt;
            symTensor Sr, tau; vector3D gradT, heat;
            matrix vF[3]; vF[0].dim(1,nEq); vF[1].dim(1,nEq); vF[2].dim(1,nEq);
            for (int i=0; i<Npq; i++)
            {
                Sr=strainRate((*dx).row(i),(*dy).row(i),(*dz).row(i));
                mu=Sutherland((*qA).get(i,3),glb); k=mu/(*glb).phy[3];
                gradT.set((*dx).get(i,3),(*dy).get(i,3),(*dz).get(i,3));
                mut=sq(0.1*d)*Sr.Frobenius()/std::sqrt(2.);
                tau=(mu+mut)*Sr.noTrace();
                kt=mut/0.85;
                heat=-(k+kt)*(*glb).phy[7]*gradT;
                viscousFlux(vF,(*qA).get(i,0),(*qA).get(i,1),(*qA).get(i,2),tau,heat);
                flxq[0].set(i,0,vF[0]); flxq[1].set(i,0,vF[1]); flxq[2].set(i,0,vF[2]);        
            }
        }
        break;
    }
}
void physicalElement::viscFluxes(matrix* dx, matrix* dy, matrix* dz, int iS)
// computation of face normal viscous flux
{
    switch((*glb).sch[1]) // switch over the LES model
    {
        case(0): // ILES/DNS
        {
            double rho, mu, k;
            symTensor Sr, tau; vector3D gradT, heat;
            matrix vF[3]; vF[0].dim(1,nEq); vF[1].dim(1,nEq); vF[2].dim(1,nEq);
            for (int i=0; i<Npq2; i++)
            {
                rho=qS[iS].get(i,0);
                Sr=strainRate((*dx).row(i),(*dy).row(i),(*dz).row(i));
                mu=Sutherland(pressure(qS[iS].row(i),glb)/rho,glb); k=mu/(*glb).phy[3];
                gradT.set((*dx).get(i,3),(*dy).get(i,3),(*dz).get(i,3));
                tau=mu*Sr.noTrace();
                heat=-k*(*glb).phy[7]*gradT;
                viscousFlux(vF,qS[iS].get(i,1)/rho,qS[iS].get(i,2)/rho,qS[iS].get(i,3)/rho,tau,heat);
                flxS[iS].set(i,0,vF[0]*n[iS][0]+vF[1]*n[iS][1]+vF[2]*n[iS][2]);
            }
        }
        break;
        case 1: // Smagorinsky model
        {
            double rho, mu, k, mut, kt;
            symTensor Sr, tau; vector3D gradT, heat;
            matrix vF[3]; vF[0].dim(1,nEq); vF[1].dim(1,nEq); vF[2].dim(1,nEq);
            for (int i=0; i<Npq2; i++)
            {
                rho=qS[iS].get(i,0);
                Sr=strainRate((*dx).row(i),(*dy).row(i),(*dz).row(i));
                mu=Sutherland(pressure(qS[iS].row(i),glb)/rho,glb); k=mu/(*glb).phy[3];
                gradT.set((*dx).get(i,3),(*dy).get(i,3),(*dz).get(i,3));
                mut=sq(0.1*d)*Sr.Frobenius()/std::sqrt(2.);
                tau=(mu+mut)*Sr.noTrace();
                kt=mut/0.85;
                heat=-(k+kt)*(*glb).phy[7]*gradT;
                viscousFlux(vF,qS[iS].get(i,1)/rho,qS[iS].get(i,2)/rho,qS[iS].get(i,3)/rho,tau,heat);
                flxS[iS].set(i,0,vF[0]*n[iS][0]+vF[1]*n[iS][1]+vF[2]*n[iS][2]);
            }
        }
        break;
    }
}
void physicalElement::boundaryFluxes(matrix* dx, matrix* dy, matrix* dz, int iS, boundaryCondition* BC, matrix* forces, bool dmpH)
// computation of a face normal viscous flux
{
    int kind=(*BC).getKind(0); // the boundary type
    int iFo; matrix vStress, pStress; bool fo=false;
    if ((kind>=20)&&dmpH)
    {
        iFo=(*BC).getKind(1);
        if (iFo>=0) {fo=true; vStress.dim(Npq2,3); pStress.dim(Npq2,3);}
    }
    switch (kind)
    {
        case 0: // No condition
        {
            double mu, k, rho, u, v, w, T, ggm1=(*glb).phy[7];
            symTensor Sr, tau; vector3D gradT, heat;
            matrix qInt, flxB;
            matrix bF[3]; bF[0].dim(1,nEq); bF[1].dim(1,nEq); bF[2].dim(1,nEq);
            for (int i=0; i<Npq2; i++)
            {
                qInt=qS[iS].row(i);
                convFlux(bF,qS[iS].get(i,0),qS[iS].get(i,1),qS[iS].get(i,2),qS[iS].get(i,3),qS[iS].get(i,4));
                flxS[iS].set(i,0,bF[0]*n[iS][0]+bF[1]*n[iS][1]+bF[2]*n[iS][2]);
                rho=qS[iS].get(i,0);
                Sr=strainRate((*dx).row(i),(*dy).row(i),(*dz).row(i));
                mu=Sutherland(pressure(qS[iS].row(i),glb)/rho,glb); k=mu/(*glb).phy[3];
                gradT.set((*dx).get(i,3),(*dy).get(i,3),(*dz).get(i,3));
                tau=mu*Sr.noTrace();
                heat=-k*(*glb).phy[7]*gradT;
                viscousFlux(bF,qS[iS].get(i,1)/rho,qS[iS].get(i,2)/rho,qS[iS].get(i,3)/rho,tau,heat);
                flxS[iS].add(i,0,bF[0]*n[iS][0]+bF[1]*n[iS][1]+bF[2]*n[iS][2]);
            }
        }
        break;
        case 11: // Weak-Riemann farfield condition, neglecting viscous effects (Mengaldo et al. 2014, p.7) 
        {
        // The assigned values are: rho=qB[0], p=qB[5], u=qB[6], v=qB[7], w=qB[8]
            matrix qInt, qExt(1,nEq);
            matrix bF[3]; bF[0].dim(1,nEq); bF[1].dim(1,nEq); bF[2].dim(1,nEq);
            for (int i=0; i<Npq2; i++)
            {
                qInt=qS[iS].row(i);
                qExt.set(0,0,(*BC).getQ(0)); // external density equal to farfield value
                qExt.set(0,1,(*BC).getQ(6)*qExt.get(0)); // x momentum external value (equal to farfield value)
                qExt.set(0,2,(*BC).getQ(7)*qExt.get(0)); // y momentum external value (equal to farfield value)
                qExt.set(0,3,(*BC).getQ(8)*qExt.get(0)); // z momentum external value (equal to farfield value)
                qExt.set(0,4,energy(qExt.get(0),qExt.get(1),qExt.get(2),qExt.get(3),(*BC).getQ(5),glb)); // external energy  (equal to farfield value)
                if ((*glb).sch[5]>0) {relativeQ(0,&qExt,getX((*cE).getRqS(iS,i)),glb);}
                //
                flxS[iS].set(i,0,HLLC(iS,qInt,qExt));
            }
        }
        break;
        case 12: // Weak-Riemann farfield condition, neglecting viscous effects (Mengaldo et al. 2014, p.7) 
        {
        // The assigned values are: rho=qB[0], p=qB[5], u=qB[6], v=0., w=0.
            matrix qInt, qExt(1,nEq);
            matrix bF[3]; bF[0].dim(1,nEq); bF[1].dim(1,nEq); bF[2].dim(1,nEq);
            for (int i=0; i<Npq2; i++)
            {
                qInt=qS[iS].row(i);
                qExt.set(0,0,(*BC).getQ(0)); // external density equal to farfield value
                qExt.set(0,1,(*BC).getQ(6)*qExt.get(0)); // x momentum external value (equal to farfield value)
                qExt.set(0,2,0.); // y momentum external value (equal to farfield value)
                qExt.set(0,3,0.); // z momentum external value (equal to farfield value)
                qExt.set(0,4,energy(qExt.get(0),qExt.get(1),qExt.get(2),qExt.get(3),(*BC).getQ(5),glb)); // external energy  (equal to farfield value)
                if ((*glb).sch[5]>0) {relativeQ(0,&qExt,getX((*cE).getRqS(iS,i)),glb);}
                //
                flxS[iS].set(i,0,HLLC(iS,qInt,qExt));
            }
        }
        break;
        case 21: // weak-Riemann no-slip isothermal condition (Mengaldo et al. 2014, p.18 and 19)
        {
        // The assigned values are: u=qB[6], v=qB[7], w=qB[8], T=qB[9] (T is not use here but in the gradient equation)
            double mu, k, rho, T;
            symTensor Sr, tau; vector3D gradT, heat;
            matrix qInt, qExt(1,nEq), flxInt, flxExt;
            matrix bF[3]; bF[0].dim(1,nEq); bF[1].dim(1,nEq); bF[2].dim(1,nEq);
            for (int i=0; i<Npq2; i++)
            {
                qInt=qS[iS].row(i);
                qExt.set(0,0,qInt.get(0)); // external density equal to internal value
                qExt.set(0,1,2.*(*BC).getQ(6)*qExt.get(0)-qInt.get(1)); // x momentum external value (extrapolating from internal and boundary values)
                qExt.set(0,2,2.*(*BC).getQ(7)*qExt.get(0)-qInt.get(2)); // y momentum external value (extrapolating from internal and boundary values)
                qExt.set(0,3,2.*(*BC).getQ(8)*qExt.get(0)-qInt.get(3)); // z momentum external value (extrapolating from internal and boundary values)
                qExt.set(0,4,qInt.get(4)); // external energy equal to internl value
                switch((*glb).sch[2]) // switch over the kind of numerical convective flux
                {
                    case 0: // Lax-Friedrichs
                    {
                        convFlux(bF,qInt.get(0),qInt.get(1),qInt.get(2),qInt.get(3),qInt.get(4));
                        flxInt=bF[0]*n[iS][0]+bF[1]*n[iS][1]+bF[2]*n[iS][2];
                        convFlux(bF,qExt.get(0),qExt.get(1),qExt.get(2),qExt.get(3),qExt.get(4));
                        flxExt=bF[0]*n[iS][0]+bF[1]*n[iS][1]+bF[2]*n[iS][2];
                        flxS[iS].set(i,0,0.5*(flxInt+flxExt)+LaxFriedrichs(iS,qInt,qExt));                       
                    }
                    break;
                    case 1: // HLL
                    {
                        flxS[iS].set(i,0,HLL(iS,qInt,qExt));                       
                    }
                    break;
                    case 2: // HLLC
                    {
                        flxS[iS].set(i,0,HLLC(iS,qInt,qExt));                       
                    }
                    break;
                }
                rho=qS[iS].get(i,0); T=pressure(qS[iS].row(i),glb)/rho;
                Sr=strainRate((*dx).row(i),(*dy).row(i),(*dz).row(i));
                mu=Sutherland(T,glb); k=mu/(*glb).phy[3];
                gradT.set((*dx).get(i,3),(*dy).get(i,3),(*dz).get(i,3));
                tau=mu*Sr.noTrace();
                heat=-k*(*glb).phy[7]*gradT;
                viscousFlux(bF,qS[iS].get(i,1)/rho,qS[iS].get(i,2)/rho,qS[iS].get(i,3)/rho,tau,heat);
                flxS[iS].add(i,0,bF[0]*n[iS][0]+bF[1]*n[iS][1]+bF[2]*n[iS][2]);
                if (fo)
                {
                    vStress.set(i,0,(tau*n[iS]).to_row()); // computes the viscous stress over the iS-th face in the i-th point
                    pStress.set(i,0,-(qInt.get(0)*T-1.)*n[iS].to_row()); // computes the pressure stress over the iS-th face in the i-th point
                }
            }
            if (fo)
            {
                (*forces).add(iFo,0,integralSM(iS,vStress)); // adds the viscous contribution to the force
                (*forces).add(iFo,3,integralSM(iS,pStress)/(*glb).phy[6]); // adds the pressure contribution to the force
            }
        }
        break;
        case 22: // weak-Riemann no-slip adiabatic condition (Mengaldo et al. 2014, p.20)
        {
        // The assigned values are: u=qB[6], v=qB[7], w=qB[8]
            double mu, k, rho, T;
            symTensor Sr, tau; vector3D gradT, heat;
            matrix qInt, qExt(1,nEq), flxInt, flxExt;
            matrix bF[3]; bF[0].dim(1,nEq); bF[1].dim(1,nEq); bF[2].dim(1,nEq);
            double q_n;
            for (int i=0; i<Npq2; i++)
            {
                qInt=qS[iS].row(i);
                qExt.set(0,0,qInt.get(0)); // external density equal to internal value
                qExt.set(0,1,2.*(*BC).getQ(6)*qExt.get(0)-qInt.get(1)); // x momentum external value (extrapolating from internal and boundary values)
                qExt.set(0,2,2.*(*BC).getQ(7)*qExt.get(0)-qInt.get(2)); // y momentum external value (extrapolating from internal and boundary values)
                qExt.set(0,3,2.*(*BC).getQ(8)*qExt.get(0)-qInt.get(3)); // z momentum external value (extrapolating from internal and boundary values)
                qExt.set(0,4,qInt.get(4)); // external energy equal to internl value
                switch((*glb).sch[2]) // switch over the kind of numerical convective flux
                {
                    case 0: // Lax-Friedrichs
                    {
                        convFlux(bF,qInt.get(0),qInt.get(1),qInt.get(2),qInt.get(3),qInt.get(4));
                        flxInt=bF[0]*n[iS][0]+bF[1]*n[iS][1]+bF[2]*n[iS][2];
                        convFlux(bF,qExt.get(0),qExt.get(1),qExt.get(2),qExt.get(3),qExt.get(4));
                        flxExt=bF[0]*n[iS][0]+bF[1]*n[iS][1]+bF[2]*n[iS][2];
                        flxS[iS].set(i,0,0.5*(flxInt+flxExt)+LaxFriedrichs(iS,qInt,qExt));                       
                    }
                    break;
                    case 1: // HLL
                    {
                        flxS[iS].set(i,0,HLL(iS,qInt,qExt));                       
                    }
                    break;
                    case 2: // HLLC
                    {
                        flxS[iS].set(i,0,HLLC(iS,qInt,qExt));                       
                    }
                    break;
                }
                rho=qS[iS].get(i,0); T=pressure(qS[iS].row(i),glb)/rho;
                Sr=strainRate((*dx).row(i),(*dy).row(i),(*dz).row(i));
                mu=Sutherland(T,glb); k=mu/(*glb).phy[3];
                gradT.set((*dx).get(i,3),(*dy).get(i,3),(*dz).get(i,3));
                tau=mu*Sr.noTrace();
                heat=-k*(*glb).phy[7]*gradT;
                viscousFlux(bF,qS[iS].get(i,1)/rho,qS[iS].get(i,2)/rho,qS[iS].get(i,3)/rho,tau,heat);
                flxS[iS].add(i,0,bF[0]*n[iS][0]+bF[1]*n[iS][1]+bF[2]*n[iS][2]);
                if (fo)
                {
                    vStress.set(i,0,(tau*n[iS]).to_row()); // computes the viscous stress over the iS-th face in the i-th point
                    pStress.set(i,0,-(qInt.get(0)*T-1.)*n[iS].to_row()); // computes the pressure stress over the iS-th face in the i-th point
                }
            }
            #pragma omp critical
            {
                if (fo)
                {
                    (*forces).add(iFo,0,integralSM(iS,vStress)); // adds the viscous contribution to the force
                    (*forces).add(iFo,3,integralSM(iS,pStress)/(*glb).phy[6]); // adds the pressure contribution to the force
                }
            }
        }
        break;
    }
}
