//cases.cpp
#include "cases.h"
void iniFunc(std::string caseName, int i, vector3D x, matrix* q,  global* g, boundaryCondition BC[])
{
    double Ma=(*g).phy[0], gam=(*g).phy[4];
    double p=1.;
    if ((caseName=="poiseuille")||(caseName=="adiabaticPoiseuille")) // Poiseuille plane channel flow with channel height h=1
    {
        (*q).set(i,0,1.);
        (*q).set(i,1,2./3.);
        (*q).set(i,2,0.);
        (*q).set(i,3,0.);
    }
    if (caseName=="cylinder") // flow around a cylinder of diameter D=1
    {
        (*q).set(i,0,1.);
        double sinTh, cosTh, r, u_r, u_t;
        r=std::sqrt(sq(x[0])+sq(x[1]));
        sinTh=x[1]/r; cosTh=x[0]/r;
        u_r=(1.-1./sq(r))*cosTh;
        u_t=-(1.+1./sq(r))*sinTh+0.1/sq(r);
        (*q).set(i,1,u_r*cosTh-u_t*sinTh);
        (*q).set(i,2,u_r*sinTh+u_t*cosTh);
        (*q).set(i,3,0.);
    }
    if (caseName=="airfoil") // flow around a wing section of chord c=1
    {
        double rho, r=std::sqrt(sq(x[0])+sq(x[1]));
        for (int iB=0; iB<(*g).ctr[7]; iB++)
        {
            if (BC[iB].getKind(0)<20)
            {
                rho=BC[iB].getQ(0);
                (*q).set(i,0,rho);
                p=BC[iB].getQ(5);
                if (r<1.)
                {
                    (*q).set(i,1,0.);
                    (*q).set(i,2,0.);
                    (*q).set(i,3,0.);
                }
                else
                {
                    switch(BC[iB].getKind(0))
                    {
                        case(11):
                            (*q).set(i,1,rho*BC[iB].getQ(6));
                            (*q).set(i,2,rho*BC[iB].getQ(7));
                            (*q).set(i,3,rho*BC[iB].getQ(8));
                        break;
                        case(12):
                            (*q).set(i,1,rho*BC[iB].getQ(6));
                            (*q).set(i,2,0.);
                            (*q).set(i,3,0.);
                        break;
                    }
                    if ((*g).sch[5]>0) {relativeQ(i,q,x,g);}
                }    
            }
        }
    }
    if (caseName=="taylorgreen")
    {
        p=1.+gam*sq(Ma)*(cos(2.*x[1])+cos(2.*x[0]))*(cos(2.*x[2])+2.)/16.;
        double rho=p; (*q).set(i,0,rho);
        (*q).set(i,2,rho*sin(x[1])*cos(x[0])*cos(x[2]));
        (*q).set(i,1,-rho*cos(x[1])*sin(x[0])*cos(x[2]));
        (*q).set(i,3,0.);
    }
    (*q).set(i,4,energy((*q).get(i,0),(*q).get(i,1),(*q).get(i,2),(*q).get(i,3),p,g));
}
void pertFunc(std::string caseName, int i, vector3D x, matrix* q,  global* g,int rank)
{
    if (caseName=="airfoil")
    {
        double x0=-3., y0=-1., dx, dy, r, vt;
        dx=x[0]-x0;
        dy=x[1]-y0;
        r=std::sqrt(sq(dx)+sq(dy));
        vt=vortex(0,0.2,0.05,r);
        (*q).add(i,1,-(*q).get(i,0)*vt*dy);
        (*q).add(i,2,(*q).get(i,0)*vt*dx);
    }
}
void srcFunc(std::string caseName, matrix* B, matrix* q, global* g)
{
    int Np=(*q).nR();
    double gaM2=(*g).phy[6], Re=(*g).phy[1];
    if (caseName=="adiabaticPoiseuille") // Adiabatic Poiseuille plane channel flow with channel height h=1
    {
        double p_x_gM2=8./Re, ggm1=(*g).phy[7];
        for (int i=0; i<Np; i++)
        {
            (*B).set(i,0,0.);
            (*B).set(i,1,p_x_gM2);
            (*B).set(i,2,0.);
            (*B).set(i,3,0.);
            (*B).set(i,4,p_x_gM2*gaM2*((*q).get(i,1)/(*q).get(i,0)-ggm1/(Re*0.71)));
        }
    }
    if (caseName=="poiseuille") // Isothermal Poiseuille plane channel flow with channel height h=1
    {
        double p_x_gM2=8./Re;
        for (int i=0; i<Np; i++)
        {
            (*B).set(i,0,0.);
            (*B).set(i,1,p_x_gM2);
            (*B).set(i,2,0.);
            (*B).set(i,3,0.);
            (*B).set(i,4,(*q).get(i,1)*p_x_gM2*gaM2/(*q).get(i,0));
        }
    }
}
matrix varHist(std::string caseName, computationalElement* cE, double d, double dF, matrix *q, matrix* qA, matrix* q_x, matrix* q_y, matrix* q_z,
               global* g)
{
    int Np=(*q).nR();
    matrix var;
    if (caseName=="taylorgreen")
    {
       var.dim(Np,4);
       for (int i=0; i<Np; i++)
        {
            double mu, mut=0., div;
            symTensor Sr, tau;
            Sr=strainRate((*q_x).rowData(i),(*q_y).rowData(i),(*q_z).rowData(i));
            div=(*q_x).get(i,0)+(*q_y).get(i,1)+(*q_z).get(i,2);
            mu=Sutherland((*qA).get(i,3),g);
            switch((*g).sch[1]) // switch over the LES model
            {
                case 0:
                    tau=mu*Sr.noTrace();
                break;
                case 1:
                    mut=sq(0.1*d)*Sr.Frobenius()/std::sqrt(2.);
                    tau=(mu+mut)*Sr.noTrace();
                break;
            }
            var.set(i,0,0.5*(*q).get(i,0)*(sq((*qA).get(i,0))+sq((*qA).get(i,1))+sq((*qA).get(i,2)))-tau.trace()/2.); // kinetic energy
            var.set(i,1,tau.doubleContr(Sr)); // energy dissipation rate
            var.set(i,2,4.*mu*sq(div)/3.); // energy dissipation rate
            var.set(i,3,pressure((*q).rowData(i),g)*div); // energy dissipation rate
        }
    }
    if (caseName=="adiabaticPoiseuille")
    {
       var.dim(Np,1);
       for (int i=0; i<Np; i++)
        {
            var.set(i,0,(*qA).get(i,0));  // velocity x-component
        }
    }
    if (caseName=="poiseuille")
    {
       var.dim(Np,1);
       for (int i=0; i<Np; i++)
        {
            var.set(i,0,(*qA).get(i,0));  // velocity x-component
        }
    }
    if (caseName=="cylinder")
    {
       var.dim(Np,1);
       for (int i=0; i<Np; i++)
        {
            var.set(i,0,(*qA).get(i,0));  // velocity x-component
        }
    }
    if (caseName=="airfoil")
    {
       var.dim(Np,1);
       for (int i=0; i<Np; i++)
        {
            var.set(i,0,(*qA).get(i,0));  // velocity x-component
        }
    }
    return var;
}

