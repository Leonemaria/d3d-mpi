//polynomials.cpp
#include "polynomials.h"
double dJacobi(int n, int A, int B, double x)
{
    double d;
    if(n==0) {d=0.;}
    else
    {
        d=sqrt(n*(n+A+B+1.))*jacobi(n-1,A+1,B+1,x);
    }
    return d;  
}
matrix gaussPointsAndWeights2D(int p)
{
// Data from the repository: https://github.com/OptimalDesignLab/SummationByParts.jl/tree/master/pi_quadrature_data (ref. Worku et al. 2026)
// reduced to barycentric coordinates
    matrix m;
    switch(p)
    {
        case 2:
            m.dim(3,4);
            m.set(0,0,0.666666666666667); m.set(0,1,0.166666666666667); m.set(0,2,0.166666666666667); m.set(0,3,0.3333333333333333);
            m.set(1,0,0.166666666666667); m.set(1,1,0.666666666666667); m.set(1,2,0.166666666666667); m.set(1,3,0.3333333333333333);
            m.set(2,0,0.166666666666667); m.set(2,1,0.166666666666667); m.set(2,2,0.666666666666667); m.set(2,3,0.3333333333333333);
        break;
        case 4:
            m.dim(6,4);
            m.set(0,0,0.816847572980459); m.set(0,1,0.091576213509771); m.set(0,2,0.091576213509771); m.set(0,3,0.109951743655322);
            m.set(1,0,0.091576213509771); m.set(1,1,0.816847572980459); m.set(1,2,0.091576213509771); m.set(1,3,0.109951743655322);
            m.set(2,0,0.091576213509771); m.set(2,1,0.091576213509771); m.set(2,2,0.816847572980459); m.set(2,3,0.109951743655322);
            m.set(3,0,0.108103018168070); m.set(3,1,0.445948490915965); m.set(3,2,0.445948490915965); m.set(3,3,0.223381589678011);
            m.set(4,0,0.445948490915965); m.set(4,1,0.108103018168070); m.set(4,2,0.445948490915965); m.set(4,3,0.223381589678011);
            m.set(5,0,0.445948490915965); m.set(5,1,0.445948490915965); m.set(5,2,0.108103018168070); m.set(5,3,0.223381589678011);
        break;
        case 6:
            m.dim(12,4);
            m.set(0,0,0.873821971016995); m.set(0,1,0.063089014491502); m.set(0,2,0.063089014491502); m.set(0,3,0.0508449063702068);
            m.set(1,0,0.063089014491502); m.set(1,1,0.873821971016995); m.set(1,2,0.063089014491502); m.set(1,3,0.0508449063702068);
            m.set(2,0,0.063089014491502); m.set(2,1,0.063089014491502); m.set(2,2,0.873821971016995); m.set(2,3,0.0508449063702068);
            m.set(3,0,0.501426509658179); m.set(3,1,0.249286745170911); m.set(3,2,0.249286745170911); m.set(3,3,0.1167862757263790);
            m.set(4,0,0.249286745170911); m.set(4,1,0.501426509658179); m.set(4,2,0.249286745170911); m.set(4,3,0.1167862757263790);
            m.set(5,0,0.249286745170911); m.set(5,1,0.249286745170911); m.set(5,2,0.501426509658179); m.set(5,3,0.1167862757263790);
            m.set(6,0,0.310352451033784); m.set(6,1,0.636502499121399); m.set(6,2,0.053145049844817); m.set(6,3,0.0828510756183736);
            m.set(7,0,0.310352451033784); m.set(7,1,0.053145049844817); m.set(7,2,0.636502499121399); m.set(7,3,0.0828510756183736);
            m.set(8,0,0.053145049844817); m.set(8,1,0.310352451033784); m.set(8,2,0.636502499121399); m.set(8,3,0.0828510756183736);
            m.set(9,0,0.636502499121399); m.set(9,1,0.310352451033784); m.set(9,2,0.053145049844817); m.set(9,3,0.0828510756183736);
            m.set(10,0,0.636502499121399); m.set(10,1,0.053145049844817); m.set(10,2,0.310352451033784); m.set(10,3,0.0828510756183736);
            m.set(11,0,0.053145049844817); m.set(11,1,0.636502499121399); m.set(11,2,0.310352451033784); m.set(11,3,0.0828510756183736);
        break;   
    }
    return m;
}
matrix gaussPointsAndWeights3D(int p)
{
// Assembled data from the repository: https://github.com/OptimalDesignLab/SummationByParts.jl/tree/master/pi_quadrature_data (ref. Worku et al. 2026)
    matrix m;
    int q,o=0;
    double x,y,z,w;
    std::string s="./quadrature.dat"; std::ifstream fdat(s); chk(fdat,s);
    skipLine(fdat,2);
    while(o<p)
    {
        fdat >> o >> q; skipLine(fdat, 1);
        if (o==p)
        {
            m.dim(q,4);
            for (int i=0; i<q; i++)
            {
                fdat >> x >> y >> z >> w;
                m.set(i,0,x); m.set(i,1,y); m.set(i,2,z); m.set(i,3,w);
            }
        }
        else
        {
            skipLine(fdat, q);
        }
    }
    return m;
}
double jacobi(int n, int A, int B, double x)
{
    double an(int n, int A, int B); double bn(int n, int A, int B);
    double P;
    if(n==0) {P=sqrt(pow(2,-A-B-1)*std::tgamma(A+B+2)/(std::tgamma(A+1)*std::tgamma(B+1)));}
    else
    {
        if (n==1)
        {
            P=0.5*jacobi(0,A,B,x)*sqrt((A+B+3.)/((A+1.)*(B+1.)))*((A+B+2.)*x+A-B);
        }
        else
        {
            P=((x-bn(n-1,A,B))*jacobi(n-1,A,B,x)-an(n-1,A,B)*jacobi(n-2,A,B,x))/an(n,A,B);
        }
    }
    return P;  
}
double an(int n,int A, int B)
{
    return 2.*std::sqrt(n*(n+A+B)*(n+A)*(n+B)/((2.*n+A+B-1.)*(2.*n+A+B+1.)))/(2.*n+A+B);
}
double bn(int n,int A, int B)
{
    return -(A*A-B*B)/((2*n+A+B)*(2*n+A+B+2.));
}
vector2D l_to_xy(double l1,double l2, double l3, vector2D v[])
{
    return l3*v[0]+l2*v[1]+l1*v[2];
}
double psi3D(int i, int j, int k, vector3D rP) // (Hesthaven&Waburton 2008, p.411 and Appendix A)
{
    double a, b, c=rP[2];
    if (std::abs(rP[1]+rP[2])> 0.0000000001) {a=-2.*(1.+rP[0])/(rP[1]+rP[2])-1.;}
    else {a=-1.;}
    if (std::abs(1.-rP[2])> 0.0000000001) {b=2.*(1.+rP[1])/(1.-rP[2])-1.;}
    else {b=-1.;}
    return 2.*std::sqrt(2.)*jacobi(i,0,0,a)*jacobi(j,2*i+1,0,b)*jacobi(k,2*i+2*j+2,0,c)*power(b,i)*power(c,i+j);
}
double dPsi3Ddr(int i, int j, int k, vector3D rP)
{
    double a, b, c=rP[2], d;
    if (std::abs(rP[1]+rP[2])> 0.0000000001) {a=-2.*(1.+rP[0])/(rP[1]+rP[2])-1.;}
    else {a=-1.;}
    if (std::abs(1.-rP[2])> 0.0000000001) {b=2.*(1.+rP[1])/(1.-rP[2])-1.;}
    else {b=-1.;}
    if (i==0) {d=0.;}
    else
    {
        d=8.*sqrt(2.)*dJacobi(i,0,0,a)*jacobi(j,2*i+1,0,b)*jacobi(k,2*i+2*j+2,0,c)*power(b,i-1)*power(c,i+j-1);
    }
    return d;
}
double dPsi3Dds(int i, int j, int k, vector3D rP)
{
    double a, b, c=rP[2], d;
    if (std::abs(rP[1]+rP[2])> 0.0000000001) {a=-2.*(1.+rP[0])/(rP[1]+rP[2])-1.;}
    else {a=-1.;}
    if (std::abs(1.-rP[2])> 0.0000000001) {b=2.*(1.+rP[1])/(1.-rP[2])-1.;}
    else {b=-1.;}
    if (i==0)
    {
       if(j==0) {d=0.;}
       else {d=4.*sqrt(2.)*jacobi(0,0,0,a)*jacobi(k,2*j+2,0,c)*dJacobi(j,1,0,b)*power(c,j-1);}
    }
    else
    {
        d=4.*(a+1.)*sqrt(2.)*dJacobi(i,0,0,a)*jacobi(j,2*i+1,0,b)*jacobi(k,2*i+2*j+2,0,c)*power(b,i-1)*power(c,i+j-1)+
          4.*std::sqrt(2)*jacobi(i,0,0,a)*jacobi(k,2*i+2*j+2,0,c)*power(c,i+j-1)*(dJacobi(j,2*i+1,0,b)*power(b,i)-jacobi(j,2*i+1,0,b)*i*power(b,i-1));
    }
    return d;
}
double dPsi3Ddt(int i, int j, int k, vector3D rP)
{
    double a, b, c=rP[2], d;
    if (std::abs(rP[1]+rP[2])> 0.0000000001) {a=-2.*(1.+rP[0])/(rP[1]+rP[2])-1.;}
    else {a=-1.;}
    if (std::abs(1.-rP[2])> 0.0000000001) {b=2.*(1.+rP[1])/(1.-rP[2])-1.;}
    else {b=-1.;}
    if (i==0)
    {
       if(j==0) {d=2.*sqrt(2.)*jacobi(0,0,0,a)*jacobi(0,1,0,b)*dJacobi(k,2,0,c);}
       else
       {
           d=2.*(b+1.)*sqrt(2.)*jacobi(0,0,0,a)*jacobi(k,2*j+2,0,c)*dJacobi(j,1,0,b)*power(c,j-1)+
             2.*std::sqrt(2)*jacobi(0,0,0,a)*jacobi(j,1,0,b)*(dJacobi(k,2*j+2,0,c)*power(c,j)-jacobi(k,2*j+2,0,c)*j*power(c,j-1));
       }
    }
    else
    {
        d=4.*(a+1.)*sqrt(2.)*dJacobi(i,0,0,a)*jacobi(j,2*i+1,0,b)*jacobi(k,2*i+2*j+2,0,c)*power(b,i-1)*power(c,i+j-1)+
          2.*(b+1)*sqrt(2)*jacobi(i,0,0,a)*jacobi(k,2*i+2*j+2,0,c)*power(c,i+j-1)*(dJacobi(j,2*i+1,0,b)*power(b,i)-jacobi(j,2*i+1,0,b)*i*power(b,i-1))+
          2.*std::sqrt(2.)*jacobi(i,0,0,a)*jacobi(j,2*i+1,0,b)*power(b,i)*(dJacobi(k,2*i+2*j+2,0,c)*power(c,i+j)-jacobi(k,2*i+2*j+2,0,c)*(i+j)*power(c,i+j-1));
    }
    return d;
}
int nModes(int N)
{
    return (N+1)*(N+2)*(N+3)/6;
}
double power(double b, int i)  // compute (1-b)^i
{
    double p;
    if (i==0) {p=1.;}
    else {if (1.-b<=0.) {p=0.;} else {p=std::pow(1.-b,i);}} 
    return p;  
}
